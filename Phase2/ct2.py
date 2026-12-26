"""CellTrace Phase 2. No imports from Phase 1. Use python -B ct2.py --help."""
import argparse, os, csv, io, gzip, json, sys, re, hashlib, secrets, shutil, datetime, subprocess, platform, traceback, zipfile
from pathlib import Path
from importlib.metadata import version
import numpy as np
ROOT=Path(__file__).resolve().parent
VERSION='2.1.2'
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def digest(path):
    with Path(path).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def dump(path,obj):
    Path(path).write_text(json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2,default=str),'utf8')
def read(path):return json.loads(Path(path).read_text('utf-8-sig'))
def table(file,rows,keys=None):
    with Path(file).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys or list(dict.fromkeys(k for r in rows for k in r)) or ['reason'],delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
def hashes(root,paths):
    return {p.relative_to(root).as_posix():digest(p) for folder in paths for p in sorted((root/folder).rglob('*')) if p.is_file()}
def freeze(run):
    files={p.relative_to(run).as_posix():digest(p) for p in sorted(run.rglob('*')) if p.is_file() and p.name!='seal.json'}
    dump(run/'seal.json',dict(frozen=stamp(),version=VERSION,files=files))
def verify(run):
    seal=read(run/'seal.json')['files']
    actual={p.relative_to(run).as_posix():digest(p) for p in sorted(run.rglob('*')) if p.is_file() and p.name!='seal.json'}
    if seal!=actual: raise ValueError('封存校验失败，发现缺失、变动或额外文件。')
    return len(actual)
def bundle(run,path):
    verify(run)
    with zipfile.ZipFile(path,'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(run.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(run).as_posix())
def checkfile(path,limit_mib=150):
    path=Path(path).resolve(strict=True)
    if not path.is_file() or path.stat().st_size>limit_mib*1024**2:raise ValueError(f'文件无效或大于 {limit_mib} MiB')
    if path.is_relative_to(ROOT.parent) and not path.is_relative_to(ROOT) and (ROOT.parent/'pipeline.py').exists():
        raise ValueError('阶段 A 拒绝从旧产品目录读取。只导入独立来源的分子矩阵或原始元数据。')
    if path.is_relative_to(ROOT/'stage_b') or path.is_relative_to(ROOT/'runs'):raise ValueError('请使用独立的原始输入，禁止读取已有分析输出。')
    return path
def prepare(opts):
    name=opts.get('name') or 'run_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S')+'_'+secrets.token_hex(4)
    if not re.fullmatch('[a-zA-Z0-9_-]{1,64}',name):raise ValueError('运行编号无效')
    r=Path(opts.get('out') or ROOT/'runs')/name
    r=r.resolve()
    r.mkdir(parents=True,exist_ok=False)
    for sub in ('source','code/configs','blind','mapping'): (r/sub).mkdir(parents=True)
    for filename in ['ct2.py','worker.py','molstats.py','design.py','ingest.py','geo.py','geo_registry.py','geo_samples.py','geo_review.py','geo_species.py','geo_excel.py','genetics.py','rna.py','report.py','interpret.py','challenge.py','web2.py','static/index.html','configs/statistics.json','configs/genetics.json','configs/rna_probe.json']:
        if (ROOT/filename).is_file():
            target=r/'code'/filename;target.parent.mkdir(exist_ok=True);shutil.copyfile(ROOT/filename,target)
    dump(r/'versions.json',{'start':stamp(),'version':VERSION,'python':sys.version,'platform':platform.platform(),'packages':{k:version(k) for k in ('numpy','scipy','pandas')},'source':hashes(r,['code'])})
    return r
def step(run,key):
    env={k:v for k,v in os.environ.items() if k.upper() in {'PATH','SYSTEMROOT','WINDIR','TEMP','TMP','USERPROFILE','SYSTEMDRIVE','COMSPEC','PATHEXT','LOCALAPPDATA','APPDATA','PROGRAMFILES','PROGRAMDATA'}}
    env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    child=subprocess.run([sys.executable,'-I','-B','-X','utf8',str(run/'code/worker.py'),key],cwd=run,env=env,timeout=360,text=True,encoding='utf8',capture_output=True)
    if child.stderr:(run/(key+'.log')).write_text(child.stderr,'utf8')
    if child.returncode:raise ValueError(key+' 计算停止。'+child.stderr.strip().splitlines()[-1][:360])
    return read(run/key/'output.json')
def source(run,opts):
    files={};origins=[]
    if opts.get('columns'):
        names=opts['columns'] if isinstance(opts['columns'],list) else opts['columns'].split(',')
        files['columns']=[s.strip() for s in names]
    files['unit']=opts.get('unit') or 'auto'
    if opts.get('geo'):
        import geo
        cache=Path(opts.get('cache') or ROOT/'inputs/geo')
        organism=opts.get('organism')
        matrix,meta,hint=geo.acquire(opts['geo'],cache,offline=bool(opts.get('offline')),
                                     columns=files.get('columns'),unit=files['unit'],organism=organism)
        cache=geo.branch(cache,organism)
        opts.update(matrix=matrix,metadata=meta)
        opts['provenance']=cache/(opts['geo'].strip().upper()+'.manifest.json')
        files['unit_hint']=hint
        origin=read(opts['provenance'])
        if origin.get('schema')==1 and origin['metadata']['source']=='local-raw-copy':
            tag=geo.geo_review.species(matrix.name)
            if tag and '-GPL' in meta.name:
                origin['selection']='pinned_platform_copy'
                origin['review']=geo.geo_review.describe(opts['geo'].strip().upper(),meta)
                origin['unit_evidence']=f"本机缓存已限定平台 {meta.name}，仅含{'小鼠' if tag=='mouse' else '人'}参考矩阵，未纳入其他物种。"
                files['organism']=tag
        if origin.get('schema') in (2,3) and hint!='unknown' and files['unit'] not in ('auto',hint,'unknown'):
            raise ValueError(f'附件已核实为 {hint}，与所选表达单位冲突。')
        if origin.get('schema')==2:
            raw=checkfile(cache/(opts['geo'].strip().upper()+'_RAW.tar'),192)
            dst=run/'source'/'archive.tar'
            shutil.copyfile(raw,dst)
            if digest(dst)!=origin['archive']['sha256']:raise ValueError('原始归档校验失败。')
            origins.append(dict(role='archive',name=raw.name,bytes=dst.stat().st_size,sha256=digest(dst),origin=origin['archive']['url']))
            files['sample_archive']=True
        if origin.get('schema')==3:
            raw=checkfile(cache/origin['original']['name'],192)
            dst=run/'source'/('original'+''.join(raw.suffixes[-2:]))
            shutil.copyfile(raw,dst)
            if digest(dst)!=origin['original']['sha256']:raise ValueError('物种矩阵校验失败。')
            origins.append(dict(role='original',name=raw.name,bytes=dst.stat().st_size,sha256=digest(dst),origin=origin['original']['url']))
            files['organism']=organism
            dump(run/'species.json',origin['species_check'])
        dump(run/'selection.json', {k:origin[k] for k in ('selection','review','matrix','archive','original','ignored_files','unit_hint','unit_evidence','resolution') if k in origin})
    elif opts.get('organism'):
        raise ValueError('参考物种选择只用于提供独立物种矩阵的 GEO 编号。')
    elif opts.get('metadata') and opts.get('matrix'):
        import geo_species
        if geo_species.is_mixed(checkfile(opts['metadata'])):
            raise ValueError('样本登记含人鼠两种物种，请从 GEO 编号入口明确选择参考物种。')
    for key in ['matrix','metadata','genotypes','edits','paper']:
        if not opts.get(key):continue
        p=checkfile(opts[key],192 if opts.get('geo') and key in ('matrix','metadata') else 150)
        suffix=''.join(x for x in p.suffixes[-2:] if x.lower() in ('.gz','.csv','.tsv','.txt','.json','.tab','.xlsx')).lower()
        dst=run/'source'/(key+suffix)
        shutil.copyfile(p,dst)
        files[key]=dst.name
        origins.append(dict(role=key,name=p.name,bytes=dst.stat().st_size,sha256=digest(dst),origin=opts.get('geo') if key in ('matrix','metadata') and opts.get('geo') else 'declared file'))
    if opts.get('provenance'):
        p=checkfile(opts['provenance'])
        shutil.copyfile(p,run/'source/provenance.json')
    dump(run/'source/settings.json',files)
    dump(run/'inputs.json',dict(files=origins,unit=opts.get('unit'),accept_provisional=bool(opts.get('accept_provisional')),acquisition='GEO official' if opts.get('geo') else 'local files',offline=bool(opts.get('offline')),time=stamp()))
    return files
def ids_for(labels):
    if len(set(labels))!=len(labels) or any(not x.strip() for x in labels):raise ValueError('样本标识缺失或重复')
    idx=list(range(len(labels)));secrets.SystemRandom().shuffle(idx)
    ids=['S'+secrets.token_hex(8) for _ in idx]
    return idx,ids,{labels[k]:ids[j] for j,k in enumerate(idx)}
def mask_variants(run,file,lookup):
    op=gzip.open if file.suffix=='.gz' else open
    with op(file,'rt',encoding='utf-8-sig',newline='') as handle:
        first=handle.readline()
        delim='\t' if '\t' in first else ','
        names=next(csv.reader([first],delimiter=delim))
        if len(names)<3 or names[0].strip().lower()!='variant':raise ValueError('遗传表第一列必须为 variant，至少两列样本。')
        samples=names[1:]
        idx,ids,new=ids_for(samples)
        if lookup is not None:
            if set(samples)-lookup.keys():raise ValueError('遗传表含未匹配样本，请提供精确同名列。')
            new={s:lookup[s] for s in samples}
        with (run/'blind/variants.tsv').open('w',encoding='utf8',newline='') as out:
            w=csv.writer(out,delimiter='\t',lineterminator='\n')
            w.writerow(['variant']+[new[samples[i]] for i in idx])
            for n,row in enumerate(csv.reader(handle,delimiter=delim)):
                if not row:continue
                if len(row)!=len(names) or n>=100000 or not re.fullmatch(r'[A-Za-z0-9:._/-]{1,110}',row[0]):raise ValueError('变异行格式有误、位点 ID 无效或超过 10 万个位点。')
                if any(not re.fullmatch(r'(?:[012]|[0-9]+:[0-9]+|[.]|NA|)',v.strip()) for v in row[1:]):raise ValueError('仅允许等位剂量或计数，不能输入分型结论。')
                w.writerow([row[0]]+[row[i+1].strip() for i in idx])
    return new
def corrections(rows,edits,provisional):
    allowed={'group','condition','unit','batch','accession','status'}
    edits=edits or {}
    if not isinstance(edits,dict) or set(edits)-{r['sample'] for r in rows}:raise ValueError('更正表需以原有样本名为键。')
    log=[]
    for row in rows:
        k=row['sample'];old=dict(row)
        if provisional and row.get('status')=='ambiguous' and row.get('provisional_group'):
            for field in ('group','condition','accession','biosample','replicate','srx','evidence','title','cell_line'):
                row[field]=row.get('provisional_'+field) or ''
            row['status']='matched';row['scenario']='provisional';row['source']=str(row.get('source',''))+' | 显式采用候选，仅作情景分析'
        if k in edits:
            changes=edits[k]
            if not isinstance(changes,dict) or set(changes)-allowed:raise ValueError('只允许修订设计字段。')
            if any(not isinstance(v,str) or len(v)>180 or any(ord(c)<32 for c in v) for v in changes.values()):raise ValueError('更正内容无效。')
            row.update(changes)
            if row['status'] not in ('matched','ambiguous','unmatched'):raise ValueError('更正状态无效')
            row['source']=str(row.get('source',''))+' | user edit'
        if row!=old:log.append({'sample':k,'before':old,'after':dict(row),'time':stamp()})
    return log
def execute(opts):
    opts=dict(opts)
    run=prepare(opts);events=[]
    def event(action,why,path,evidence):
        events.append(dict(time=stamp(),step=len(events)+1,action=action,reason=why,artifact=path,update=evidence))
        dump(run/'steps.json',events)
    try:
        files=source(run,opts)
        event('白名单接入','原始数值和元数据分开登记','inputs.json',hashes(run,['source']))
        blind=run/'blind';lookup=None;mol=gen=design=None;records=[];excluded=[];qc={};input_info=None
        if 'matrix' in files:
            a=step(run,'ingestion')
            records=a['records'];excluded=a.get('excluded',[]);qc=a['qc']
            if (run/'selection.json').exists():
                selection=read(run/'selection.json')
                qc['resolution']=selection.get('resolution','gene')
                notes=[selection.get('unit_evidence') or qc.get('scale_note','')]
                if selection.get('ignored_files'):
                    notes.extend(f"{v['reason']} · {v['name']}" for v in selection['ignored_files'][:8])
                qc['scale_note']=' '.join(n for n in notes if n)
                if files.get('organism'):qc['reference_species']=files['organism']
            # A column label is more specific than a filename, even on a cache hit.
            if files['unit']=='auto':
                opts['unit']=qc.get('column_unit') or qc.get('metadata_unit') or files.get('unit_hint','unknown')
                manifest=read(run/'inputs.json')
                manifest['unit']=opts['unit']
                dump(run/'inputs.json',manifest)
            if len(a['samples'])>256 or len(a['genes'])>250000:raise ValueError('矩阵超过本地批次上限 256 样本或 25 万基因。')
            if len(records)!=len(a['samples']) or {x['sample'] for x in records}!=set(a['samples']):raise ValueError('样本映射表须与表达列一一对应')
            event('解析与映射审查','设计字段不得进入分子特征','ingestion/output.json',dict(samples=len(records),genes=len(a['genes']),excluded=len(excluded)))
            if opts.get('preview'):
                return run,dict(records=records,excluded=excluded,qc=qc,unit=opts.get('unit') or 'unknown')
            idx,ids,lookup=ids_for(a['samples'])
            arr=np.load(run/'ingestion/parsed.npy',allow_pickle=False)
            np.save(blind/'X.npy',arr[:,idx],allow_pickle=False)
            dump(blind/'genes.json',a['genes']);dump(blind/'ids.json',ids)
            scale=opts.get('unit') or 'unknown'
            if scale=='auto':scale='unknown'
            if scale not in ['counts','fpkm','tpm','rpm','log','unknown']:raise ValueError('单位声明不支持')
            dump(blind/'scale.json',scale)
            mol=step(run,'molecular')
            event('匿名表达计算','看不到原名与分组，比较主分析及替代距离','molecular/output.json',dict(features=mol['n_features'],warnings=mol['warnings'],flags=len(mol['flags'])))
        if 'genotypes' in files:
            names=mask_variants(run,run/'source'/files['genotypes'],lookup)
            if lookup is None:
                lookup=names;records=[dict(sample=x,status='unmatched',source='genotype only') for x in names]
            gen=step(run,'genetic')
            event('共同位点和一致性检查','有独立遗传矩阵，核对可评估位点和加严分析','genetic/output.json',gen)
        elif mol is not None:
            event('检查可用遗传观测','不能将表达簇视为品系','inputs.json','没有可配对的等位观测，停止身份推断。')
        if not lookup:raise ValueError('没有可分析的输入')
        frozen=hashes(run,['blind','molecular','genetic'])
        dump(run/'blind_seal.json',dict(frozen=stamp(),files=frozen))
        event('冻结盲算结果','哈希写入后才将数值联系到实验信息','blind_seal.json',{'files':len(frozen)})
        for row in records:row['id']=lookup[row['sample']]
        edits=read(run/'source'/files['edits']) if 'edits' in files else None
        changes=corrections(records,edits,opts.get('accept_provisional'))
        mapping=run/'mapping'
        dump(mapping/'corrections.json',changes);dump(mapping/'records.json',records)
        table(mapping/'records.tsv',records);table(mapping/'excluded.tsv',excluded)
        if mol:
            design=step(run,'design')
            event('回接实验设计','按登记因素枚举可解释的层内比较，不把表达簇作为身份','design/output.json',dict(contrasts=len(design['contrasts']),rank=design['rank'],columns=design['columns'],changes=len(changes)))
        if hashes(run,['blind','molecular','genetic'])!=frozen:raise RuntimeError('盲算文件在回接后被改动')
        from interpret import reason
        question=read(run/'source'/files['paper']) if 'paper' in files else None
        notes=reason(run,records,mol,design,gen,question,event)
        result=dict(run=run.name,version=VERSION,stage='A',molecular=mol,design=design,genetic=gen,records=records,excluded=excluded,qc=qc,analysis=notes,events=events,inputs=read(run/'inputs.json'))
        dump(run/'independent.json',result)
        from report import render
        (run/'report.html').write_text(render(run,result),'utf8')
        freeze(run);verify(run)
        return run,result
    except Exception as err:
        dump(run/'failure.json',{'error':str(err),'time':stamp(),'steps':events})
        raise
def main():
    p=argparse.ArgumentParser(prog='ct2')
    sub=p.add_subparsers(dest='task',required=True)
    for task in ('analyze','inspect','genetics'):
        a=sub.add_parser(task)
        if task!='genetics':
            group=a.add_mutually_exclusive_group(required=True)
            group.add_argument('--matrix');group.add_argument('--geo')
            for key in ['metadata','edits','cache','paper','columns']:a.add_argument('--'+key)
            a.add_argument('--unit',choices=['counts','fpkm','tpm','rpm','log','unknown','auto'],default='auto')
            a.add_argument('--accept-provisional',action='store_true');a.add_argument('--offline',action='store_true')
            a.add_argument('--organism',choices=['human','mouse'])
        for key in ['name','out','provenance']:a.add_argument('--'+key)
        a.add_argument('--genotypes',required=task=='genetics')
    sub.add_parser('verify').add_argument('run',type=Path)
    b=sub.add_parser('compare');b.add_argument('run',type=Path);b.add_argument('--external',type=Path,required=True)
    s=sub.add_parser('serve');s.add_argument('--port',type=int,default=8767)
    a=p.parse_args()
    if a.task=='verify':print('verified',verify(a.run));return
    if a.task=='serve':
        from web2 import serve
        serve(a.port);return
    if a.task=='compare':
        verify(a.run)
        subprocess.run([sys.executable,'-I','-B','-X','utf8',str(ROOT/'stage_b/compare.py'),str(a.run.resolve()),str(a.external.resolve())],check=True)
        verify(a.run);return
    run,result=execute(dict(vars(a),preview=a.task=='inspect'))
    if a.task=='inspect':print(json.dumps(result,ensure_ascii=False,indent=2))
    else:print(run/'report.html');print(result['analysis']['summary'])
if __name__=='__main__':main()
