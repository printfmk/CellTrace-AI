"""CellTrace Phase 2. No imports from Phase 1. Use python -B ct2.py --help."""
import argparse, os, csv, io, gzip, json, sys, re, hashlib, secrets, shutil, datetime, zipfile
from pathlib import Path
from importlib.metadata import version
import numpy as np
ROOT=Path(__file__).resolve().parent
VERSION='2.1.1'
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
# Browser adapter. Only the visitor's in-memory filesystem is used.
import base64, gc
def prepare(opts):
    run=ROOT/('web_'+secrets.token_hex(6))
    run.mkdir()
    for sub in ('source','blind','code','mapping'): (run/sub).mkdir()
    for f in [*ROOT.glob('*.py'),*ROOT.glob('configs/*.json')]:
        dst=run/'code'/f.relative_to(ROOT)
        dst.parent.mkdir(exist_ok=True)
        shutil.copyfile(f,dst)
    dump(run/'versions.json',dict(start=stamp(),version=VERSION,python=sys.version,numpy=np.__version__,
          runtime='Pyodide 0.28.3 / browser worker, sequential modules; no OS process isolation',source=hashes(run,['code'])))
    return run
def step(run,key):
    base=run
    dest=run/key
    dest.mkdir()
    def read(s):return json.loads((base/s).read_text('utf8'))
    step=key
    if step=='ingestion':
        import ingest
        key=read('source/settings.json')
        result=ingest.load(base/'source'/key['matrix'],base/'source'/key['metadata'] if key.get('metadata') else None,
                           columns=key.get('columns'),unit=key.get('unit','auto'))
        matrix=np.asarray(result.pop('X'),dtype=np.float64)
        if matrix.shape!=(len(result['genes']),len(result['samples'])):raise ValueError('基因和样本维度不匹配。')
        if len(set(result['samples']))!=len(result['samples']):raise ValueError('样本名重复，无法安全回接。')
        np.save(dest/'parsed.npy',matrix,allow_pickle=False)
        result={k:result[k] for k in ['genes','samples','records','excluded','qc']}
    if step=='molecular':
        import molstats
        result=molstats.compute(np.load(base/'blind/X.npy',allow_pickle=False),read('blind/genes.json'),read('blind/ids.json'),read('blind/scale.json'),dest,read('code/configs/statistics.json'))
    if step=='genetic':
        import genetics
        result=genetics.compute(base/'blind/variants.tsv',dest,read('code/configs/genetics.json'))
    if step=='design':
        import design
        result=design.analyze(base/'molecular',read('mapping/records.json'),dest,read('code/configs/statistics.json'))

    dump(dest/'output.json',result)
    dump(dest/'io.json',dict(step=key,runtime='browser worker, sequential functions, no system-level I/O audit'))
    return read(step+'/output.json')
def source(run,opts):
    import geo_species
    settings={'unit':opts['unit']}
    if opts.get('columns'):settings['columns']=[c.strip() for c in opts['columns'].split(',') if c.strip()]
    files=[]
    snap=opts.get('snapshot')
    if snap:
        settings.update(snap.get('settings',{}))
        dump(run/'selection.json',snap.get('selection',{}))
        if snap.get('species'):dump(run/'species.json',snap['species'])
        dump(run/'source/provenance.json',snap)
        for role,info in snap['sources'].items():
            p=ROOT/'assets'/info['file']
            if digest(p)!=info['sha256']:raise ValueError('公开数据校验不匹配，请刷新后重试。')
            settings[role]=info['file']
            shutil.copyfile(p,run/'source'/info['file'])
            files.append(dict(role=role,**info))
        if settings.get('sample_archive') or settings.get('organism'):
            hint=settings.get('unit_hint','unknown')
            if hint!='unknown' and opts['unit'] not in ('auto',hint,'unknown'):raise ValueError('表达单位与登记不符，请选择自动判断。')
    else:
        for role,obj in opts['files'].items():
            if role not in ('matrix','metadata','genotypes'):raise ValueError('无效的输入类型。')
            name=role+''.join(x for x in Path(obj['name'].lower()).suffixes[-2:] if x in ('.csv','.tsv','.txt','.gz','.tab','.xlsx'))
            if name==role:raise ValueError('文件名缺少受支持的扩展名。')
            p=run/'source'/name
            p.write_bytes(base64.b64decode(obj['data'],validate=True))
            settings[role]=name
            files.append(dict(role=role,name=name,bytes=p.stat().st_size,sha256=digest(p)))
        if 'metadata' in settings and geo_species.is_mixed(run/'source'/settings['metadata']):
            raise ValueError('样本元数据含人和小鼠，须先分离参考物种。')
    if opts.get('edits'):
        settings['edits']='edits.json'
        dump(run/'source/edits.json',opts['edits'])
    dump(run/'source/settings.json',settings)
    dump(run/'inputs.json',dict(files=files,unit=opts['unit'],accept_provisional=bool(opts.get('accept_provisional')),
          acquisition=('GEO online '+snap['key'] if opts.get('remote') else snap['key']) if snap else 'local files',offline=not bool(opts.get('remote')),time=stamp()))
    return settings
def serve(payload):
    for folder in ROOT.glob('web_*'):
        if folder.is_dir():shutil.rmtree(folder)
    gc.collect()
    opts=json.loads(payload)
    run,d=execute(opts)
    if opts.get('preview'):return json.dumps(d,ensure_ascii=False,allow_nan=False)
    import scipy
    path=ROOT/'result.zip'
    path.unlink(missing_ok=True)
    bundle(run,path)
    m=d['molecular'];g=d['genetic']
    facts=[]
    if d['qc'].get('reference_species'):facts.append('仅分析'+('人' if d['qc']['reference_species']=='human' else '小鼠')+'参考矩阵。')
    if m:
        resolution='转录本' if d['qc'].get('resolution')=='transcript' else '特征'
        facts.append(f"匿名计算保留 {m['n_features']:,} 个{resolution}，PC1 解释 {100*m['variance'][0]:.2f}% 的变异。{len(d['design']['contrasts'])} 项描述性对比，{len(m['flags'])} 条质控线索。")
    if g:facts.append(f"{g['samples']} 个样本，{g['variants']} 个位点，{g['close']} 对高一致，{g['divergent']} 对差异候选。")
    result=dict(id=run.name,summary=d['analysis']['summary'],evidence=' '.join(facts),
        limit='表达差异可能同时反映处理、批次和组成。遗传相似性不能证明具体细胞系身份。'+('候选映射仅用于情景分析。' if d['analysis']['scenario'] else ''))
    return json.dumps(result,ensure_ascii=False,allow_nan=False)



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
            if len(a['samples'])>96 or len(a['genes'])>250000:raise ValueError('矩阵超过本地批次上限 96 样本或 25 万基因。')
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
