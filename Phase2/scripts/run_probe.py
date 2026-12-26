"""Make a sealed, anonymous mouse RNA coverage audit. Range failures cannot turn into biological calls."""
from pathlib import Path
import sys,re,hashlib,json,csv,os,subprocess,shutil,argparse
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from ct2 import prepare,dump,read,table,digest,step,ids_for,hashes,stamp,freeze,verify
def collect(row,n):
    run=row['run_accession'];length=int(row['fastq_bytes'].split(';')[0])
    prefix=root/'inputs/prefix'
    assert re.fullmatch(r'SRR\d+',run)
    cache=root/'inputs/rna'
    if (cache/'records.json').is_file():
        record=read(cache/'records.json')[run]
        if n<=record['size']:
            file=cache/(run+'.part')
            if record['url']!='https://'+row['fastq_ftp'].split(';')[0] or digest(file)!=record['sha256'] or file.stat().st_size!=record['size']:
                raise ValueError('RNA prefix integrity check failed')
            return file.read_bytes()[:n],bytearray([1])*n
    sources=[(prefix/(run+'.part'),prefix/(run+'.headers'))]
    sources.extend((p,p.with_suffix('.headers')) for p in (root/'dev/blocks').glob(run+'_*') if p.is_file() and p.suffix=='')
    sources.extend((p,p.with_suffix('.headers')) for p in (root/'dev/rescue').glob(run+'_*') if p.is_file() and p.suffix=='')
    result=bytearray(n); known=bytearray(n)
    for data,header in sources:
        if not data.exists() or not header.exists():continue
        m=re.search(r'Content-Range: bytes (\d+)-(\d+)/(\d+)',header.read_text(errors='replace'),re.I)
        if not m or int(m[3])!=length:continue
        i=int(m[1])
        if i>=n:continue
        raw=data.read_bytes()[:n-i];end=i+len(raw)
        if end>int(m[2])+1:raise ValueError('range mismatch')
        if any(known[i:end]) and any(a and b!=c for a,b,c in zip(known[i:end],result[i:end],raw)):raise ValueError('inconsistent partial responses')
        result[i:end]=raw;known[i:end]=b'\x01'*len(raw)
    return bytes(result),known
def batch(n,name,out):
    assert n in (131072,524288,1048576,4194304)
    cfg=read(root/'configs/rna_probe.json')
    prefix=root/'inputs/prefix'
    records=list(csv.DictReader((root/'reference/ena-probe.tsv').open(encoding='utf8'),delimiter='\t'))
    data=[]
    for row in records:
        raw,known=collect(row,n)
        if not all(known):raise ValueError(row['run_accession']+' missing '+str(n-sum(known))+' bytes')
        data.append(raw)
    run=prepare(dict(name=name,out=out))
    idx,ids,lookup=ids_for([r['run_accession'] for r in records])
    for key in ['prefix_fallback.json']:
        shutil.copy2(root/'configs'/key,run/'code/configs'/key)
    shutil.copy2(root/'scripts/run_probe.py',run/'code/run_probe.py')
    shutil.copy2(root/'reference/ena-probe.tsv',run/'source/ena.tsv')
    shutil.copy2(prefix/'chrM.gz',run/'blind/reference.gz')
    assert digest(run/'blind/reference.gz')==read(prefix/'chrM.log.json')['sha256']
    ledger=[]
    for i,sid in zip(idx,ids):
        row=records[i];p=run/'blind'/(sid+'.part');p.write_bytes(data[i])
        ledger.append(dict(id=sid,run=row['run_accession'],srx=row['experiment_accession'],sample=row['sample_accession'],size=n,
                         sha256=digest(p),url='https://'+row['fastq_ftp'].split(';')[0]))
    dump(run/'blind/reads.json',ids)
    dump(run/'inputs.json',dict(prefix_bytes=n,species='Mus musculus',reference=cfg['source'],reference_hash=digest(run/'blind/reference.gz'),acquisition='ENA partial HTTPS range, not whole-file MD5; not random'))
    result=step(run,'rna')
    dump(run/'blind_seal.json',dict(frozen=stamp(),files=hashes(run,['blind','rna'])))
    table(run/'mapping/records.tsv',ledger)
    dump(run/'independent.json',result)
    dump(run/'steps.json',[dict(action='prefix',decision='limited probe',bytes=n),dict(action='chrM',decision=result)])
    html='<h1>RNA 读段 · 参考覆盖实测</h1><p>匿名计算后回接 SRX 和测序编号。R1 每条使用相同压缩字节数。只比较 chrM，未验证核基因组唯一性。以下记录不能用于细胞命名或判定身份混杂。</p>'
    html+=f"<p>{result['libraries']} 条记录 · {result['totals']['records']} 条完整 reads · {result['totals']['placed']} 条唯一匹配至线粒体参考 · {result['totals']['unique_starts']} 个去重起点。共同可比较位点数范围 {result['common8']}，加严 {result['common12']}。背景判断全部弃判。</p>"
    html+='<p>参考覆盖受表达、重复、非随机截取、RNA 编辑与核内线粒体片段影响。未覆盖位点记为缺测。当前阈值为预先约定的探索条件。</p>'
    import html as H
    for file in ('mapping/records.tsv','rna/coverage.tsv','rna/pairs.tsv'):
        html+='<h2><a href="'+file+'">'+file+'</a></h2><div style="overflow:auto"><table>'
        with (run/file).open(encoding='utf8') as f:
            for row in csv.reader(f,delimiter='\t'):html+='<tr>'+''.join('<td>'+H.escape(x)+'</td>' for x in row)+'</tr>'
        html+='</table></div>'
    from report import style
    (run/'report.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><style>'+style+'</style><main><section>'+html+'<a href="rna/bases.tsv">核查逐位计数</a>　<a href="code/configs/rna_probe.json">筛选参数</a></section></main></html>','utf8')
    freeze(run);verify(run)
    print(run,result)
    return run
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--bytes',type=int,default=131072);p.add_argument('--name');p.add_argument('--out')
    a=p.parse_args();batch(a.bytes,a.name,a.out)
