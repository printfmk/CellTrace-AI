"""Fetch limited prefixes of public mouse RNA sequencing files. No sample labels passed to measurement."""
from pathlib import Path
import csv,subprocess,json,re,hashlib,datetime,concurrent.futures,gzip
root=Path(__file__).resolve().parents[1]
cfg=json.loads((root/'configs/rna_probe.json').read_text('utf8'))
out=root/'inputs/prefix'
out.mkdir(exist_ok=True,parents=True)
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def download(item):
    url,target,limit,partial=item
    dest=out/target
    record=dest.with_suffix('.log.json')
    if dest.exists() and record.exists():
        old=json.loads(record.read_text('utf8'))
        if old['ok'] and old['url']==url and digest(dest)==old['sha256']:return old
    header=dest.with_suffix('.headers')
    cmd=['curl.exe','--silent','--show-error','--fail','--max-time','210','--connect-timeout','20','--max-filesize',str(limit),'-D',str(header),'-o',str(dest)]
    if partial:cmd+=['--range','0-'+str(limit-1)]
    start=datetime.datetime.now(datetime.timezone.utc)
    result=subprocess.run(cmd+[url],capture_output=True)
    n=dest.stat().st_size if dest.exists() else 0
    hdr=header.read_text(errors='replace') if header.exists() else ''
    ok=result.returncode==0 and (not partial or (n==limit and re.search(r'Content-Range: bytes 0-'+str(limit-1)+r'/',hdr,re.I) is not None))
    if ok:
        with gzip.open(dest,'rb') as f:ok=f.read(1)==(b'@' if partial else b'>')
    info=dict(url=url,name=target,bytes=n,ok=ok,sha256=digest(dest) if n else '',time=start.isoformat(),reason=result.stderr.decode(errors='replace')[:250])
    record.write_text(json.dumps(info,indent=2),'utf8')
    print(target,n,ok,info['reason'][:80],flush=True)
    return info
if __name__=='__main__':
    assert cfg['source']=='https://hgdownload.soe.ucsc.edu/goldenPath/mm10/chromosomes/chrM.fa.gz'
    tasks=[(cfg['source'],'chrM.gz',1000000,False)]
    for r in csv.DictReader((root/'reference/ena-probe.tsv').open(encoding='utf8'),delimiter='\t'):
        if r['library_strategy']!='RNA-Seq' or r['scientific_name']!='Mus musculus':raise ValueError('Non mouse RNA')
        f=r['fastq_ftp'].split(';')[0]
        if not re.fullmatch(r'ftp\.sra\.ebi\.ac\.uk/vol1/fastq/[A-Z0-9/]+/SRR[0-9]+_1.fastq.gz',f):raise ValueError(f)
        assert r['run_accession']==Path(f).name.split('_')[0]
        tasks.append(('https://'+f,r['run_accession']+'.part',min(cfg['prefix_bytes'],4194304),True))
    assert len(tasks)<=25
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool: logs=list(pool.map(download,tasks))
    (out/'manifest.json').write_text(json.dumps(logs,indent=2),'utf8')
