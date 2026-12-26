"""Retry each exact byte span independently. Verify responses, range continuity and total length of public mouse reads."""
import json,hashlib,csv,re,subprocess,concurrent.futures,time,datetime
from pathlib import Path
root=Path(__file__).resolve().parents[1]
parts=root/'dev/blocks'
parts.mkdir(exist_ok=True,parents=True)
out=root/'inputs/pilot';out.mkdir(exist_ok=True,parents=True)
cfg=json.loads((root/'configs/rna_probe.json').read_text())
n=cfg['prefix_bytes'];chunk=131072
assert n==4194304
rows=list(csv.DictReader((root/'reference/ena-probe.tsv').open(),delimiter='\t'))
assert 1<len(rows)<20
def target(row):
    f=row['fastq_ftp'].split(';')[0]
    assert row['library_strategy']=='RNA-Seq' and row['scientific_name']=='Mus musculus'
    assert re.fullmatch('ftp.sra.ebi.ac.uk/vol1/fastq/[A-Z0-9/]+/SRR[0-9]+_1.fastq.gz',f) and row['run_accession']==Path(f).name.split('_')[0]
    return 'https://'+f
def get(item):
    i,row=item
    url=target(row); name=row['run_accession']
    length=row['fastq_bytes'].split(';')[0]
    data=parts/(name+'_'+str(i));hdr=parts/(data.name+'.headers')
    def ok():
        return data.exists() and data.stat().st_size==chunk and hdr.exists() and ('content-range: bytes %s-%s/%s'%(i,i+chunk-1,length)) in hdr.read_text(errors='ignore').lower()
    if ok():return
    for attempt in range(2):
        subprocess.run(['curl.exe','-fsS','--max-time','27','--connect-timeout','9','--max-filesize',str(chunk),'--range',f'{i}-{i+chunk-1}','-D',str(hdr),'-o',str(data),url],capture_output=True)
        if ok():return
    print('retry needed',i,name,flush=True)
def assemble():
    logs=[]
    for row in rows:
        srr=row['run_accession'];url=target(row);length=row['fastq_bytes'].split(';')[0]
        d=bytearray()
        for i in range(0,n,chunk):
            p=parts/(srr+'_'+str(i));hdr=parts/(p.name+'.headers')
            if p.exists() and p.stat().st_size==chunk and hdr.exists() and ('content-range: bytes %s-%s/%s'%(i,i+chunk-1,length)) in hdr.read_text(errors='ignore').lower():d.extend(p.read_bytes())
            else:break
        if d:
            assert d[:2]==b'\x1f\x8b'
            (out/(srr+'.part')).write_bytes(d)
        logs.append(dict(run=srr,srx=row['experiment_accession'],url=url,bytes=len(d),sha256=hashlib.sha256(d).hexdigest(),source_bytes=length,complete=len(d)==n,created=datetime.datetime.now(datetime.timezone.utc).isoformat()))
    (out/'manifest.json').write_text(json.dumps(logs,indent=2))
    print([row['bytes']//chunk for row in logs],flush=True)
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for i in range(0,n,chunk):
            list(pool.map(get,[(i,row) for row in rows]))
            assemble()
