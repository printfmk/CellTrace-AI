"""Resume only uncovered bytes in the predetermined public prefixes. Run after earlier download attempts have stopped."""
from run_probe import collect,root,csv,Path
from resume_probe import target,subprocess,concurrent
import time,re,sys
dest=root/'dev/rescue';dest.mkdir(parents=True,exist_ok=True)
def get(r):
    name=r['run_accession']
    url=target(r)
    assert url.startswith('https://ftp.sra.ebi.ac.uk/')
    for j in range(30):
        data,known=collect(r,n)
        if all(known):
            print(name,'ok',n,flush=True);return
        start=known.index(0)
        end=min(n,start+65536,known.find(1,start) if known.find(1,start)>0 else n)
        path=dest/(name+'_'+str(start))
        result=subprocess.run(['curl.exe','-sfS','--max-filesize',str(end-start),'--range',f'{start}-{end-1}','--max-time','20','--connect-timeout','8','-D',str(path.with_suffix('.headers')),'-o',str(path),url],capture_output=True)
        if result.returncode:time.sleep(1)
    print(name,'incomplete',flush=True)
if __name__=='__main__':
    records=list(csv.DictReader((root/'reference/ena-probe.tsv').open(encoding='utf8'),delimiter='\t'))
    for n in (524288,1048576):
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(get,records))
