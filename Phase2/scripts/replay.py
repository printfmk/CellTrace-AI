"""Re-run the seven demonstrations from local molecular inputs. Never loads earlier results."""
import sys,os,concurrent.futures,json,datetime,secrets
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from ct2 import execute,read,verify,dump
from run_probe import batch
def main():
    os.chdir(root)
    jobs={item['id']:item['options'] for item in read('configs/examples.json')}
    opts=dict(jobs['study']);opts.pop('paper',None)
    plan={'culture':jobs['culture'],'study_strict':opts,'study_scenario':dict(jobs['study'],accept_provisional=True),
          'transfer':jobs['transfer'],'mouse_dna':jobs['genome'],
          'mouse_fragment':dict(genotypes='inputs/genetics/fragment/mgp_v5.tsv',provenance='inputs/genetics/fragment/source.json'),
          'rna_prefix':None}
    token=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')+'_'+secrets.token_hex(3)
    def one(key):
        name=key+'_'+token
        path=batch(1048576,name,None) if plan[key] is None else execute(dict(plan[key],name=name))[0]
        count=verify(path)
        print(key,count,'files',path/'report.html',flush=True)
        return (key,path.name)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        results=dict(pool.map(one,plan))
    p=root/'runs'/('replay_'+token+'.json')
    dump(p,results)
    print(p)
if __name__=='__main__':main()
