"""Post-freeze sensitivity analysis on a fixed filtered expression matrix. No threshold fitting."""
from pathlib import Path
import sys,csv,numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ct2 import read,table,verify,dump,digest,stamp
def run(p,out):
    verify(p)
    d=read(p/'independent.json')
    names={r['id']:r['sample'] for r in d['records']}
    flagged={f['id'] for f in d['molecular']['flags']}
    x=np.load(p/'molecular/normalized.npy',allow_pickle=False)
    ids=read(p/'molecular/ids.json')
    rows=[]
    for c in d['design']['contrasts']:
        if c['units_known'] or min(c['n_left'],c['n_right'])<2:continue
        a,b=c['ids_left'],c['ids_right']
        def mean(group,omit):return x[:,[ids.index(i) for i in group if i!=omit]].mean(axis=1)
        raw=mean(b,None)-mean(a,None)
        assert abs(np.median(abs(raw))-c['median_abs_delta'])<1e-10
        with (p/'design'/c['file']).open(encoding='utf8') as f:recorded=[float(t['delta']) for t in csv.DictReader(f,delimiter='\t')]
        assert np.allclose(recorded,raw,atol=1e-10,rtol=0)
        current=[]
        for i in a+b:
            z=mean(b,i)-mean(a,i)
            current.append(dict(contrast=c['id'],stratum=c['stratum'],left=c['left'],right=c['right'],
                                sample=names[i],flagged=i in flagged,included=len(a+b),features=len(raw),
                                original_median_abs_delta=np.median(abs(raw)),omit_median_abs_delta=np.median(abs(z)),
                                median_abs_change=np.median(abs(z-raw)),q90_abs_change=np.quantile(abs(z-raw),.9),
                                direction_reversals=int(((raw*z<0)&(abs(raw)>1e-10)&(abs(z)>1e-10)).sum())))
        for r in current:r['impact_rank_desc']=1+sum(t['median_abs_change']>r['median_abs_change'] for t in current)
        rows.extend(current)
    out=Path(out)
    if out.is_relative_to(p):raise ValueError('write outside A')
    if out.exists():raise FileExistsError(out)
    table(out,rows)
    dump(out.with_suffix('.json'),dict(posthoc=True,utc=stamp(),source_seal=digest(p/'seal.json'),table=digest(out),script=digest(Path(__file__)),scope='Fixed transform and feature set, remove one record at a time. Skip known units, do not assume independence. Rank within contrasts, no automatic exclusion.'))
    print([r for r in rows if r['flagged']])
if __name__=='__main__':run(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
