"""One isolated numerical step. Python audit hook is an additional guard on trusted code, not an OS sandbox."""
import sys,os,json,io
from pathlib import Path
import contextlib
code=Path(__file__).resolve().parent
step=sys.argv[1]
base=Path.cwd().resolve()
dest=base/step
dest.mkdir(exist_ok=False)
options={
 'ingestion':(['source/matrix','source/metadata','source/settings.json'],['ingest.py','geo_excel.py']),
 'molecular':(['blind/X.npy','blind/genes.json','blind/ids.json','blind/scale.json','code/configs/statistics.json'],['molstats.py']),
 'genetic':(['blind/variants.tsv','code/configs/genetics.json'],['genetics.py']),
 'design':(['mapping/records.json','code/configs/statistics.json'],['design.py','molstats.py']),
 'rna':(['blind/reference.gz','blind/reads.json','code/configs/rna_probe.json'],['rna.py'])
}
allow,modules=options[step]
allowed={code/x for x in modules}|{base/x for x in allow}
if step=='ingestion':allowed.update(p.resolve() for p in (base/'source').glob('*') if p.is_file() and p.name.split('.')[0] in ('matrix','metadata'))
if step=='design':allowed.update(p.resolve() for p in (base/'molecular').rglob('*') if p.is_file())
if step=='rna':allowed.update(p.resolve() for p in (base/'blind').glob('*.part'))
runtime=[Path(p).resolve() for p in (sys.base_prefix,sys.prefix) if p]
seen=set()
def guard(event,args):
    if event in ('socket.connect','socket.getaddrinfo','subprocess.Popen','os.system','socket.bind'):raise PermissionError('No network or subcommands in computation')
    if event!='open' or not isinstance(args[0],(str,bytes,os.PathLike)):return
    path=Path(os.fsdecode(args[0])).absolute()
    if path==Path(os.devnull).absolute() or path.suffix=='.pyc' and not path.exists():return
    if path.is_relative_to(dest):return
    if any(path.is_relative_to(r) for r in runtime):return
    if path not in allowed:raise PermissionError('Read outside the '+step+' allowlist: '+str(path))
    if args[2]&(os.O_WRONLY|os.O_RDWR):raise PermissionError('Outputs must be separate')
    seen.add(path.relative_to(base).as_posix())
def read(p):return json.loads((base/p).read_text('utf8'))
def write(p,obj):(dest/p).write_text(json.dumps(obj,indent=2,allow_nan=False,ensure_ascii=False,default=str),'utf8')
sys.path.insert(0,str(code))
sys.addaudithook(guard)
try:
    import numpy as np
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
    if step=='rna':
        import rna
        result=rna.measure(base/'blind',dest,read('code/configs/rna_probe.json'))
    write('output.json',result)
finally:
    write('io.json',dict(step=step,opened=sorted(seen),runtime='isolated interpreter and dependencies listed in versions.json',network='denied',guard='worker.py'))

