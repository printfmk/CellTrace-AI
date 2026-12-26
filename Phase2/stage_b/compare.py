"""Optional separate post-freeze comparison. Explicit input must be a two-column review table."""
from pathlib import Path
from itertools import combinations
import csv,json,hashlib,sys,datetime,secrets,collections
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main(run,external):
    seal=run/'seal.json'
    hashes=json.loads(seal.read_text('utf8'))['files']
    if any(sha(run/f)!=v for f,v in hashes.items()):raise ValueError('阶段 A 已变化')
    if external.resolve().is_relative_to(run.resolve()):raise ValueError('对照表不得放在阶段 A 内')
    text=external.read_text('utf-8-sig')
    data=list(csv.DictReader(text.splitlines(),delimiter='\t' if '\t' in text.splitlines()[0] else ','))
    if not data or not {'sample','label'}<=set(data[0]):raise ValueError('须有 sample 和 label 两列')
    labels={}
    for r in data:
        if r['sample'] in labels:raise ValueError('外部同名样本不唯一')
        labels[r['sample']]=r['label'].strip()
    out=run.parent/(run.name+'_B_'+secrets.token_hex(4));out.mkdir()
    records=json.loads((run/'mapping/records.json').read_text('utf8'))
    pairs={}
    if (run/'genetic/pairs.tsv').exists():
        with (run/'genetic/pairs.tsv').open(encoding='utf8') as f:
            for r in csv.DictReader(f,delimiter='\t'):pairs[frozenset([r['sample_a'],r['sample_b']])]=r
    stats=collections.Counter()
    with (out/'compare.tsv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['sample_a','sample_b','label_a','label_b','genetic','status','reason'])
        for a,b in combinations(records,2):
            x=labels.get(a['sample'],'');y=labels.get(b['sample'],'')
            g=pairs.get(frozenset([a['id'],b['id']]),{}).get('status','unknown')
            if x.lower() in ('','unknown','na','未定') or y.lower() in ('','unknown','na','未定'):
                status,reason='缺失','没有对应的外部可比标签'
            elif g not in ('close','divergent'):
                status,reason='不可比较','A 无明确的遗传接近或差异证据，表达簇不作身份'
            else:
                status='方向一致' if (x==y)==(g=='close') else '方向分歧'
                reason=('外部标签相同' if x==y else '外部标签不同')+'，遗传背景判据 '+g+'，两者层级不同'
            w.writerow([a['sample'],b['sample'],x,y,g,status,reason]);stats[status]+=1
    (out/'summary.json').write_text(json.dumps(dict(stage='B',frozen_a=sha(seal),external=sha(external),created=datetime.datetime.now(datetime.timezone.utc).isoformat(),summary=stats,limit='仅比较样本对方向，不把背景相似等同于身份一致。外部分类不作真值，同源测序不增加重复数。'),ensure_ascii=False,indent=2),'utf8')
    print(out)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
