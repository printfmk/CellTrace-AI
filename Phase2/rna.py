"""Quality-limited RNA coverage survey. Circular UCSC mm10 chrM alone cannot identify background."""
import csv,gzip,json,collections,zlib,hashlib
import numpy as np
def tsv(path,header,records):
    with path.open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(records)
def measure(blind,out,cfg):
    fa=gzip.decompress((blind/'reference.gz').read_bytes()).splitlines()
    if not fa[0].startswith(b'>chrM'):raise ValueError('Expected mouse mtDNA reference')
    ref=b''.join(fa[1:]).upper()
    n=len(ref)
    if not 15000<n<17500:raise ValueError('Unexpected reference size')
    circ=ref+ref[:512]
    k=cfg['seed']
    index=collections.defaultdict(list)
    for i in range(n):
        seed=circ[i:i+k]
        if b'N' not in seed:index[seed].append(i)
    def place(s,q):
        hits=[]
        for strand,t,qs in [(0,s,q),(1,s.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1],q[::-1])]:
            starts=set()
            for j in range(0,len(s)-k+1,k):
                for loc in index.get(t[j:j+k],[]):starts.add((loc-j)%n)
            for pos in starts:
                d=sum(x!=y for x,y in zip(circ[pos:pos+len(t)],t))
                if d<=cfg['max_mismatches']:hits.append((pos,strand,t,qs))
        if len(hits)==1:return hits[0]
    samples=json.loads((blind/'reads.json').read_text())
    stats=[];calls=[];arrays=[]
    for sid in samples:
        data=(blind/(sid+'.part')).read_bytes()
        lines=zlib.decompressobj(31).decompress(data).split(b'\n')
        reads=(len(lines)-1)//4
        counts=np.zeros((n,4),dtype=int)
        seen=set();matched=0
        for i in range(0,reads*4,4):
            header,s,plus,q=lines[i:i+4]
            if not header.startswith(b'@') or not plus.startswith(b'+') or len(s)!=len(q) or not 80<=len(s)<=512:raise ValueError('Malformed public FASTQ record')
            z=place(s,q)
            if not z:continue
            pos,strand,t,qs=z;matched+=1
            if (pos,strand) in seen:continue
            seen.add((pos,strand))
            for j in range(cfg['trim'],len(t)-cfg['trim']):
                a=b'ACGT'.find(t[j:j+1])
                if a>=0 and qs[j]-33>=cfg['min_q']:counts[(pos+j)%n,a]+=1
        arrays.append(counts)
        depth=counts.sum(1)
        num=0
        for j in np.flatnonzero(depth):
            bases=counts[j]
            alt=bases.copy()
            if ref[j] in b'ACGT':alt[b'ACGT'.index(ref[j])]=0
            flag=depth[j]>=cfg['min_depth'] and max(alt)>=cfg['min_support'] and max(alt)/depth[j]>=cfg['min_fraction']
            num+=int(flag)
            calls.append([sid,int(j)+1,chr(ref[j]),*bases,depth[j],int(flag)])
        stats.append(dict(id=sid,bytes=len(data),records=reads,placed=matched,unique_starts=len(seen),
                       observed=int((depth>0).sum()),depth8=int((depth>=cfg['min_depth']).sum()),depth12=int((depth>=cfg['strict_depth']).sum()),alternate_sites=num))
    pairs=[]
    for i,a in enumerate(arrays):
        for j,b in enumerate(arrays[:i]):
            def compare(th):
                sa=a.sum(1);sb=b.sum(1)
                use=(sa>=th)&(sb>=th)&(a.max(1)>=.9*sa)&(b.max(1)>=.9*sb)
                total=int(use.sum());same=int((a[use].argmax(1)==b[use].argmax(1)).sum())
                return [total,same,same/total if total else '']
            pairs.append([samples[i],samples[j],*compare(cfg['min_depth']),*compare(cfg['strict_depth']),'abstain'])
    tsv(out/'coverage.tsv',stats[0].keys(),[list(r.values()) for r in stats])
    tsv(out/'pairs.tsv',['a','b','common8','equal8','agreement8','common12','equal12','agreement12','status'],pairs)
    tsv(out/'bases.tsv',['id','position_1based','ref','A','C','G','T','depth','candidate_alt'],calls)
    return dict(assay='mm10 chrM RNA-only prefix',libraries=len(samples),bases_reference=n,totals={k:sum(r[k] for r in stats) for k in ['records','placed','unique_starts','alternate_sites']},
                pairs=len(pairs),common8=[min(r[2] for r in pairs),max(r[2] for r in pairs)],common12=[min(r[5] for r in pairs),max(r[5] for r in pairs)],status='abstain',reason=cfg['limits'])

