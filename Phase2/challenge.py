"""Follow-up checks only after the anonymous output has been sealed."""
from pathlib import Path
import itertools,csv,collections,numpy as np,json
from ct2 import table,read
def isolation(run,records,mol,event):
    flags={f['id'] for f in mol['flags'] if f['code']=='isolation'}
    if not flags:return []
    lookup={r['id']:r for r in records};ids=read(run/'molecular/ids.json')
    d=list(csv.DictReader((run/'molecular/distance.tsv').read_text('utf8').splitlines(),delimiter='\t'))
    matrix=np.array([[float(r[i]) for i in ids] for r in d])
    assert [row['id'] for row in d]==ids
    result=[]
    for nn in mol['nearest']:
        i=nn['id']
        if i not in flags:continue
        a=lookup[i];b=lookup[nn['neighbor']]
        same=[r['id'] for r in records if r['id'] in ids and r.get('status')=='matched' and r['id']!=i and r.get('group') and r.get('condition') and (a.get('group'),a.get('condition'))==(r.get('group'),r.get('condition'))] if a['status']=='matched' else []
        inside=[matrix[ids.index(x),ids.index(y)] for x,y in itertools.combinations(same,2)]
        to=[matrix[ids.index(x),ids.index(i)] for x in same]
        row=dict(sample=a['sample'],neighbor=b['sample'],correlation=nn['correlation'],same_stratum=nn['neighbor'] in same if same else None,
                 z=nn['score'],spearman_z=nn['alternate_score'],variable_z=nn['variable_score'],other_records=len(same),
                 median_to_peers=float(np.median(to)) if to else None,peer_median_excluding=float(np.median(inside)) if inside else None)
        result.append(row)
    table(run/'isolation.tsv',result)
    event('组内复查','孤立分数越界，检查替代特征、同层近邻及去除候选后的参照距离','isolation.tsv',result)
    return result

def joint(run,design,gen,event):
    if not gen or not design or not design['contrasts']:return []
    pairs={frozenset([r['sample_a'],r['sample_b']]):r['status'] for r in csv.DictReader((run/'genetic/pairs.tsv').read_text('utf8').splitlines(),delimiter='\t')}
    results=[]
    for c in design['contrasts']:
        a,b=c['ids_left'],c['ids_right']
        def evidence(it):return collections.Counter(pairs.get(frozenset(key),'missing') for key in it)
        within=evidence(itertools.chain(itertools.combinations(a,2),itertools.combinations(b,2)))
        between=evidence(itertools.product(a,b))
        total=sum(within.values())+sum(between.values())
        explicit=(min(len(a),len(b))>=2 and sum(within.values())==within['close'] and sum(between.values())==between['divergent'])
        flag='背景差异候选与比较组别重合，需独立复测，无法区分其贡献' if explicit else '未满足全覆盖且层内接近、层间差异的要求，不能确认或排除背景混杂'
        rank=None
        if explicit:
            order=a+b
            anchor=order[0]
            bg=[int(key!=anchor and pairs.get(frozenset([key,anchor]))=='divergent') for key in order]
            rank=int(np.linalg.matrix_rank(np.column_stack([np.ones(len(order)),[int(k in b) for k in order],bg])))
        results.append(dict(id=c['id'],within=dict(within),between=dict(between),total=total,rank_if_supported=rank,interpretation=flag))
    table(run/'joint.tsv',results)
    event('对照独立遗传观测','表达和位点表具有精确同名样本，检查各对比的成对覆盖。背景条件只按遗传观测定义。','joint.tsv',results)
    return results

