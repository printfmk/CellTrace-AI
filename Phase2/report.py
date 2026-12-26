"""Deterministic, script-free scientific report. Relative links point inside an exported run."""
from pathlib import Path
import math,csv,html,json
from collections import Counter
from textwrap import wrap
def h(x):
    if isinstance(x,float):return f'{x:.5g}'
    if isinstance(x,(dict,list)):x=json.dumps(x,ensure_ascii=False)
    return '—' if x is None or x=='' else html.escape(str(x),quote=True)
def link(p,name):return f'<a href="{h(p)}">{h(name)} ↗</a>'
def tab(names,rows):
    return '<div class="rail" tabindex="0"><table><thead><tr>'+''.join('<th>'+h(x)+'</th>' for x in names.split('|'))+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(x)+'</td>' for x in row)+'</tr>' for row in rows)+'</tbody></table></div>'
def block(title,content,source=None):
    return '<section><h2>'+title+'</h2>'+content+('<p>'+link(source,'查看计算表')+'</p>' if source else '')+'</section>'
style="""
*{box-sizing:border-box}body{margin:0;background:#f3f6f8;color:#182d3e;font:15px/1.65 "Segoe UI","Microsoft YaHei",sans-serif}main{width:min(1140px,94%);margin:28px auto 80px}header,section{padding:24px 28px;border:1px solid #dce4e8;border-radius:14px;background:white;margin:16px 0}header{background:#10374a;color:#fff}header p,header small{color:#cde4ea}small{display:block;color:#536975;font-size:13px;overflow-wrap:anywhere}a{color:#006d68;text-decoration:underline;text-underline-offset:3px}header a{color:#aff4e0}h1,h2,h3,p{margin:7px 0;overflow-wrap:anywhere}h1{font-size:28px}h2{font-size:20px}h3{font-size:16px}p{color:#41596a}b{color:#00675e}summary{color:#00675e;cursor:pointer;font-weight:600}details{border-top:1px solid #dfe8eb;padding:12px 0}.rail{max-height:500px;overflow:auto;margin:12px 0}table{border-collapse:collapse;width:100%;font-size:14px}th,td{padding:10px 9px;white-space:normal;overflow-wrap:anywhere;border-bottom:1px solid #e1eaed;text-align:left;vertical-align:top;min-width:86px;font-variant-numeric:tabular-nums}th{background:#ebf3f6;white-space:nowrap;position:sticky;top:0;z-index:2}td:first-child{min-width:120px}tr:target,tr:hover{background:#eff9f5}aside{padding:12px 16px;border-left:3px solid #c17812;background:#fff4dc;color:#79501a;margin:12px 0}svg{width:100%;max-height:460px}li{margin:6px 0}code{font-size:13px;word-break:break-word}
@media(max-width:680px){header,section{padding:14px}h1{font-size:22px}h2{font-size:18px}}
@media print{body{background:white}main{width:100%}header,section{border:0;color:#182d3e;padding:5px}header a,header small,header p{color:#24445a}.rail{overflow:visible;max-height:none}td,th{min-width:0!important;position:static;white-space:normal;padding:3px;font-size:8pt}tr{break-inside:avoid}}
"""
def _pca_key(rows):
    """Pick one recorded factor for the plotted cohort, never mix fields within a legend."""
    factors={'group':'分组','condition':'处理条件'}
    def value(r,key):
        if r.get('status','matched')!='matched':return ''
        return (r.get(key) or '').strip()
    def score(key):
        labels=[v for r in rows if (v:=value(r,key))]
        return len(set(labels))>1,len(labels)
    # Prefer a varying factor, then better coverage. A tie retains the group convention.
    key=max(factors,key=score)
    if not score(key)[1]:key=None
    heading=f'按{factors[key]}（{key}）着色' if key else '无可用分组或处理条件'
    if any(r.get('scenario') for r in rows):heading+=' · 含假设映射'
    def entry(r):
        if r.get('status')=='ambiguous':return ('ambiguous','映射有歧义')
        if r.get('status','matched')!='matched':return ('unmatched','未匹配')
        if key and (v:=value(r,key)):return ('level',v)
        return ('missing',f'未提供{factors[key]}' if key else '未提供分组信息')
    items={r['id']:entry(r) for r in rows}
    counts=Counter(items.values())
    colors=['#007469','#b44e13','#5864b6','#893e85','#267ab2','#846622','#a13858']
    neutral={'ambiguous':'#87611e','unmatched':'#858d96','missing':'#566773'}
    palette={}
    for item in sorted(counts,key=lambda x:(x[0]!='level',x[1])):
        kind,name=item
        palette[item]=neutral[kind] if kind!='level' else colors[len(palette)%len(colors)]
    return key,heading,items,counts,palette

def _svg_legend(heading,labels):
    """Keep a readable key in the standalone SVG, including long source labels."""
    y=407
    body=f'<text x="70" y="{y}" font-size="15" font-weight="600">{h(heading)}</text>'
    for j in range(0,len(labels),2):
        lines=1
        for col,(color,label) in enumerate(labels[j:j+2]):
            x=70+378*col
            body+=f'<rect x="{x}" y="{y+16}" width="10" height="10" rx="5" fill="{color}"/>'
            parts=wrap(label,width=23 if not label.isascii() else 39,break_on_hyphens=False)
            lines=max(lines,len(parts))
            for i,part in enumerate(parts):
                body+=f'<text x="{x+17}" y="{y+26+i*19}" font-size="14">{h(part)}</text>'
        y+=26+(lines-1)*19
    return body,y+20

def chart(data,records,export=None):
    pcs=data['pcs'];nm={r['id']:r for r in records}; nums={r['id']:i for i,r in enumerate(records,1)}
    def axis(key):
        vals=[float(r.get(key,0)) for r in pcs]
        pad=max((max(vals)-min(vals))*.09,1e-6)
        return min(vals)-pad,max(vals)+pad
    x0,x1=axis('pc1');y0,y1=axis('pc2')
    key,heading,items,counts,palette=_pca_key([nm[p['id']] for p in pcs])
    labels=[(c,f'{item[1]} (n={counts[item]})') for item,c in palette.items()]
    label=lambda i:f"PC{i+1}  {100*data['variance'][i]:.1f}%" if len(data['variance'])>i else 'PC2  未定义'
    def frame(body,height):
        return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 860 {height}" role="img" data-color-by="{key or "none"}" '
                f'aria-label="表达主成分，{h(heading)}，数字对应样本表行号"><rect width="100%" height="100%" fill="white"/>'
                f'<g font-family="Segoe UI,sans-serif" font-size="13" fill="#344f61">{body}</g></svg>')
    svg=''
    for i in range(5):
        x=70+186*i;y=24+75*i
        svg+=f'<path d="M{x} 24V324M70 {y}H814" stroke="#dee8eb"/><text x="{x}" y="345" text-anchor="middle">{x0+(x1-x0)*i/4:.3g}</text><text x="60" y="{y+5}" text-anchor="end">{y1-(y1-y0)*i/4:.3g}</text>'
    svg+=f'<text x="440" y="372">{label(0)}</text><text x="30" y="14">{label(1)}</text>'
    occupied=[]
    for pc in pcs:
        r=nm[pc['id']];i=nums[r['id']];item=items[r['id']];c=palette[item]
        tip=[r['sample'],item[1]]
        if r.get('scenario'):tip.append('假设映射')
        if item[0]=='level':
            other='condition' if key=='group' else 'group'
            if r.get(other):tip.append(r[other])
        x=70+744*(pc['pc1']-x0)/(x1-x0);y=24+300*(y1-pc.get('pc2',0))/(y1-y0)
        for a in range(80):
            angle=a*2.4;tx=x+math.cos(angle)*(13+a*.93);ty=y+math.sin(angle)*(13+a*.93)
            if 68<tx<834 and 17<ty<324 and all(abs(tx-ox)>19 or abs(ty-oy)>15 for ox,oy in occupied):break
        occupied.append((tx,ty))
        svg+=f'<a href="#r{i}"><title>{h(" · ".join(tip))}</title><line x1="{x}" y1="{y}" x2="{tx}" y2="{ty}" stroke="{c}" opacity=".46"/><circle cx="{x}" cy="{y}" r="4.3" fill="{c}"/><text x="{tx}" y="{ty+4}" fill="{c}" stroke="white" stroke-width="3" paint-order="stroke" text-anchor="middle" font-weight="700">{i}</text></a>'
    if export is not None:
        key_svg,height=_svg_legend(heading,labels)
        Path(export).write_text(frame(svg+key_svg,height),'utf8')
    legend='<strong>'+h(heading)+'</strong>　'+'　'.join(f'<span style="color:{c}">● {h(s)}</span>' for c,s in labels)
    return frame(svg,380),legend
def render(run,d):
    rec=d['records'];mol=d['molecular'];design=d['design'];gen=d['genetic'];a=d['analysis']
    nm={r['id']:r['sample'] for r in rec}
    def names(ids):return '、'.join(h(nm.get(k,k)) for k in ids)
    sections=[]
    note='基于输入观测的探索性计算，未使用外部分型答案。'
    if mol:
        note+=f" {mol['n_features']} 个特征，{h(mol['transform'])}。"
        types=sorted({r.get('cell_type') for r in rec if r.get('cell_type')})
        if types:
            note+=' GEO 登记的细胞类型为 '+h('、'.join(types[:5]))+(' 等' if len(types)>5 else '')+'。'
        if d.get('qc',{}).get('scale_note'):
            note+=' '+h(d['qc']['scale_note'])
        note+=' '+link('molecular/gene_qc.tsv','逐行特征质控')+'　'+link('molecular/qc.tsv','样本质控')
        if (run/'selection.json').exists():note+='　'+link('selection.json','附件选择与排除依据')
        if (run/'species.json').exists():note+='　'+link('species.json','逐列物种与排除记录')
    if gen:note+=f" {gen['variants']} 个位点，{gen['callable']} 个有效样本位点调用。"
    lead='<header><small>CELLTRACE AI　/　STAGE A　·　'+h(d['run'])+'</small><h1>独立分析结果</h1><p>'+h(a['summary'])+'</p></header>'
    alert='<aside>未证明缩写与登记组逐一对应。本页按显式采纳的候选映射展示情景，不能当作确定的样本归属。</aside>' if a['scenario'] else ''
    sections.append(block('如何解读本次结果',alert+'<h3>依据</h3><p>'+note+'</p><h3>仍不能确定</h3><p>处理、批次、组成和遗传背景可能同时改变观测。没有独立培养信息时仅报告描述量。相似性不足以证明具体细胞身份。</p>'+link('inputs.json','输入校验')+'　'+link('blind_seal.json','匿名计算封存')+'　'+link('steps.json','检查路径')))
    if mol:
        svg,legend=chart(mol,rec,run/'pca.svg')
        nearest=mol['nearest']
        fc=[r for r in nearest if r['flag']]
        msg='；'.join(h(nm[x['id']])+'，稳健 z '+h(x['score'])+'，替代距离'+('仍标记' if x.get('alternate_flag') else '未标记') for x in fc) or '没有记录超过预设的局部距离筛查线，不能据此排除其他异常。'
        sections.append(block('样本结构与异常线索',f'<p>{msg}</p>{svg}<p>{legend}</p><small>点击数字可定位样本。着色在坐标冻结后进行，n 为图中记录数。近邻在替代距离下重合 {sum(bool(x["stable"]) for x in nearest)} / {len(nearest)} 条。多次计算共享同一矩阵。</small><p>'+ '　'.join(link('molecular/'+file,n) for file,n in [('pca.tsv','坐标'),('correlation.tsv','相关'),('distance.tsv','距离'),('cluster.tsv','层次聚类'),('flags.tsv','质控标记'),('alternate_distance.tsv','替代距离')])+'</p>','molecular/nearest.tsv'))
    nn={k['id']:k for k in mol['nearest']} if mol else {}
    rs=[]
    for i,r in enumerate(rec,1):
        n=nn.get(r['id'],{})
        conf='假设映射' if r.get('scenario') else r.get('status')
        rs.append([f'<span id="r{i}">{i} · {h(r["sample"])}</span><small>{h(r.get("accession"))}</small>',h(conf),h(r.get('group'))+' / '+h(r.get('condition')),h(r.get('batch'))+' / '+h(r.get('unit')),h(nm.get(n.get('neighbor'))),h(n.get('distance')),h(n.get('score')),h(r.get('reason') or r.get('evidence') or r.get('source'))])
    sections.append(block('样本对应与近邻',tab('样本 / 登记号|匹配|组 / 条件|批次 / 单元|第一近邻|距离|稳健 z|依据',rs)+f'<p>有 {len(d["excluded"])} 条未纳入的元数据。'+link('mapping/excluded.tsv','排除清单')+'　'+link('mapping/corrections.json','更正记录')+'</p>','mapping/records.tsv'))
    if mol:
        fs=design['factors'];cc=design['contrasts']
        content=f'<p>加性设计秩 {design["rank"]} / {design["columns"]}。距离为 1 − Pearson r 的中位数。边际 R² 不能相加，样本对没有当作独立重复。</p>'
        content+=tab('因素|水平与记录数|水平内距离|水平间距离|边际 R²|偏 R²|同水平近邻比例',[[h(f[k]) for k in ['factor','counts','within','between','r2','partial_r2','agreement']] for f in fs])
        for f in design.get('cross',[]):
            content+=f'<p>跨 {h(f["across"])} 检查 {h(f["factor"])} 一致率　{h(f["agreement"])}（可比较 {f["n_eligible"]} 条），例外　{names(f["exceptions"]) or "无记录"}。</p>'
        content+='<p>'+link('design/contingency.tsv','列联表')+'　'+link('design/contrast_matrices.tsv','对比设计矩阵')+'</p>'
        sections.append(block('登记因素与设计可辨识性',content,'design/factors.tsv'))
        if design.get('factorial'):
            f=design['factorial']
            content=tab('位置|登记组|记录数',[[k,h(g),n] for k,g,n in zip(('对照','A','B','AB'),f['labels'],f['sizes'])])
            content+='<p>'+h(f['note'])+' 差中差绝对值的中位数为 '+h(f['median_absolute_difference'])+'。</p>'
            sections.append(block('双因素探索 · 四组差中差',content,'design/'+f['file']))
        content='<p>效应为变换后右侧平均值减左侧平均值。逐一删除范围衡量单条记录的影响，不是置信区间。展示按绝对差异排序的前列特征，不给出显著性断言。</p>'
        for c in cc:
            status={True:'在已知设计下可估计',False:'设计混叠',None:'不可确认'}[c['estimable']]
            content+=f'<details><summary>{h(c["id"])} · {h(c["stratum"])}　{h(c["right"])} − {h(c["left"])}　|　中位绝对差 {h(c["median_abs_delta"])}</summary>'
            content+=f'<p>{status}，秩 {c["rank"]}/{c["columns"]}。左侧 {names(c["ids_left"])}。右侧 {names(c["ids_right"])}。</p><small>'+h(' '.join(c['limitations']))+'</small>'+tab('特征|左均值|右均值|差|删除下界|删除上界',[[h(x[k]) for k in ['gene','left_mean','right_mean','delta','low','high']] for x in c['top']])+link('design/'+c['file'],'全部特征')+'</details>'
        content+='<p>'+h(' '.join(mol['warnings']+design['warnings']))+'</p>'
        sections.append(block('条件内表达对比',content,'design/contrasts.tsv'))
    if a.get('extra'):
        check=tab('候选|近邻|相关|同层|主 z|替代 z|高方差 z|候选到同层中位距|去候选层内中位距',[[h(r[k]) for k in ['sample','neighbor','correlation','same_stratum','z','spearman_z','variable_z','median_to_peers','peer_median_excluding']] for r in a['extra']])
        sections.append(block('异常复查 · 是否仍接近同层记录',check+'<p>孤立只表示相对距离较大。高近邻相关性与同层关系是反对简单误标解释的线索。</p>','isolation.tsv'))
    if a.get('joint'):
        sections.append(block('对比的遗传证据覆盖',tab('编号|层内|层间|三列情景秩|判断',[[h(q[k]) for k in ['id','within','between','rank_if_supported','interpretation']] for q in a['joint']]),'joint.tsv'))
    if a.get('question'):
        q=a['question']
        rows=[[h(x[k]) for k in ('contrast','symbol','stratum','left','right','delta','low','high')] for x in a['targets']]
        sections.append(block('文献主张复算','<p>'+h(q['doi'])+' · '+h(q['locations'])+'</p><p>'+h(q['question'])+'</p>'+(tab('对比|基因|分层|左侧|右侧|差|下界|上界',rows) if rows else '<p>目标基因未能唯一匹配或没有可计算的对比。</p>')+'<p>'+h(q['boundary'])+'</p>','paper.tsv'))
    if gen:
        rows=[]
        with (run/'genetic/pairs.tsv').open(encoding='utf8') as stream:
            for t in csv.DictReader(stream,delimiter='\t'):
                rows.append([h(nm[t['sample_a']]),h(nm[t['sample_b']])]+[h(t[k]) for k in ('shared','concordance','strict_shared','strict_concordance','status','reason')])
        txt=f'<p>接近 {gen["close"]}，差异候选 {gen["divergent"]}，弃判 {gen["abstained"]}。未观测的位点不计为参考型。{h(gen["limitations"])}</p>'
        sections.append(block('遗传背景 · 成对观测',txt+tab('样本一|样本二|共同位点|一致率|严格位点|严格一致率|判断|原因',rows[:1000])+link('genetic/coverage.tsv','覆盖度')+'　'+link('code/configs/genetics.json','判据配置'),'genetic/pairs.tsv'))
    hypotheses=[]
    for z in a['hypotheses']:
        hypotheses.append([h(z['hypothesis']),h(z['support']),h(z['counter']),h(z['need']),h(z['change']),link(z['path'],'依据')])
    sections.append(block('可检验的替代解释',tab('假设|当前线索|反例或限制|缺失观测|改变判断的条件|回查',hypotheses),'hypotheses.tsv'))
    sections.append(block('分析过程 · 确定性规则调度','<ol>'+''.join('<li>'+link(e['artifact'],e['action'])+'　'+h(e['reason'])+'</li>' for e in d['events'])+'</ol><small>保留报告所在运行目录后可打开相对链接。独立阶段默认停止，不自动读取外部身份表。</small>','seal.json'))
    return '<!DOCTYPE html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>CellTrace · 独立分析</title><style>'+style+'</style></head><body><main>'+lead+''.join(sections)+'</main></body></html>'

