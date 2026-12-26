"""Escaped HTML for both the web view and the self-contained export."""
import html,json,re
from pathlib import Path
from collections import Counter,defaultdict
HERE=Path(__file__).resolve().parent
ROLES={'citation':'引用','background':'背景','negated':'否定用株','data_availability':'数据可用性','use':'实际使用','control':'对照','unknown':'用途未明'}
def h(v):
    if v is None or v=='': return '—'
    if isinstance(v,(list,dict)): v=json.dumps(v,ensure_ascii=False)
    return html.escape(str(v),quote=True)
def link(url,label):
    if not url or not re.fullmatch(r'https?://[^\s<>"]+',str(url)): return h(label)
    return f'<a href="{h(url)}" target="_blank" rel="noreferrer">{h(label)} ↗</a>'
def badge(s):
    color={'直接冲突':'red','待核查':'amber','一致':'green','完全混杂':'red','部分混杂':'amber','组内混合':'amber','未见同类混杂':'green'}.get(s,'')
    return f'<span class="tag {color}">{h(s)}</span>'
def box(title,inside,desc='',anchor=''):
    return f'<section id="{anchor}"><div class="sec"><h2>{title}</h2><small>{desc}</small></div>{inside}</section>'
def table(head,body):
    return '<div class="scroll" tabindex="0"><table><thead><tr>'+''.join('<th scope="col">'+s+'</th>' for s in head.split('|'))+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+s+'</td>' for s in row)+'</tr>' for row in body)+'</tbody></table></div>'
def brand():
    return '''<span class="brand"><svg viewBox="0 0 36 36" aria-hidden="true" width="36" height="36"><rect width="36" height="36" rx="11" fill="#00665e"/><path stroke="#dffff4" stroke-width="2.8" stroke-linecap="round" fill="none" d="M26 13a9.5 9.5 0 1 0 0 10M18 18h11"/><circle cx="18" cy="18" r="3.5" fill="#9ee3be"/></svg>CellTrace <em>AI</em></span>'''
def doc(content,script='',title='细胞系证据审查'):
    return '<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta name="referrer" content="no-referrer"><title>CellTrace AI · '+h(title)+'</title><style>'+(HERE/'style.css').read_text('utf8')+'</style></head><body><header><div class="wrap">'+brand()+'<span class="headlabel">研究工作台　/　细胞系身份审查</span><small><i></i> 本地运行　·　Phase 1</small></div></header><main class="wrap">'+content+'</main><footer class="wrap">CellTrace AI　 /　 研究用途　 ·　 外部分型仅作证据线索，无法据此定位错误环节、推断因果或判定学术不端。</footer>'+script+'</body></html>'
def home():
    cards=''
    for n,(acc,name,desc,marker) in enumerate([
        ('GSE195710','编辑与乳酸处理','比较固定条件下的组间与组内差异。','A'),
        ('GSE267071','球体培养与基质','逐列查看哪些 MC38 表达记录有分型。','B'),
        ('GSE290134','亲本与衍生株','核查表达阳性反例及未确认的外部分型。','C')]):
        cards+=f'<button class="case" data-id="{acc}"><span class="index">0{n+1}</span><b>{name}</b><span>{desc}</span><strong>{acc} <span>↗</span></strong></button>'
    return doc('''<div class="intro"><div class="eyebrow">EVIDENCE REVIEW　 /　 MC38</div><h1>追溯细胞系证据</h1><p>从原始声明追到测序记录，检查身份差异可能影响哪些实验比较。</p></div>
<section class="entry"><nav><button aria-pressed="true" data-kind="id">数据集或论文编号</button><button aria-pressed="false" data-kind="text">Methods 文本</button><button aria-pressed="false" data-kind="pdf">PDF / XML</button></nav>
<div class="search"><input id="identifier" autocomplete="off" aria-label="研究或论文编号" placeholder="输入 GSE、BioProject、PMID、PMCID 或 DOI"><textarea id="methods" hidden rows="5" placeholder="粘贴包含细胞系、来源或分组描述的原文" aria-label="Methods 原文"></textarea><input id="file" hidden type="file" accept=".pdf,.xml" aria-label="本地 PDF 或 XML"><button class="primary" id="submit">开始审查　→</button></div>
<div id="network"><label><input type="checkbox" id="live"> 允许用公开论文编号查询 Europe PMC</label><small>支持 GEO、PubMed、PMC 与 DOI 链接</small></div><small id="private" hidden>仅在本机解析。文件上限 12 MB，PDF 需有文本层，文本与 XML 上限 600 万字符。</small>
<div role="alert" id="error" hidden></div></section>
<div id="examples"><div class="sec"><h2>公开案例</h2><small>真实数据　·　非盲测</small></div><div class="cases">'''+cards+'''</div>
<div class="more">更多入口　 <button data-id="GSE206443">MC38.7 亚系</button><button data-id="PRJNA1055481">样本标签核查</button><button data-id="PMC10030996">论文中的两个供方</button><button data-id="PMC12407359">论文到数据集</button></div></div>
<div id="workspace" hidden><div class="toolbar"><button id="reset">← 返回案例</button><div><button id="saveJson">导出 JSON</button><button id="saveHtml">下载 HTML 报告 ↓</button></div></div><article id="report"></article></div>''','<script>'+(HERE/'app.js').read_text('utf8')+'</script>')

def evidence_graph(rows):
    bands=defaultdict(Counter)
    for r in rows:
        k=(r['dataset'],r.get('group') or '未分组',r.get('condition') or '未知')
        bands[k][r.get('identity') or '未定']+=1
    parts=[]
    for (ds,g,c),bins in sorted(bands.items()):
        cells=''.join(f'<span class="node {"muted" if name=="未定" else ""}">{h(name)} × {n}</span>' for name,n in sorted(bins.items()))
        parts.append(f'<div class="flow"><b>{link("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="+ds,ds) if ds.startswith("GSE") else h(ds)}</b><span>→</span><div>{h(g)} <small> / {h(c)}</small></div><span>→</span><div class="nodes">{cells}</div></div>')
    return box('证据关系图',''.join(parts),'数据集 → 实验组 / 条件 → 外部分型与记录数','flow')

def detail(r):
    val=''.join('<div><b>'+title+'</b> '+h(r.get(k))+'</div>' for k,title in [('explanation','解释'),('evidence','证据'),('counts','列联表'),('scope','范围'),('limit','限制'),('action','复核')] if r.get(k))
    return '<details><summary>查看依据</summary>'+val+'</details>'

def render(d,fragment=False):
    rows=d['rows']; checks=d['results']; claims=d['claims']; context=d.get('context',[])
    designs=[r for r in checks if r.get('design')]
    cov=sum(bool(r.get('identity')) and r.get('level')=='SRR' for r in rows)
    conflicts=[r for r in checks if r.get('status')=='直接冲突' and not r.get('design')]
    art='<div class="sec"><h1>'+h(d['query'])+'</h1><small>'+h(d['mode'])+'　·　规则审查　·　人工待复核</small></div>'
    stats=[('样本记录',len(rows)),('同一测序可归类',f'{cov} / {len(rows)}' if rows else '未知'),('实验比较',len(designs)),('直接冲突规则命中',len(conflicts))]
    if not rows: stats=[('规则声明',len(claims)),('AI 语境卡',len(context)),('样本映射','未知'),('直接冲突规则命中',len(conflicts))]
    art+='<div class="stats">'+''.join(f'<div><small>{k}</small><b>{v}</b></div>' for k,v in stats)+'</div>'
    if d.get('notices'):
        art+='<div class="notices">'+''.join('<p class="note">'+h(x)+'</p>' for x in d['notices'])+'</div>'
    if rows:
        art+='<p class="note">可比分型只计相同测序编号且能归类的记录。未定包括未覆盖、未确认或证据矛盾。记录数不代表独立培养次数。</p>'
        if any(r.get('scope')=='selected subset' for r in rows):
            art+='<p class="note">本页只含入选样本或表达列，覆盖比例以入选记录为分母。系列中的其他细胞、条件或衍生株可能未收录。</p>'
        if all(not r.get('identity') for r in rows):
            art+='<p class="note">该范围没有可确认的外部分类。请检查原判与来源，单一位点或表达量无法确立新谱系。</p>'
    for s in d.get('series',[]):
        pm=' '.join(link('https://pubmed.ncbi.nlm.nih.gov/'+x+'/','PMID '+x) for x in s['pmid'].split(';') if x)
        excerpt='<b>'+h(s['title'])+'</b><p class="note">'+h(s['design'])+'</p>'
        excerpt+='<small>'+h(s['bioproject'])+'　·　系列 '+h(s['series_n'])+' 条 / 入选 '+h(s['selected_n'])+' 条 / 本次返回 '+h(s['returned_n'])+' 条</small>'
        excerpt+='<div><small>'+((pm+'　'+h(s['paper_basis'])) if pm else '未核实研究级论文链接，按数据集报告。')+'</small></div>'
        art+=box('GEO 原始声明',excerpt,link(s['url'],s['dataset']))
    if designs:
        labels={'complete':'完全混杂','partial':'部分混杂','clear':'未见同类混杂','mixed':'组内混合','insufficient':'证据不足'}
        body=[]
        for r in designs:
            label=labels.get(r['design'],r['design'])
            cells=[h(r.get('left'))+' ↔ '+h(r.get('right'))+'<small>'+h(r.get('dataset'))+'</small>',h(str(r.get('fixed','')).replace('condition=','条件 · ').replace('group=','组别 · ')),badge(label),h(r.get('n_covered'))+' / '+h(r.get('n_total')),h(r.get('rank'))+' / '+h(r.get('columns')),detail(r)]
            body.append(cells)
        art+=box('实验比较',table('比较的两组|固定条件|设计判断|覆盖|秩 / 列数|证据',body),'仅评估所列外部身份差异的混杂','compare')
    if rows:
        art+=evidence_graph(rows)
        body=[]
        for r in rows:
            runs=[x for x in str(r.get('srr') or '').split(';') if x]
            evidence=set((r.get('evidence_runs') or '').split(';'))
            srr=''
            for x in runs:
                srr+=link('https://www.ebi.ac.uk/ena/browser/view/'+x,x)
                if len(runs)>1:
                    srr+='<small>'+('匹配分型证据' if x in evidence else '无同次测序证据')+'</small>'
            if not srr: srr='—'
            if r.get('sample_runs') and r['sample_runs']!=r.get('srr'):
                srr+='<small>仅核查所选测序</small>'
            exp=r.get('expression')
            if exp: srr+=f'<small>Cdx2　{h(exp["value"])} {h(exp["unit"])}</small>'
            urls=[u for u in re.split(r'[;|\s]+',str(r.get('evidence_urls') or r.get('evidence_url') or '')) if u.startswith('http')]
            links=' '.join(link(u,'证据'+(str(i) if len(urls)>1 else '')) for i,u in enumerate(urls,1))
            extra='<details><summary>定位</summary>'+''.join('<div><b>'+h(k)+'</b> '+h(v)+'</div>' for k,v in r.items() if v and k not in ('url','evidence_url'))+'</details>'
            body.append([link(r.get('url'),r.get('gsm') or r.get('sample_id'))+'<small>'+h(r.get('title'))+'</small>'+('<small>表达列 '+h(r.get('column'))+'</small>' if r.get('column') else ''),h(r.get('cell_raw'))+'<small>'+h(r.get('group'))+' / '+h(r.get('condition'))+'</small>',h(r.get('biosample'))+'<small>'+h(r.get('srx'))+'</small>',srr,badge(r.get('identity') or '未定')+'<small>'+h(r.get('level'))+'</small>'+('<small>'+h(r.get('raw_call'))+'</small>' if r.get('raw_call') and r['raw_call']!=r.get('identity') else ''),links+extra])
        art+=box('声明与样本链',table('样本与原始标题|原始标签 / 分组|BioSample / 实验|测序记录|可比分类 / 粒度|来源',body),'展开定位可查看原始字段。表达量不参与身份判定。','samples')
    for title,items in [('AI 语境卡 · 缓存',context),('规则抽取 · 原文',claims)]:
        if not items: continue
        body=[]
        for r in items:
            role=ROLES.get(r.get('role'),r.get('role'))
            scope=('<small>'+h(r['scope_note'])+'</small>') if r.get('scope_note') else ''
            body.append([link(r.get('url'),r.get('doc_id'))+'<small>'+h(r.get('location'))+'</small>',h(r.get('cell_raw'))+'<small>'+h(r.get('source'))+' '+h(r.get('rrid'))+'</small>',h(r.get('quote'))+'<details><summary>全部字段</summary>'+h(r)+'</details>',(badge(role) if role else '')+'<small>'+h(r.get('experiment'))+'</small>'+scope])
        art+=box(title,table('文献位置|细胞 / 供方 / RRID|原文片段|实验语境',body),str(len(items))+' 条')
    other=[r for r in checks if not r.get('design')]
    if other:
        body=[[badge(r.get('status')),h(r.get('rule_id'))+'<small>'+h(r.get('severity'))+'</small>',h(r.get('sample_id')),h(r.get('explanation')),detail(r)] for r in sorted(other,key=lambda x:x.get('status')!='直接冲突')]
        art+=box('逐项核查',table('状态|规则 / 程度|涉及记录|判断依据|限制与建议',body),'规则命中可重叠，不能相加为独立样本数。')
    art+='<p class="note">CellTrace AI　·　v'+h(d.get('version'))+'</p>'
    return art if fragment else doc(art,title=d['query'])

