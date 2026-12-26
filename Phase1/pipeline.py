"""CellTrace local, deterministic evidence pipeline. See 00_Project/Contracts.md."""
import bisect, csv, io, json, re, sys, urllib.request, urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path
ROOT=Path(__file__).resolve().parent
if (ROOT/'.pdf-deps').is_dir() and sys.version_info[:2]==(3,12):
    # Optional local Windows CPython 3.12 wheel. Other environments use pip.
    sys.path.append(str(ROOT/'.pdf-deps'))
for module in ['03_Knowledge_Base','04_AI_Extraction','06_Conflict_Detection','08_Web_App']:
    sys.path.insert(0,str(ROOT/module))
PROJECT=ROOT/'00_Project'
ARTICLES=json.loads((PROJECT/'Article_Context.json').read_text('utf8'))
with (PROJECT/'Expression_Context.tsv').open(encoding='utf-8-sig') as f:
    EXPRESS={(x['dataset'],x['gsm'],x['biosample'],x['srr']):x for x in csv.DictReader(f,delimiter='\t')}
DATA_ID=r'(?:GSE|GSM|PRJ(?:NA|EB|DB)|[SED]R[PRX]|SAM[NED][A-Z]?)\d{2,12}'
PAPER_ID=r'PMC\d{3,12}|\d{4,10}|10\.\d{4,9}/[-._()/:A-Z0-9]+'
VERSION='1.0.1'

def identifier(raw):
    """Normalize known links locally. Never request a user-supplied URL."""
    match=re.fullmatch(r'(PMID|PMCID|DOI)\s*[:：]?\s*(.+)',raw,re.I)
    prefix,value=(match[1].upper(),match[2]) if match else ('',raw)
    if re.match(r'https?://',value,re.I):
        url=urllib.parse.urlsplit(value)
        host=url.netloc.lower()
        path=urllib.parse.unquote(url.path).strip('/')
        if host in ('doi.org','dx.doi.org'):
            value=path
        elif host=='pubmed.ncbi.nlm.nih.gov' and path.isascii() and path.isdigit():
            value=path
        elif host in ('www.ncbi.nlm.nih.gov','pmc.ncbi.nlm.nih.gov') and re.fullmatch(r'(?:pmc/)?articles/PMC\d+',path,re.I):
            value=path.split('/')[-1]
        elif host=='www.ncbi.nlm.nih.gov' and path=='geo/query/acc.cgi':
            ids=urllib.parse.parse_qs(url.query).get('acc',[])
            value=ids[0] if len(ids)==1 and re.fullmatch(r'GS[EM]\d+',ids[0],re.I) else ''
        else:
            value=''
    value=value.upper()
    if prefix=='PMCID' and value.isdigit(): value='PMC'+value
    expected={'PMCID':r'PMC[0-9]{3,12}','PMID':r'[0-9]{4,10}','DOI':r'10\..+'}
    if prefix and not re.fullmatch(expected[prefix],value):
        raise ValueError(f'{prefix} 标签与所填编号不符，请检查编号类型。')
    return value

def parse_xml(body):
    if re.search(r'<!ENTITY',body,re.I): raise ValueError('请提交不含实体声明的开放 XML。')
    try: return ET.fromstring(body)
    except (ET.ParseError,LookupError) as exc: raise ValueError('XML 格式错误。') from exc

def verified_xml(pmc,ref):
    body=fetch('https://www.ebi.ac.uk/europepmc/webservices/rest/'+pmc+'/fullTextXML')
    doc=parse_xml(body)
    ids={}
    for node in doc.findall('./{*}front/{*}article-meta/{*}article-id'):
        kind=node.get('pub-id-type','').lower()
        key=(node.text or '').strip().upper()
        if kind in ('pmc','pmcid','pmcaid'):
            kind='pmcid'
            key=key if key.startswith('PMC') else 'PMC'+key
        ids.setdefault(kind,set()).add(key)
    field='pmcid' if ref.startswith('PMC') else 'pmid' if ref.isdigit() else 'doi'
    if ids.get('pmcid')!={pmc} or ids.get(field)!={ref.upper()}:
        raise ValueError('开放全文的论文编号与输入无法核对，已停止审查。')
    return pmc,body

def cardmatch(ref):
    return [c for c in ARTICLES if ref.upper() in (c['doc_id'],c['pmid'],c['doi'].upper())]

def fetch(url):
    request=urllib.request.Request(url,headers={'User-Agent':'CellTrace-local/1.0 (public literature lookup)'})
    with urllib.request.urlopen(request,timeout=32) as resp:
        data=resp.read(6_000_001)
    if len(data)>6_000_000: raise ValueError('全文大于 6 MB，请仅输入 Methods。')
    return data.decode('utf-8-sig')

def live_paper(ref):
    """Only for public identifiers explicitly entered with live lookup enabled."""
    base='https://www.ebi.ac.uk/europepmc/webservices/rest/'
    if ref.startswith('PMC'): term='PMC_ID:'+ref[3:]
    elif ref.isnumeric(): term='EXT_ID:'+ref+' AND SRC:MED'
    else: term='DOI:"'+ref+'"'
    try:
        if ref.startswith('PMC'): return verified_xml(ref,ref)
        q=urllib.parse.urlencode(dict(query=term,format='json',resultType='core',pageSize=5))
        hits=json.loads(fetch(base+'search?'+q))['resultList']['result']
        item=next((x for x in hits if ref.upper() in [str(x.get(k,'')).upper() for k in ('pmcid','pmid','doi')]),None)
        if not item: raise ValueError('Europe PMC 未返回与该编号完全一致的文献。')
        pmc=item.get('pmcid','')
        if not (re.fullmatch('PMC[0-9]+',pmc) and item.get('isOpenAccess')=='Y'):
            raise ValueError('未找到开放全文 XML。可使用有权限的本地 PDF 或粘贴 Methods。')
        return verified_xml(pmc,ref)
    except (OSError,KeyError,TypeError,AttributeError,UnicodeError,json.JSONDecodeError) as exc:
        raise ValueError('Europe PMC 暂时无法读取，请重试或使用本地文本。') from exc

def parse_pdf(data):
    if not isinstance(data,bytes) or len(data)>12*1024**2 or not data.startswith(b'%PDF-'):
        raise ValueError('请提供 12 MB 以内的有效 PDF。')
    try:
        from pypdf import PdfReader
    except ImportError as exc: raise ValueError('PDF 需要 pypdf。请按 README 安装，或粘贴 Methods。') from exc
    try:
        doc=PdfReader(io.BytesIO(data))
        if doc.is_encrypted: raise ValueError('暂不支持加密 PDF。')
        if len(doc.pages)>100: raise ValueError('PDF 超过 100 页，建议仅保留方法章节。')
        pages=[(i+1,p.extract_text() or '') for i,p in enumerate(doc.pages)]
    except Exception as e: raise ValueError('PDF 无法读取，请检查加密、页数和文件完整性。') from e
    if not any(t.strip() for _,t in pages): raise ValueError('没有可提取的文本层，请先做 OCR。')
    return pages

def samples_from_claims(claims,notices):
    """Retrieve explicit local records, keeping the most specific evidence per sample."""
    from knowledge import query,query_runs
    broad,precise,ignored,paired=set(),set(),set(),set()
    for c in claims:
        ids={x.upper() for x in c.get('accessions',[]) if re.fullmatch(DATA_ID,x,re.I)}
        if c.get('role') not in ('use','control','data_availability'):
            ignored.update(ids)
            continue
        projects={x for x in ids if x.startswith(('GSE','PRJ')) or re.fullmatch(r'[SED]RP\d+',x)}
        narrow=ids-projects
        precise.update(narrow)
        if narrow: paired.update(projects)
        else: broad.update(projects)
    def describe(intro,keys):
        if keys: notices.append(intro+'、'.join(sorted(keys)[:10])+(' 等' if len(keys)>10 else '')+'。')
    describe('引用、背景、否定或用途未明确的编号不自动展开，涉及 ',ignored-broad-precise-paired)
    if paired: describe('与具体记录同句的项目编号仅作线索，优先核查明示样本或测序记录，涉及 ',paired-broad)
    if len(precise)>128: notices.append('具体编号超过 128 个，仅展开按编号排序的前 128 个。')
    precise=set(sorted(precise)[:128])
    runs={x for x in precise if re.fullmatch(r'[SED]RR\d+',x)}
    rows={}
    def add(chunk):
        for r in chunk:
            rows.setdefault((r['dataset'],r['sample_id'],r['bioproject']),r)
    if runs:
        batch=query_runs(sorted(runs))
        add(batch)
        describe('快照中没有以下测序记录 ',runs-{x for r in batch for x in r['srr'].split(';')})
    missing=set()
    for key in sorted(precise-runs):
        chunk=query(key)
        if not chunk: missing.add(key)
        add(chunk)
    selected={r['dataset'] for r in rows.values()}
    if len(broad)>5: notices.append('提及项目超过五项，仅检查按编号排序的前五项。')
    for key in sorted(broad)[:5]:
        chunk=query(key)
        if not chunk: missing.add(key)
        if any(r['dataset'] in selected for r in chunk):
            notices.append(key+' 已有明示样本或测序记录，仅返回这些记录。')
        add(r for r in chunk if r['dataset'] not in selected)
    describe('快照中没有以下编号的样本明细 ',missing)
    if rows: notices.append('编号用于定位公开记录。仅凭共现不能将原文中的细胞、供方或分型归给样本。')
    return list(rows.values())

def run(value, kind='auto', *, live=False):
    from knowledge import query
    from extractor import extract
    from detector import audit
    mode='本地输入'; rows=[]; claims=[]; context=[]; notices=[]; results=[]; sets=[]
    from_text=False
    if kind not in ('pdf','text','xml','auto','id'): raise ValueError('不支持的输入类型。')
    if kind!='pdf' and (not isinstance(value,str) or not value.strip() or len(value)>6000000):
        raise ValueError('请输入有效编号或方法文本，最多 600 万字符。')
    if kind=='pdf':
        ref='PDF'
        # A section such as References can span pages. Preserve both the section
        # context and page-local text coordinates without joining separate lines.
        starts=[]; lines=[]; pages=parse_pdf(value)
        try: import fontTools.cffLib
        except ImportError: notices.append('当前环境未安装 fontTools，部分嵌入字体可能无法解码。请对照 PDF 原文检查引文。')
        for page,t in pages:
            starts.append(len(lines)+1)
            lines.extend(t.splitlines() or [''])
        claims=extract('\n'.join(lines),ref,'text')
        for c in claims:
            loc=re.fullmatch(r'line (\d+)(.*)',c['location'])
            if not loc: continue
            number=int(loc[1])
            index=bisect.bisect_right(starts,number)-1
            c['location']=f'p. {pages[index][0]} · line {number-starts[index]+1}{loc[2]}'
    else:
        raw=value.strip().lstrip('\ufeff').strip()
        ref=identifier(raw) if kind in ('auto','id') else ''
        if kind in ('auto','id') and re.fullmatch(DATA_ID,ref):
            rows=query(ref)
            if not rows: raise ValueError('本地快照没有该编号的样本记录。请核对编号或载入对应证据。')
            mode='本地快照'
            ids={r['dataset'] for r in rows}
            papers={c['doc_id'] for c in ARTICLES if ids.intersection(c['accessions'])}
            context=[c for c in ARTICLES if c['doc_id'] in papers]
        elif kind in ('auto','id') and re.fullmatch(PAPER_ID,ref):
            context=cardmatch(ref)
            rows=query(ref)
            if context:
                mode='开放论文摘录缓存'
                sets=sorted({x for c in context for x in c['accessions']})
                notices.append('此处仅覆盖列出的开放段落。AI 语境卡与规则重读结果分开显示。')
                seen=set()
                for c in context:
                    if (c['location'],c['quote']) in seen: continue
                    seen.add((c['location'],c['quote']))
                    for x in extract(c['quote'],c['doc_id'],'text'):
                        x.update(url=c['url'],location=c['location']+' · '+x.get('location',''))
                        claims.append(x)
            elif live:
                pmc,body=live_paper(ref)
                mode='实时 Europe PMC'
                claims=extract(body,pmc,'xml')
                for c in claims: c['url']=f'https://pmc.ncbi.nlm.nih.gov/articles/{pmc}/'
            elif rows:
                mode='本地文献索引'
                notices.append('数据库中仅有研究级文献链接，此次未检查论文全文。')
            else: raise ValueError('论文不在离线摘录中。可启用公开编号联网检索，或输入 Methods、XML、PDF。')
        elif kind=='id' or (kind=='auto' and re.match(r'^(?:https?://|(?:GS[EM]|PRJ|PMC|[SED]R[PRX]|SAM[NED]|10\.)[A-Z0-9_.:/-]*$)',raw,re.I)):
            raise ValueError('编号格式无法识别。请检查 GSE、BioProject、PMID、PMCID 或 DOI，粘贴段落请选 Methods。')
        else:
            if kind=='auto': kind='xml' if raw.startswith('<') else 'text'
            ref='Methods' if kind=='text' else 'JATS XML'
            if kind=='xml': parse_xml(raw)
            claims=extract(raw,ref,kind)
    if claims:
        if not context and not rows:
            from_text=True
            rows=samples_from_claims(claims,notices)
        elif sets:
            notices.append('原文提及的系列仅作核查线索，不能据此将供方或分型赋给样本。')
    for dataset in sets[:5]:
        if any(r['dataset']==dataset for r in rows):continue
        chunk=query(dataset)
        if chunk: rows.extend(chunk)
        else: notices.append(dataset+' 在快照中没有样本明细。')
    if len(sets)>5: notices.append('提及系列超过五项，仅列出按编号排序的前五项供核对。')
    if not rows and not claims and not context: raise ValueError('在指定范围内未检出支持的细胞系声明。请核对原文或扩大上下文。')
    if not rows: notices.append('缺少可核验的样本链，未进行分型与实验设计推断。')
    if context: notices.append('语境卡由本次 AI 阅读生成，段落已做字面校验，尚待人工复核。')
    if claims:
        results.extend(x for x in audit(rows,claims) if x['rule_id'].startswith('T-') and not (rows and x['rule_id']=='T-NONE'))
    partitions={}
    for row in rows:
        partitions.setdefault((row['dataset'],row.get('bioproject','')),[]).append(row)
        exp=EXPRESS.get(tuple(row.get(k,'') for k in ['dataset','gsm','biosample','srr']))
        if exp: row['expression']=exp
    for (ds,proj),chunk in partitions.items():
        partial=from_text and len(chunk)<int(chunk[0].get('selected_n') or 0)
        if partial: notices.append(ds+' 仅核查原文明示的部分记录，未推断整个研究的实验比较。')
        for x in audit(chunk,[]):
            if partial and x['rule_id'].startswith('D-'): continue
            results.append(dict(x,dataset=ds,bioproject=proj))
    series=[]
    if rows:
        with (ROOT/'05_Evidence_Integration'/'Series.tsv').open(encoding='utf-8-sig') as f:
            for s in csv.DictReader(f,delimiter='\t'):
                selected=[r for r in rows if r['dataset']==s['dataset']]
                if selected:
                    s.pop('members',None)
                    rep=selected[0]
                    s.update(returned_n=len(selected),**{key:rep.get(key,'') for key in ('series_n','selected_n','pmid','pmcid','paper_basis')})
                    series.append(s)
    return dict(query=ref,mode=mode,series=series,claims=claims,rows=rows,results=results,context=context,notices=notices,
                version=VERSION,human_review='PENDING')


