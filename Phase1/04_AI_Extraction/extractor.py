"""Offline claim candidates. No document leaves this process."""
import re
import xml.etree.ElementTree as ET
from ct_vocab import DASH, NAMES, DICTIONARY, canonical, HUMAN, MOUSE

VERSION = "rules-1.2.1"
ACCESSION = re.compile(r"(?<![A-Za-z0-9])(?:(?:GS[EM]|PRJ(?:NA|EB|DB)|SAM[NED](?:A|D)?|[SED]R[PRSX]|PMC)\d+|PMID\s*:?\s*\d+|10\.\d{4,9}/[-._;()/:A-Za-z0-9]+)(?![A-Za-z0-9])", re.I)
RRID = re.compile(r"(?<![A-Za-z0-9])(?:RRID\s*(?:[:：]|为|是)?\s*)?CVCL[_ -]([A-Za-z0-9]+)(?![A-Za-z0-9_])", re.I)
METHODS = r"method|cell lines?|cell culture|experimental|材料|方法|培养"
HEAD = re.compile(r"(?:materials and methods|methods|cell culture|cell lines|discussion|introduction|background|references|results|方法|细胞培养|引言|结果|参考文献)[:：]?",re.I)
TISSUE = r"\b(?:colorectal|colon(?:ic)?|melanoma|cervi(?:cal|x)|lung|breast)(?: (?:adeno)?carcinoma| cancer)?\b|结肠(?:腺)?癌|结直肠癌|黑色素瘤"
NEG_AUTH = r"(?:not|never|without|no)\s+(?:been |further |independently )?(?:authenticat\w*|STR(?: profiling)?)|(?:authentication|STR profiling) (?:was )?not (?:done|performed)|未(?:对[^。；，]{1,18}?)?(?:进行)?(?:身份)?鉴定"
AUTH = rf"{NEG_AUTH}|authenticat(?:ed|ion|ing)|\bSTR(?: profiling| analysis| testing)?\b|short tandem repeat|SNP (?:profiling|fingerprint\w*)|身份鉴定"
AUTH_RESULT = r"\b(?:match(?:ed)?|mismatch(?:ed)?|confirmed|discordant|concordant|verified|passed|failed)\b|不匹配|一致|失败"
USE = r"\b(?:we (?:used|tested|cultured)|obtained|purchased|grown|maintained|cultured|seeded|injected|implanted|inoculated|transduced|treated|harvested|provided|supplied|acquired|used|received|authenticated|gift from)\b|培养|使用|购自|接种|取自"
VAR = re.compile(r"\b(?:(?:sg(?:RNA)?|sh)(?-i:[A-Z0-9_-])\w*|control|vehicle|untreated|untreated control|treated|normoxia|hypoxia|knockout|wild[- ]type|WT|KO|PBS|DMEM|ECM|IFN[- ]?[γg]|lactate|glucose)\b|对照组|处理组|未刺激|低氧|常氧",re.I)
MOD = r"\b(?:engineered|transduced|transfected|expressing|knock[- ]?out|knock[- ]?in|knock[- ]?down|overexpressing|CRISPR|luciferase|GFP|OVA|sgRNA)\b|转染|敲除|过表达"
CAT = r"(?:cat(?:alogue|alog)?\.?\s*(?:no\.?|number|#|:)?\s*|货号\s*(?:[:：]|为|是)?\s*)([A-Za-z]*[-_‐‑]?\d[A-Za-z0-9_.‐‑-]*)"
SOURCE = r"(?:(?:purchased|obtained|received|acquired|sourced|procured|gift|provided|supplied|kindly donated)\s+(?:from|by)|购自|来自|来源于|由)\s*((?:Dr\.?\s+(?:[A-Z]\.\s+){0,4})?[\w&'’ -]{2,100})"
VENDOR = r"\b(?:ATCC|Kerafast|DSMZ|ECACC|American Type Culture Collection|Millipore|JCRB|RIKEN|Procell)\b"
REAGENT = r"\b(?:[A-Z]*DMEM|IMDM|RPMI|DMEM/F12|FBS|medium|antibod(?:y|ies)|reagent|trypsin|serum|plasmid|kit)\b|培养基|抗体|质粒"
DATA = r"deposit|available|accession|archive|GEO database|data availability|publicly accessible|数据(?:库|可用)|编号"
NO_VENDOR = r"\b(?:not|never)\s+(?:been\s+)?(?:obtained|purchased|acquired|received|provided|supplied|from)|未(?:从|向|购自)|并非来自"
BREAK = (r"(?:\b(?:but|while|whereas|however|instead|rather than)\b|[;；](?!\s*(?:RRID|CVCL|Cat\.?|货号))"
         r"|(?:但|而|然而)|[,，]\s*(?=(?:我们|本文|本研究|本实验|本次|文献|既往|此前|该研究|实际|仅|没有使用|并未|未使|使用|不使用|用的)"
         r"|(?:we\s+(?:used|tested|cultured|obtained|purchased|did not)|not|no|prior|previous)\b)"
         r"|\band\s+(?=(?:not|did not|we\s+(?:used|tested|cultured|obtained|purchased|did not))\b))")
STORAGE = r"\b(?:deposit\w*|available|archived|publicly accessible)\b|数据(?:已)?(?:存入|上传|可用|提交|公开)"
NO_STORAGE = (r"\b(?:unavailable|(?:not|never)\s+(?:been\s+)?(?:publicly\s+)?"
              r"(?:available|accessible|deposit\w*|archived))\b|数据(?:尚未|未|不)(?:存入|上传|可用|提交|公开)")
EXPLICIT_USE = r"\b(?:we\s+(?:also\s+)?(?:used|cultured|tested)|(?:was|were)\s+used)\b|使用|采用|接种|培养了"

def _mention_scope(quote, match):
    left = re.split(BREAK,quote[:match.start()],flags=re.I)[-1]
    right = re.split(BREAK,quote[match.end():],maxsplit=1,flags=re.I)[0]
    return left + quote[match.start():match.end()] + right

def _mention_role(section, local, clause):
    """Bind use/negation to a clause before propagating shared verbs in a list."""
    if len(list(NAMES.finditer(clause.translate(DASH))))==1:
        return _role(section,clause)
    role=_role(section,local)
    if role!="unknown":
        return role
    # Coordination without a change of predicate. Never copy supplier or RRID
    # attributes just because the verb applies to both cell lines.
    if re.search(r"\b(?:and|or|as well as)\b|和|与|及|、|，|,",clause,re.I):
        inferred=_role(section,clause)
        if inferred in {"use","citation","negated","background"}:
            return inferred
    return role

def _shared_source(quote):
    """Only a bare coordinated list followed by a single explicit vendor."""
    lead, *tail = re.split(r"\s+(?:cells?|cell lines?)\s+(?:were|are)\s+(?:obtained|purchased|acquired) from\s+",quote,maxsplit=1,flags=re.I)
    if len(tail)!=1 or len(lead)>200 or not re.fullmatch(VENDOR+r"\.?\s*",tail[0],re.I):
        return ""
    parts = re.split(r"\s*,\s*(?:and\s+)?|\s+and\s+",lead.strip(),flags=re.I)
    if len(parts)>1 and all(re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9/_.-]*",x) for x in parts):
        return tail[0].strip().rstrip(".")
    return ""

def _source(raw, local, quote, candidates, i):
    """Restrict vendor scope and resolve only well-formed two-way parallel lists."""
    # "RNA obtained from treated X cells" describes the RNA, not X's vendor.
    part = re.split(REAGENT,local[local.find(raw):],maxsplit=1,flags=re.I)[0]
    if re.search(NO_VENDOR,part,re.I):
        return "", ""
    catalog = _find(CAT,part,1) or _find(r"\b(?:CL|CCL|CRL)[‐‑-][0-9]+\b",part)
    respect = re.search(r"\brespectively\b|分别",quote,re.I)
    if respect and len(candidates)>1:
        if len(candidates)==2 and respect.start()>candidates[1].end():
            intro = quote[candidates[0].end():candidates[1].start()]
            clause = quote[candidates[1].end():respect.start()]
            if re.fullmatch(r"\s*(?:and|&|,)\s*",intro,re.I):
                supplied = re.split(r"\b(?:obtained from|provided by|purchased from|supplied by)\b",clause,maxsplit=1,flags=re.I)
                if len(supplied)==2 and not re.search(REAGENT,clause,re.I):
                    pair = re.split(r"\s+(?:and|&)\s+",supplied[1].strip(),flags=re.I)
                    if len(pair)==2:
                        return pair[i].split(",")[0].strip(), ""
        return "", ""
    if len(candidates)>1:
        shared = _shared_source(quote)
        if shared:
            return shared, ""
    source = _find(SOURCE,part,1)
    if source:
        # A conjunction can be part of the official name of an institution.
        source = re.split(r"\s+(?:and(?!\s+(?-i:[A-Z])[\w'’-]+(?:\s+(?-i:[A-Z])[\w'’-]+)*\s+(?:Repository|Institute|Center|Centre|Laboratory)\b)|or|were|was|with|in|for|using|then|at)\b|提供",source,maxsplit=1,flags=re.I)[0].strip()
        source = re.sub(r"^the\s+","",source,flags=re.I)
        if re.match(r"(?:control|untreated|treated|lysates?|tumou?rs?|cells?|samples?)\b",source,re.I):
            source = ""
    # A vendor alone is a candidate only when adjacent to a cell name.
    if not source and raw in part:
        right = part.split(raw,1)[1]
        if re.match(r"^\s*(?:cells?|cell lines?)?\s*(?:\(|,|from\b)",right,re.I):
            source = _find(VENDOR,right[:120])
    return source, catalog

def _find(pattern, text, group=0):
    m = re.search(pattern, text, re.I)
    return m[group].strip().rstrip(".") if m else ""

def _blocks(text, kind):
    if kind == "xml":
        if re.search(r"<!ENTITY\b",text,re.I):
            raise ValueError("请移除 XML 自定义实体后重试")
        try:
            root = ET.fromstring(text)
        except ET.ParseError as err:
            raise ValueError(f"无法读取 XML: {err}") from err
        n = 0
        def walk(node, section, depth):
            nonlocal n
            if depth > 120:
                raise ValueError("XML 嵌套超过上限")
            tag = node.tag.rsplit("}",1)[-1]
            if tag == "sec":
                title = next(("".join(ch.itertext()) for ch in node if ch.tag.rsplit("}",1)[-1] == "title"),"")
                section = " / ".join(filter(None,(section, node.get("sec-type",""), title.strip())))
            elif tag in ("ref-list","ref"):
                section = "References"
            elif tag in ("abstract","Abstract"):
                section = "Abstract"
            if tag in ("p","AbstractText","article-title","mixed-citation","element-citation","tr"):
                n += 1
                raw = " ".join("".join(c.itertext()) for c in node) if tag=="tr" else "".join(node.itertext())
                yield raw, section, f"XML {tag} · block {n}" + (" #"+node.get("id") if node.get("id") else "")
            else:
                for child in node:
                    yield from walk(child, section, depth+1)
        yield from walk(root,"",0)
    elif kind == "text":
        section = ""
        for i, line in enumerate(text.splitlines(),1):
            if HEAD.fullmatch(line.strip()):
                section = line.strip()
            yield line, section, f"line {i}"
    else:
        raise ValueError("kind must be text or xml")

def _role(section, local):
    if re.search("reference|bibliography|参考文献",section,re.I):
        return "citation"
    if re.search(r"\b(?:(?:not|never) (?:use[ds]?|include[ds]?|tested|cultured?|study)|exclud(?:ed|ing))\b"
                 r"|(?:未(?:曾)?|没有|并非|不)(?:使用|采用|用|培养|接种|纳入)|未被使用|排除在外",local,re.I):
        return "negated"
    if re.match(r"^\s*no\s+",local,re.I) and re.search(r"\b(?:used|included|cultured)\b",local,re.I):
        return "negated"
    if re.search(r"previous(?:ly| studies| reports| work)|reported by|et al\.|in the literature|prior studies|既往|文献(?:中|报道|报告|提及|使用|显示)|(?:此前|先前|他人|前人|以往|已有)研究|引用(?:了|的)",local,re.I):
        return "citation"
    if re.search(r"introduction|background|引言|背景",section,re.I):
        return "background"
    if re.search(r"\b(?:as|served as|used for|was) (?:an? |the )?(?:negative |positive )?controls?\b|control (?:line|cells?)|作为对照",local,re.I):
        return "control"
    if re.search(r"\b(?:is|are) (?:an? )?(?:often|commonly|widely|frequently)|typically|in general|通常",local,re.I):
        return "background"
    if re.search(USE,local,re.I) or re.search(METHODS,section,re.I) or re.search(r"\b(?:compared|compared with)\b|比较|采用|选用",local,re.I):
        return "use"
    return "unknown"

def _species(prefix, suffix, name):
    before = _find(r"(?:\b(?:human|mouse|murine|Mus musculus|Homo sapiens|rat|Rattus norvegicus)\b|小鼠|人源|大鼠)(?=(?: *(?:colon(?:ic)?|colorectal|cervical|cancer|tumou?r|melanoma|cell|line|(?:adeno)?carcinoma|结肠癌|结直肠癌|细胞系)){0,6} *$)",prefix[-65:])
    after = _find(r"^\s*[\[(,:-]?\s*(?:cells? (?:are|is) )?(?:(?:an?|the) )?(mouse|murine|human|Mus musculus|Homo sapiens|rat|Rattus norvegicus)\b(?=\s*(?:[),\]]|cell|colon|colorectal|cancer|tumou?r|$))",suffix,1)
    raw = before or after or _find(r"Mouse|Murine",name)
    if not raw:
        return "",""
    return (MOUSE if re.match("mouse|murine|mus musculus|小鼠",raw,re.I)
            else HUMAN if re.match("human|homo sapiens|人源",raw,re.I)
            else "Rattus norvegicus"),raw

def accessions(text):
    items = []
    for m in ACCESSION.finditer(text):
        token = m[0].rstrip(".;")
        if token.startswith("10."):
            if token.count(")")>token.count("("):
                token = token[:-1]
        else:
            token = re.sub(r"[:\s]","",token).upper()
        if token not in items:
            items.append(token)
    return items

def _sentences(block):
    spans = list(re.finditer(r".+?(?:[。！？]|(?<!\bDr)(?<!Cat)(?<!\bNo)(?<!\bvs)(?<!\bal)(?<!\b[A-Z])\.(?=\s+[A-Z])|\Z)", block, re.S))
    for i,sent in enumerate(spans):
        end = sent.end()
        # Only follow an adjacent authentication sentence with no new named
        # line and one antecedent. Mark this linkage as tentative.
        if i+1 < len(spans) and len(list(NAMES.finditer(sent[0].translate(DASH))))==1:
            extra=spans[i+1][0]
            if (not NAMES.search(extra.translate(DASH)) and re.search(AUTH,extra,re.I)
                and re.match(r"\s*(?:(?:these |the |this )?(?:cells?|cell line|cell identity)|short tandem repeat|\bSTR\b|no STR|该细胞|未进行)",extra,re.I)):
                end=spans[i+1].end()
        yield sent, end

def extract(text: str, doc_id: str="local", kind: str="text") -> list[dict]:
    out = []
    if len(text)>6_000_000:
        raise ValueError("请输入 600 万字符以内的文本")
    retained = 0
    for block, section, location in _blocks(text,kind):
        for sent,stop in _sentences(block):
            quote = block[sent.start():stop]
            candidates = list(NAMES.finditer(quote.translate(DASH)))
            ids = accessions(quote)
            is_data = bool(ids and re.search(DATA,quote,re.I) and not re.search(NO_STORAGE,quote,re.I)
                           and _role(section,quote) not in {"citation","background","negated"})
            retained += len(quote) * max(len(candidates),int(is_data))
            if retained > 4_000_000 or len(out) + len(candidates)>10_000:
                raise ValueError("文本候选过多，请分章节输入")
            if not candidates and is_data:
                out.append(dict(doc_id=doc_id,cell_raw="",cell_norm="",rrid="",species="",source="",experiment=section,
                                quote=quote,location=f"{location} · chars {sent.start()}:{sent.end()}",method=VERSION,
                                role="data_availability",section=section,accessions=ids,tissue="",catalog="",derivative="",
                                authentication="",auth_result="",variables=[],comparison="",field_status={"cell_raw":"NA","accessions":"REPORTED"}))
            for i,m in enumerate(candidates):
                raw = quote[m.start():m.end()]
                ambiguous = raw.upper()=="C38" and not re.search(r"cells?|tumou?r|colon|细胞|CVCL_B288",quote,re.I)
                if ambiguous and not re.search(r"\b(?:specimen|sample|biopsy|culture|clone|tissue)\b|标本|样本",quote,re.I):
                    continue
                base = canonical(m["base"])
                prev = candidates[i-1].end() if i else 0
                end = candidates[i+1].start() if i+1<len(candidates) else len(quote)
                prefix = re.split(r"[;；]",quote[prev:m.start()])[-1]
                suffix = re.split(r"[;；](?!\s*(?:RRID|CVCL|Cat))",quote[m.end():end],maxsplit=1,flags=re.I)[0]
                # A semicolon inside the preceding parenthesis may introduce
                # that line's RRID. Never attach it to the next entity.
                safe_prefix = not i or (re.search("[;；]",quote[prev:m.start()]) and
                              not re.search(r"\)|\]|CVCL|RRID|"+VENDOR,prefix,re.I))
                local = (prefix if safe_prefix else "") + raw + suffix
                rid = RRID.search(local)
                rrid = "RRID:CVCL_"+rid[1].upper() if rid else ""
                species, species_raw = _species(prefix,suffix,raw)
                source,catalog = _source(raw,local,quote,candidates,i)
                auth = _find(AUTH,local)
                auth_no = bool(_find(NEG_AUTH,local))
                variables = list(dict.fromkeys(VAR.findall(quote)))
                comp = _find(r"\b(?:versus|vs|comparing|compared (?:to|with)|between|relative to)\b|比较|相比",quote)
                clause = _mention_scope(quote,m)
                role = _mention_role(section,local,clause)
                mention_ids = accessions(clause) if ids else []
                # Ellipsis in "we used X, not Y" concerns use. In contrast,
                # "recognized X but not Y" describes an assay result.
                if (i and re.search(EXPLICIT_USE,quote[:m.start()],re.I)
                    and re.search(r"(?:\bnot|\brather than|而非)\s*$",quote[:m.start()],re.I)
                    and role not in ("citation","background")):
                    role="negated"
                if source and role=="unknown" and re.search(USE,clause,re.I):
                    role="use"
                # Bare "accession" / 编号 near a cell is an identifier, not
                # proof of a data availability statement or permission to link it.
                if (mention_ids and role not in ("citation","background","negated","control")
                    and re.search(STORAGE,clause,re.I) and not re.search(NO_STORAGE,clause,re.I)
                    and not re.search(EXPLICIT_USE,clause,re.I)):
                    role="data_availability"
                claim = dict(doc_id=doc_id, cell_raw=raw,cell_norm=base+m["tail"],
                             parent=DICTIONARY[base][2],rrid=rrid,rrid_raw=rid[0] if rid else "",
                             species=species,species_raw=species_raw,source=source,
                             tissue=_find(TISSUE,local),catalog=catalog,
                             derivative=m["tail"] or _find(MOD,local),authentication=auth,
                             auth_result="" if auth_no or not auth else _find(AUTH_RESULT,local),
                             variables=variables, comparison=quote if comp else "",
                             experiment=section or (", ".join(variables) if variables else ""),
                             role=role,accessions=mention_ids,section=section,
                             quote=quote,location=f"{location} · chars {sent.start()}:{stop}",
                             span=[sent.start()+m.start(),sent.start()+m.end()],method=VERSION)
                keys = ("species","tissue","source","catalog","rrid","derivative","authentication","auth_result","variables","comparison","experiment","accessions")
                claim["field_status"] = {k: "REPORTED" if claim[k] else "NOT_REPORTED" for k in keys}
                if auth_no:
                    claim["field_status"].update(authentication="NEGATED",auth_result="NA")
                if not source and re.search(NO_VENDOR,local,re.I):
                    claim["field_status"]["source"]="NEGATED"
                if len(candidates)>1:
                    claim["scope_note"]="同句多细胞，属性和数据编号归属需核实"
                elif stop!=sent.end():
                    claim["scope_note"]="邻句鉴定陈述，回指对象待核实"
                if ambiguous:
                    claim.update(role="unknown",cell_norm="",parent="",scope_note="短标签可能是标本编号，未归一为细胞系")
                    claim["field_status"]["cell_norm"]="UNKNOWN"
                out.append(claim)
    return out
