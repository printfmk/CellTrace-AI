"""CellTrace offline evidence triage. See Conflict_Rules.md for estimands."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import re
import sys

EXTRACTION = str(Path(__file__).resolve().parents[1] / "04_AI_Extraction")
if EXTRACTION not in sys.path:
    sys.path.insert(0, EXTRACTION)
from ct_vocab import DICTIONARY, RRIDS, family

NULLS = {"", "-", "UNKNOWN", "UNAVAILABLE", "NOT_REPORTED", "NA", "N/A", "NEGATED", "NONE", "NULL", "NAN", "未确认", "未知"}
LIMIT = "外部分型是待核证据，无法据此定位差异环节、确定原始种株或认定论文结论失效。"
DESIGN_LIMIT = "单位为去重的样本记录，独立培养数未知。仅评估外部身份与这一项对比的加性可辨识性，不涉及效应大小、其他混杂或因果判断。"
ACTION = "回查原始样本清单、分型行和培养批次，必要时请资料持有人复核。"

def value(r, key):
    v = str(r.get(key) or "").strip()
    return "" if v.upper() in NULLS else v

def usable(r):
    """Only explicit, comparable per-run identity supplied by the mapper."""
    ident = value(r, "identity")
    if (value(r, "level").upper() != "SRR" or not ident
        or not re.fullmatch(r"[SED]RR[0-9]+(?:;[SED]RR[0-9]+)*",value(r,"srr"))):
        return ""
    if re.search(r"unconfirm|unknown|unassign|uncertain|indetermin|inconclusive|ambig|mixed|conflict|[;|,/?]|待核", ident, re.I):
        return ""
    return ident

def result(rule, status, severity, evidence, explanation, *, sample_id="", scope="", limit=LIMIT, action=ACTION, **extra):
    return dict(dict(rule_id=rule, sample_id=sample_id, status=status, severity=severity,
                     factor="", left="", right="", fixed="", coverage=None, evidence=evidence,
                     explanation=explanation, scope=scope, limit=limit, action=action),**extra)

def _claim_checks(c, rows):
    if c.get("role") in {"citation","background","negated","data_availability"}:
        return
    if c.get("field_status",{}).get("cell_norm")=="UNKNOWN":
        yield result("T-AMBIGUOUS","无法判断","info",c.get("cell_raw",""),"短标签存在歧义，未归一为细胞系。",
                     scope=c.get("location",""),action="核对标本号与细胞系表。")
        return
    base = family(c.get("cell_norm")) or family(c.get("cell_raw"))
    scope = " · ".join(filter(None,[c.get("doc_id"),c.get("location"),c.get("cell_raw")]))
    rid = value(c,"rrid").replace(" ","").upper()
    if rid.startswith("CVCL_"):
        rid = "RRID:"+rid
    sp = value(c,"species")
    ref = DICTIONARY.get(base)
    if rid:
        target = RRIDS.get(rid)
        if not target or not ref:
            yield result("T-RRID-UNKNOWN","待核查","medium",rid,
                         "编号格式异常或超出本地词典，未确认该编号与名称是否匹配。",scope=scope,
                         action="对照 Cellosaurus 记录及子系层级。")
        elif DICTIONARY[target][2] != base:
            yield result("T-RRID","直接冲突","high",f"{base} ↔ {rid} ({target})",
                         "声明的名称与 RRID 指向不同细胞系。",scope=scope,
                         limit="仅说明所引文字或字段不符。需排除排版、多细胞误关联及亚系注释问题。",action="查原句与登记条目。")
        else:
            yield result("T-RRID","一致","info",f"{base} ↔ {rid} ({target})",
                         "名称与 RRID 在本地词典中属于同一亲本家族。",scope=scope,
                         limit="仅核对登记信息，无法验证实际用株或衍生株的身份。",action="另核对亚系和实物批次。")
    if sp and ref and sp in {"Mus musculus","Homo sapiens","Rattus norvegicus"} and sp != ref[1]:
        yield result("T-SPECIES","直接冲突","high",f"{base} · {sp} ↔ {ref[1]}",
                     "文字所指物种与登记物种不符。",scope=scope,action="核对物种修饰的主体，排除宿主或共培养细胞。")
    if c.get("field_status",{}).get("authentication") == "NEGATED" or re.search("mismatch|discordant|failed|不匹配|失败",value(c,"auth_result"),re.I):
        yield result("T-AUTH","待核查","medium",c.get("authentication","")+" "+c.get("auth_result",""),
                     "有未鉴定或鉴定未通过的文字线索。",scope=scope,action="核实否定范围、检测对象和鉴定报告。")
    if c.get("role") in {"use","control","unknown"}:
        missing = [zh for k,zh in (("rrid","RRID"),("source","来源"),("authentication","鉴定声明")) if not value(c,k) and c.get("field_status",{}).get(k)!="NEGATED"]
        if missing:
            yield result("T-MISSING","信息缺失","info","、".join(missing),"在本条声明中未能提取所列字段。",scope=scope,
                         limit="不代表全文没有报告或实验中未鉴定。",action="查方法、资源表及补充材料。")
    # Cross-link only a single explicit GSM or run in an unambiguous use statement.
    ids = {x for x in c.get("accessions",[]) if re.fullmatch(r"(?:GSM|[SED]RR)\d+",x)}
    if not base or len(ids)!=1 or c.get("role") not in {"use","control"} or c.get("scope_note"):
        return
    key = ids.pop()
    matched = [r for r in rows if key == value(r,"gsm") or key in value(r,"srr").split(";")]
    if len(matched)!=1:
        return
    r = matched[0]
    label = family(r.get("cell_raw"))
    if label and label != base:
        yield result("T-RECORD","待核查","high",f"{key} · {base} ↔ {label}",
                     "同一编号附近的细胞名称与公开样本标签不同。",scope=scope,
                     sample_id=r.get("sample_id",""),action="核实编号是否直接修饰该用株。")
    src, other = value(c,"source"),value(r,"source")
    if src and other and r.get("source_type")=="supplier" and src.casefold()!=other.casefold():
        yield result("T-SOURCE","待核查","medium",f"{key} · {src} ↔ {other}",
                     "同一记录的两处供方字符串不同。",scope=scope,sample_id=r.get("sample_id",""),
                     limit="供方、转赠实验室及采集中心可能不同。名称本身无法确定身份。",action="核对交接与传代记录。")

def _sample_check(r):
    ident = usable(r)
    label = family(r.get("cell_raw") or r.get("cell_norm"))
    called = family(ident)
    evidence = " · ".join(filter(None,(value(r,"cell_raw"),value(r,"srr"),ident or value(r,"raw_call") or value(r,"level"))))
    kw = dict(sample_id=value(r,"sample_id"),scope=value(r,"dataset"),coverage=float(bool(ident)),
              url=value(r,"evidence_url") or value(r,"url"))
    if not ident:
        if value(r,"level")=="SRR" and not re.fullmatch(r"[SED]RR[0-9]+(?:;[SED]RR[0-9]+)*",value(r,"srr")):
            return result("S-UNKNOWN","无法判断","medium",evidence,"缺少有效的 run 编号，无法确认直接分型。",**kw)
        if value(r,"raw_call") and value(r,"level")=="SRR":
            return result("S-UNRESOLVED","待核查","medium",evidence,"存在直接记录，但没有可比较的确定分型。",**kw)
        return result("S-UNKNOWN","无法判断","info",evidence,"未取得可用于本记录的直接分型。",**kw)
    if not label or not called:
        return result("S-AMBIGUOUS","无法判断","info",evidence,"声明或分型未唯一映射到词典中的亲本家族。",**kw)
    if label!=called:
        return result("S-DISCORDANT","直接冲突","high",evidence,
                      "公开样本标签与同一测序记录的外部分类指向不同家族。",**kw)
    return result("S-COMPATIBLE","一致","info",evidence,
                  "未发现名称家族层面的直接矛盾。家族内仍可有不同遗传分群。",**kw)

def _units(rows):
    """Collapse connected repeated accessions. Do not transfer calls to uncovered rows."""
    roots = list(range(len(rows)))
    def root(i):
        while roots[i]!=i:
            roots[i] = roots[roots[i]]
            i = roots[i]
        return i
    linked = {}
    for i,r in enumerate(rows):
        for field in ("sample_id","gsm","biosample","srr","srx","culture_id","technical_replicate_of"):
            for token in value(r,field).split(";"):
                if not token or token.upper() in NULLS:
                    continue
                key = ("sample_id" if field=="technical_replicate_of" else field,token.strip())
                roots[root(i)] = root(linked.setdefault(key,i))
    components = defaultdict(list)
    for i,r in enumerate(rows):
        components[root(i)].append(r)
    units, issues = [], []
    for cluster in components.values():
        ids = sorted({value(r,"sample_id") for r in cluster})
        cells = {(value(r,"group"),value(r,"condition")) for r in cluster}
        calls = {usable(r) for r in cluster}
        if len(cluster)>1:
            conflict = len(cells)>1 or len(calls)>1
            issues.append(result("D-REPEAT","待核查" if conflict else "一致","medium" if conflict else "info",
                                 " / ".join(ids),"重复编号跨组，排除该连通分量。" if len(cells)>1 else
                                 "同一记录有不同或缺失的分型，合并后弃判。" if conflict else "重复记录折叠为一个计数单位。",
                                 scope=cluster[0].get("dataset",""),limit=DESIGN_LIMIT))
        if len(cells)==1:
            group, condition = next(iter(cells))
            units.append(dict(group=group,condition=condition,identity=calls.pop() if len(calls)==1 else "",sample_id=";".join(ids)))
    return units, issues

OBS = {
    "complete":"两侧身份支持集不重叠。身份与比较项完全混杂，不能分开估计。",
    "partial":"两侧有共同身份，构成比例不等，存在部分混杂风险。加性模型中两项可分，留意重叠范围。",
    "mixed":"两侧有多类身份且比例相等。组内有混合，未见构成失衡。",
    "clear":"仅见同一身份。该比较不受观察到的身份差异混杂。",
    "insufficient":"至少一侧无可用分型，无法判断身份与比较项是否重合。",
}

def _contrast(scope, factor, fixed, key, a, b, buckets, incomplete):
    selected = {a:buckets[a],b:buckets[b]}
    counts = {arm:Counter(x["identity"] for x in samples if x["identity"]) for arm,samples in selected.items()}
    n1,n2 = counts[a].total(),counts[b].total()
    n_total = sum(map(len,selected.values()))
    covered = n1+n2
    labels = set(counts[a]) | set(counts[b])
    shared = set(counts[a]) & set(counts[b])
    # k distinct one-hot identity columns span the intercept. The binary treatment
    # column increases rank exactly when it varies within at least one identity.
    columns = len(labels)+1 if labels else None
    rank = len(labels)+int(bool(shared)) if labels else None
    if not n1 or not n2:
        obs = "insufficient"
    elif rank < columns:
        obs = "complete"
    elif len(labels)==1:
        obs = "clear"
    elif any(counts[a][l]*n2 != counts[b][l]*n1 for l in labels):
        obs = "partial"
    else:
        obs = "mixed"
    final = obs if covered==n_total and not incomplete else "insufficient"
    status,severity = {"complete":("待核查","high"),"partial":("待核查","medium"),"mixed":("待核查","medium"),
                       "clear":("一致","info"),"insufficient":("无法判断","info")}[final]
    prefix = "已覆盖且可分组部分：" if final=="insufficient" else ""
    postfix = " 全组结论保留。" if prefix else ""
    if final=="insufficient" and obs in ("complete","partial","mixed"):
        severity = "medium"
    table = {arm:dict(sorted(counts[arm].items())) for arm in (a,b)}
    evidence = " | ".join(f"{arm} "+", ".join(f"{k}×{v}" for k,v in table[arm].items())+
                          f" ({counts[arm].total()}/{len(selected[arm])})" for arm in (a,b))
    return result("D-CONTRAST",status,severity,evidence,prefix+OBS[obs]+postfix,
                  scope=scope,factor=factor,left=a,right=b,fixed=f"{fixed}={key}",coverage=covered/n_total,
                  sample_id=";".join(sorted(x["sample_id"] for samples in selected.values() for x in samples)),
                  design=final,observed_design=obs,counts=table,rank=rank,columns=columns,n_total=n_total,n_covered=covered,
                  shared=sorted(shared),limit=DESIGN_LIMIT,
                  action="核对身份与条件的交叉样本、独立培养和批次。分层报告，缺失部分不外推。")

def _design(scope, rows):
    units, issues = _units(rows)
    yield from issues
    missing = [x["sample_id"] for x in units if not x["group"] or not x["condition"]]
    valid = [x for x in units if x["group"] and x["condition"]]
    incomplete = bool(missing or any(i["status"]=="待核查" for i in issues))
    if missing:
        yield result("D-NOGROUP","信息缺失","info",";".join(sorted(missing)),
                     "缺分组或固定条件，未将所列记录纳入比较。",scope=scope,limit=DESIGN_LIMIT)
    strata = defaultdict(list)
    for x in valid:
        strata[x["group"],x["condition"]].append(x)
    for (g,c),members in sorted(strata.items()):
        calls = Counter(x["identity"] for x in members if x["identity"])
        if len(calls)>1:
            yield result("D-WITHIN","待核查","medium",", ".join(f"{k}×{v}" for k,v in sorted(calls.items())),
                         "同组同条件的已覆盖样本含多种身份。",scope=scope, fixed=f"group={g}, condition={c}",
                         coverage=calls.total()/len(members),sample_id=";".join(sorted(x["sample_id"] for x in members)),
                         limit=DESIGN_LIMIT)
    any_pair = False
    for factor,fixed in (("group","condition"),("condition","group")):
        by_fixed = defaultdict(lambda:defaultdict(list))
        for x in valid:
            by_fixed[x[fixed]][x[factor]].append(x)
        for key,buckets in sorted(by_fixed.items()):
            for a,b in combinations(sorted(buckets),2):
                any_pair = True
                yield _contrast(scope,factor,fixed,key,a,b,buckets,incomplete)
    if not any_pair:
        yield result("D-NOPAIR","无法判断","info",f"{len(valid)} 条可分组记录",
                     "缺少固定另一条件时可比的两组。",scope=scope,limit=DESIGN_LIMIT)

def audit(rows: list[dict], claims: list[dict] | None=None) -> list[dict]:
    """Pure deterministic audit. Input order is immaterial for sample-level evidence."""
    out = []
    for c in claims or []:
        out.extend(_claim_checks(c,rows))
    batches = defaultdict(list)
    for r in sorted(rows,key=lambda x:(value(x,"dataset"),value(x,"sample_id"),value(x,"srr"))):
        out.append(_sample_check(r))
        key = tuple(value(r,k) for k in ("dataset","bioproject","experiment_id"))
        batches[key].append(r)
    for key,batch in sorted(batches.items()):
        out.extend(_design(" · ".join(dict.fromkeys(filter(None,key))), batch))
    if not out:
        out.append(result("T-NONE","无法判断","info","","未找到可审查的实际用株声明或样本记录。",limit="词典与语境识别有限。",action="补充方法段与样本编号。"))
    return out
