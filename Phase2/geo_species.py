"""Separate human and mouse count tables using GEO registration and gene identifiers."""
from __future__ import annotations

import csv
import gzip
import hashlib
import os
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

if __package__:
    from . import ingest
else:
    import ingest


_SPECIES = {"mouse": ("10090", "Mus musculus", "ENSMUSG", "小鼠"),
            "human": ("9606", "Homo sapiens", "ENSG", "人")}
_NAMES = {name.casefold(): tax for tax, name, _, _ in _SPECIES.values()}
_TAX_FIELD = re.compile(r"^!(?:Series_(?:platform_|sample_)?|Platform_|Sample_)(?:organism|taxid)(?:_ch\d+)?[\t =]")
_RAW = re.compile(r"\braw (?:gene |read )?counts?\b", re.I)
_SCALE = re.compile(r"\b(?:[fr]pkm|[tcr]pm|normalized|log(?:2|10)?)\b", re.I)
_TECH = re.compile(r"\btechnical[\s_-]+rep(?:licate)?s?\b", re.I)
_REP = re.compile(r"[\s_.-]rep(?:licate)?[\s_.#-]*\d+$", re.I)
_COUNT = re.compile(r"[0-9]{1,15}")
_FIELDS = {"title", "geo_accession", "organism_ch1", "taxid_ch1", "platform_id",
           "channel_count", "data_processing", "characteristics_ch1"}


def is_mixed(metadata):
    """Check GEO taxon fields only. Local sample sheets and prose are not taxon declarations."""
    if metadata is None:
        return False
    seen, samples, platforms = set(), set(), set()
    with ingest._open(metadata) as (first, lines):
        if not first.startswith(("^", "!Series_", "!Sample_")):
            return False
        for line in lines:
            if line.startswith("!Sample_platform_id"):
                platforms.update(re.findall(r"\bGPL\d+\b",line))
            if _TAX_FIELD.match(line):
                taxa=set(re.findall(r"\b(?:9606|10090)\b", line))
                taxa.update(v for k, v in _NAMES.items() if k in line.casefold())
                seen.update(taxa)
                if line.startswith("!Sample_"):
                    samples.update(taxa)
    # A local single-platform matrix can still list both taxa in the parent series.
    return len(seen)==2 and not (len(samples)==1 and len(platforms)==1)


def _taxa(row, ident):
    values = {v.strip().casefold() for text in row["organism_ch1"]
              for v in re.split("[,;|]", text) if v.strip()}
    names = {_NAMES.get(v) for v in values}
    codes = {v.strip() for text in row["taxid_ch1"] for v in re.split("[,;|]", text) if v.strip()}
    if (None in names or codes - set(_NAMES.values()) or (codes and names and names != codes)):
        raise ValueError(f"{ident} 的物种学名或 taxid 不支持或相互冲突。")
    return codes or names


def _add(row, key, value):
    value = value.strip()
    if key == "data_processing":
        if re.match(r"(?i)^supplementary[ _]files?[ _]format[ _]and[ _]content\s*:", value):
            row["scale"].add("counts" if _RAW.search(value) and not _SCALE.search(value) else "unknown")
    elif key == "characteristics_ch1":
        if _TECH.match(value):
            row["technical"].add(True)
    elif value:
        row[key].add(value)


def _registration(path):
    """Parse the bounded SOFT/series-matrix fields that affect species or independence."""
    rows, platforms, design = [], {}, set()
    current = platform = None
    with ingest._open(path) as (first, lines):
        soft = first.startswith("^")
        for line in lines:
            if line.startswith("!Series_overall_design"):
                design.add(line)
            elif soft and line.startswith("^"):
                current = platform = None
                ident = line.partition("=")[2].strip()
                if line.startswith("^SAMPLE = "):
                    if len(rows) >= 50_000:
                        raise ValueError("GEO 样本登记超过上限。")
                    current = defaultdict(set)
                    current["geo_accession"].add(ident)
                    rows.append(current)
                elif line.startswith("^PLATFORM = "):
                    platform = platforms.setdefault(ident, defaultdict(set))
            elif platform is not None and line.startswith(("!Platform_organism ", "!Platform_taxid ")):
                k, _, v = line[10:].partition("=")
                _add(platform, k.strip()+"_ch1", v)
            elif line.startswith("!Sample_"):
                key, _, v = line[8:].partition("=" if soft else "\t")
                key = key.strip()
                if key not in _FIELDS:
                    continue
                if soft:
                    if current is not None:
                        _add(current, key, v)
                else:
                    values = next(csv.reader([line], delimiter="\t", strict=True))[1:]
                    if not rows:
                        if not 1 <= len(values) <= 50_000:
                            raise ValueError("GEO 样本登记数量无效。")
                        rows = [defaultdict(set) for _ in values]
                    if len(values) != len(rows):
                        raise ValueError("GEO 样本登记字段的列数不一致。")
                    for row, value in zip(rows, values):
                        _add(row, key, value)
    plat_tax = {key: _taxa(p, key) for key, p in platforms.items()}
    records = {}
    technical = any(_TECH.search(s) for s in design)
    bio = {int(x) for s in design for x in re.findall(r"\b([0-9]{1,6}) biological samples?\b", s, re.I)}
    for row in rows:
        if any(len(row[k]) > 1 for k in ("geo_accession", "title", "platform_id")):
            raise ValueError("GEO 登记内有冲突的 GSM、标题或平台。")
        sid = next(iter(row["geo_accession"]), "")
        if not re.fullmatch(r"GSM[1-9][0-9]*", sid) or sid in records:
            raise ValueError("GEO 样本编号无效或重复。")
        tax = _taxa(row, sid)
        pid = next(iter(row["platform_id"]), "")
        if plat_tax and (pid not in plat_tax or plat_tax[pid] and not tax <= plat_tax[pid]):
            raise ValueError(f"{sid} 的平台登记与样本物种不符。")
        if row["channel_count"] - {"1"}:
            raise ValueError(f"{sid} 为多通道样本，不能只用第一通道判断物种。")
        technical |= bool(row["technical"])
        records[sid] = dict(title=next(iter(row["title"]), ""), platform=pid,
                            taxids=sorted(tax), raw_counts=row["scale"] == {"counts"})
    if not records:
        raise ValueError("物种筛选需要原始 GEO 样本登记。")
    return records, technical, next(iter(bio)) if len(bio) == 1 else None


def _columns(header, records, taxid):
    """Match first across *all* registrations, then test eligibility. Never break ties by order."""
    aliases = defaultdict(set)
    for sid, row in records.items():
        aliases[sid].add(sid)
        if row["title"]:
            aliases[row["title"]].add(sid)
    used = Counter(s for label in header for s in aliases[label])
    selected, excluded, matched = [], [], set()
    for j, label in enumerate(header, 2):
        hits = aliases[label]
        entry = dict(column=j, header=label, candidates=sorted(hits), total=0, nonzero=0)
        if not hits:
            entry["reason"] = "没有完全一致的 GSM 或登记标题"
        elif len(hits) > 1 or used[next(iter(hits))] > 1:
            entry["reason"] = "重名或多重对应，不能唯一配对"
        else:
            sid, = hits
            matched.add(sid)
            row = records[sid]
            entry.update(row, accession=sid, method="accession" if label == sid else "title")
            if not row["taxids"]:
                entry["reason"] = "GSM 缺少物种声明"
            elif taxid not in row["taxids"]:
                entry["reason"] = "GSM 未登记所选物种"
            elif not row["raw_counts"]:
                raise ValueError(f"{sid} 缺少一致的 GEO 原始计数声明，不能按计数处理。")
            else:
                selected.append(entry)
                continue
        excluded.append(entry)
    if len(selected) < 2:
        raise ValueError("核对物种、GSM 和重名列后，可唯一对应的样本不足两列。")
    return selected, excluded, sorted(set(records) - matched)


def _write(matrix, metadata, dest, records, taxid, prefix):
    gene_pattern = re.compile(r"(" + prefix + r"[0-9]{11})(?:\.[0-9]+)?")
    seen = set()
    with ingest._open(matrix) as (first, lines), dest.open("xb") as file, \
            gzip.GzipFile(filename="", mode="wb", fileobj=file, mtime=0) as out:
        data = ingest._reader(first, lines)
        header = [s.strip() for s in next(data)]
        n = len(header)-1
        if not 2 <= n <= ingest.MAX_SAMPLES or ingest._key(header[0]) not in ingest._GENE_HEADERS:
            raise ValueError("物种筛选需要带基因标识列的基因×样本矩阵，含 2 至 2000 个样本。")
        selected, excluded, unmatched = _columns(header[1:], records, taxid)
        ids = [r["accession"] for r in selected]
        labels, _ = ingest._match(ids, ingest.metadata_rows(metadata))
        if any(r["status"] != "matched" or r["accession"] != s for r, s in zip(labels, ids)):
            raise ValueError("物种筛选后的 GSM 不能唯一回接至 GEO 样本登记。")
        keep = [r["column"]-1 for r in selected]
        ledger = sorted(selected+excluded, key=lambda r: r["column"])
        out.write(("\t".join(["gene_id", *ids])+"\n").encode("ascii"))
        for line, row in enumerate(data, 2):
            if len(row) != n+1 or line-1 > ingest.MAX_GENES or (line-1)*n > ingest.MAX_VALUES:
                raise ValueError(f"矩阵第 {line} 行列数不一致或原表行数、观测数超限。")
            gene = row[0].strip()
            match = gene_pattern.fullmatch(gene)
            if not match:
                raise ValueError(f"第 {line} 行不符合所选物种的 {prefix} 基因编号，禁止跨物种拼接。")
            if match[1] in seen:
                raise ValueError(f"第 {line} 行基因编号重复，无法确认计数来源。")
            seen.add(match[1])
            for j, entry in enumerate(ledger, 1):
                value = row[j].strip()
                if not _COUNT.fullmatch(value):
                    raise ValueError(f"第 {line} 行第 {j+1} 列与原始计数声明不符，需要非负整数。")
                x = int(value)
                entry["total"] += x
                entry["nonzero"] += int(x > 0)
                row[j] = value
            out.write(("\t".join([gene, *(row[j] for j in keep)])+"\n").encode("ascii"))
    if len(seen) < 3 or any(not r["total"] for r in selected):
        raise ValueError("所选物种不足三个基因或存在全零样本。")
    if dest.stat().st_size > ingest.MAX_FILE:
        raise ValueError("筛选后的矩阵超过压缩包上限。")
    return len(seen), selected, excluded, unmatched


def _hash(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def prepare(matrix, metadata, out_path, organism):
    """Return a provenance ledger and publish one deterministic GSM-keyed gzip table."""
    if organism not in _SPECIES:
        raise ValueError("请明确选择小鼠（mouse）或人（human），禁止自动选择或拼接人鼠计数。")
    if not metadata:
        raise ValueError("物种筛选需要原始 GEO 样本登记。")
    taxid, name, prefix, label = _SPECIES[organism]
    records, technical, bio = _registration(metadata)
    out_path = Path(out_path)
    with tempfile.TemporaryDirectory(dir=out_path.parent, prefix=".species-") as tmp:
        dest = Path(tmp)/"selected.tsv.gz"
        genes, selected, excluded, unmatched = _write(matrix, metadata, dest, records, taxid, prefix)
        mixed = [r["total"] for r in selected if len(r["taxids"]) > 1]
        single = [r["total"] for r in selected if len(r["taxids"]) == 1]
        ambiguous = sum(bool(r["candidates"]) and "accession" not in r for r in excluded)
        note = (f"已核对 {genes:,} 行 {label}（{prefix}）基因及 GEO 原始计数声明。"
                f"按 GSM 或完整标题唯一匹配并核对物种，保留 {len(selected)} 列，"
                f"排除 {len(excluded)} 列（含重名或多重对应 {ambiguous} 列）。")
        if mixed:
            note += f"其中保留双物种登记 {len(mixed)} 列，所选物种总计数每列 {min(mixed):,}–{max(mixed):,}"
            if single:
                note += f"，单物种登记为 {min(single):,}–{max(single):,}"
            note += "。计数深度和跨物种比对可能影响距离，非零读段不能单独证明样本来源。"
        if bio is not None:
            note += f"系列设计声明 {bio} 个生物样本，当前登记有 {len(records)} 条 GSM。"
        note += ("原始登记提及技术重复。" if technical else "技术重复关系未知。")
        note += "重复归属未经逐列确认，未按列名合并。列数不能当作独立生物重复数，仅作描述。"
        result = dict(organism=organism, taxid=taxid, species=name, genes=genes,
                      selected=selected, excluded=excluded, unmatched=unmatched,
                      note=note, unit_hint="counts", descriptive_only=True,
                      technical_replicates="mentioned" if technical else "unknown", biological_samples=bio,
                      replicate_labels=[r["accession"] for r in selected if _REP.search(r["title"])],
                      matrix_sha256=_hash(matrix), metadata_sha256=_hash(metadata), sha256=_hash(dest))
        # No partial output on failure and never replace an existing input.
        if os.name == "nt":
            os.rename(dest, out_path)
        else:
            os.link(dest, out_path)
    return result
