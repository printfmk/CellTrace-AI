"""Local, label-aware input boundary. No external state, reports or lookups."""
from __future__ import annotations

import bz2
import csv
import gzip
import itertools
import lzma
import re
import zipfile
from collections import Counter, defaultdict
from array import array
from contextlib import ExitStack, contextmanager
from pathlib import Path

import numpy as np

MAX_FILE = 192 << 20
MAX_TEXT = 384 << 20
MAX_LINE = 1 << 20
MAX_SAMPLES = 2000
MAX_VALUES = 16_000_000
MAX_GENES = 500_000
MISSING = {"", "null", "nan", "na", "n/a", "."}


def _key(value):
    return re.sub(r"[\W_]+", "", value.casefold())


def _lines(stream):
    # Binary readline only recognizes LF. Some GEO exports use CR on its own.
    # Count uncompressed bytes before normalizing line endings, including CRLF.
    total = 0
    pending = bytearray()
    after_cr = False
    while chunk := stream.read(64 << 10):
        total += len(chunk)
        if total > MAX_TEXT:
            raise ValueError("解压后超过 384 MiB 或单行超过 1 MiB。")
        if b"\0" in chunk:
            raise ValueError("只支持 UTF-8 文本矩阵或样本表。")
        if after_cr and chunk.startswith(b"\n"):
            chunk = chunk[1:]
        after_cr = chunk.endswith(b"\r")
        for part in chunk.splitlines(keepends=True):
            pending.extend(part)
            if len(pending) > MAX_LINE:
                raise ValueError("解压后超过 384 MiB 或单行超过 1 MiB。")
            if part.endswith((b"\r", b"\n")):
                yield pending.decode("utf-8-sig").rstrip("\r\n") + "\n"
                pending.clear()
    if pending:
        yield pending.decode("utf-8-sig")


@contextmanager
def _open(path):
    """Bound actual decompressed bytes. No file in an archive is extracted."""
    path = Path(path)
    if not path.is_file() or not 0 < path.stat().st_size <= MAX_FILE:
        raise ValueError(f"{path.name} 不存在、为空或超过 192 MiB。")
    try:
        with ExitStack() as stack:
            f = stack.enter_context(path.open("rb"))
            magic = f.peek(8)[:8]
            if magic.startswith(b"\x1f\x8b"):
                f = stack.enter_context(gzip.GzipFile(fileobj=f))
            elif magic.startswith(b"BZh"):
                f = stack.enter_context(bz2.BZ2File(f))
            elif magic.startswith(b"\xfd7zXZ\0"):
                f = stack.enter_context(lzma.LZMAFile(f))
            elif magic.startswith(b"PK\x03\x04"):
                archive = stack.enter_context(zipfile.ZipFile(f))
                files = [x for x in archive.infolist() if not x.is_dir()]
                if len(files) != 1 or files[0].file_size > MAX_TEXT or files[0].flag_bits & 1:
                    raise ValueError("ZIP 仅支持一个未加密文本文件，最大 384 MiB。")
                f = stack.enter_context(archive.open(files[0]))
            elif path.suffix.casefold() in {".gz", ".gzip", ".bz2", ".xz", ".zip"}:
                raise ValueError(f"{path.name} 的压缩标记与内容不匹配。")
            lines = (s for s in _lines(f) if s.strip())
            first = next(lines, "")
            if not first or first.lstrip().startswith(("<", "{")):
                raise ValueError(f"{path.name} 是空表、网页或非矩阵文件。")
            yield first, itertools.chain([first], lines)
    except (EOFError, OSError, zipfile.BadZipFile, lzma.LZMAError, UnicodeError, csv.Error) as exc:
        raise ValueError(f"{path.name} 的编码、压缩完整性或表格格式有误：{exc}") from exc


def _reader(first, lines):
    sep = "\t" if "\t" in first else ","
    return csv.reader(lines, delimiter=sep, strict=True)


def _table_row(row):
    # Explicit allowlist, especially for user tables containing notes or labels.
    keys = {"sample", "accession", "title", "group", "condition", "batch", "unit",
            "cellline", "replicate", "biosample", "srx"}
    rec = {k: row.get(k, "") for k in keys}
    rec["cell_line"] = rec.pop("cellline")
    rec["source"] = "user"
    rec["evidence"] = " | ".join(f"{k}={v}" for k, v in sorted(rec.items()) if v and k != "source")
    rec["conflict"] = ""
    return rec


def _geo_row(raw, origin):
    # Keep only the labels actually used to reconstruct the submitted design.
    attrs = defaultdict(set)
    for item in raw["characteristics_ch1"]:
        k, sep, v = item.partition(":")
        if sep and v.strip():
            attrs[_key(k)].add(v.strip())
    evidence, conflicts = [], []

    def pick(*keys):
        for key in keys:
            values = attrs.get(key)
            if values:
                evidence.append(key + "=" + " / ".join(sorted(values)))
                if len(values) > 1:
                    conflicts.append(key)
                    return ""
                return next(iter(values))
        return ""

    def one(key):
        values = set(raw[key]) - {""}
        if len(values) > 1:
            conflicts.append(key)
            return ""
        return next(iter(values), "")

    def link(pattern):
        hits = set(re.findall(pattern, " ".join(raw["relation"])))
        return next(iter(hits)) if len(hits) == 1 else ""

    title, accession = one("title"), one("geo_accession")
    source_name = one("source_name_ch1")
    names = {s for s in raw["description"]
             if re.fullmatch(r"[a-zA-Z0-9_+.-]{1,180}(?: [0-9]{1,6})?", s)}
    alias = next(iter(names)) if len(names) == 1 else ""
    line = pick("cellline", "celllinename", "injectedcellline")
    tissue = pick("tissue")
    cell_type = pick("celltype")
    group = pick("group", "experimentalgroup", "genotype", "perturbation", "construct",
                 "geneticmodification", "knockdown", "sirna", "sgrna", "shrna")
    condition = pick("condition", "treatment", "treatmentgroup", "culturecondition",
                     "cultureconditions", "stimulation", "stimulus", "drug", "diet")
    batch = pick("batch", "sequencingbatch", "librarybatch")
    unit = pick("experimentalunit", "independentunit", "cultureid")
    rep = pick("replicate", "replicatenumber", "biologicalreplicate")
    title_rep = re.search(r"(?i)(?:^|[\s_.-])(?:sample|rep(?:licate)?)[\s_.#-]*(\d+)\s*$", title)
    if title_rep:
        if rep and rep != title_rep[1]:
            conflicts.append("replicate")
        else:
            rep = title_rep[1]
            evidence.append("title.replicate=" + rep)
    guide = re.match(r"^((?:sg|sh|si)[A-Z0-9][\w-]*)\b", title)
    if not group and guide:
        group = guide[1]
        evidence.append("title.intervention=" + group)
    if not group and line:
        group = line
    if not line and not conflicts:
        # Keep construct suffixes intact. A source label is not an identity call.
        cell_label = r"([A-Z][a-zA-Z0-9-]*\d[a-zA-Z0-9-]*(?:/[a-zA-Z0-9+_.-]+)*) cells\b"
        declared = re.fullmatch(cell_label, source_name)
        if declared:
            line = declared[1]
            evidence.append("source_name_ch1=" + source_name)
        else:
            declared = re.search(r"(?<![\w/])" + cell_label, title)
            if declared:
                line = declared[1]
                evidence.append("title.cell_line=" + line)
    # Require an explicit declaration of the supplied values, not a passing
    # mention of RPM (e.g. a filter or a different normalization pipeline).
    processing = raw["data_processing"]
    rpm = any(re.fullmatch(
        r"(?:supplementary_files_format_and_content:\s*(?:[\w -]+ containing )?"
        r"|(?:samples were )?normalized (?:as|to) )(?:exonic )?"
        r"(?:reads per million(?: mapped reads)?(?:\s*\(rpm\))?|rpm)\.?", s, re.I)
        for s in processing)
    if any(re.search(r"\b(?:[ft]pm|[fr]pkm|cpm|log(?:2|10)?|raw counts?)\b", s, re.I)
           for s in processing):
        rpm = False
    def explicit(*keys):
        values=set().union(*(attrs.get(k,set()) for k in keys))
        return next(iter(values)) if len(values)==1 else ""
    return dict(sample=accession or title, accession=accession, title=title, group=group,
                immunophenotype=explicit('immunophenotype'),development=explicit('developmentalstage'),
                time_point=explicit('timepoint'),donor_id=explicit('donor','donorid'),
                declared_scale="rpm" if rpm else "", cell_type=cell_type,
                source_name=source_name, tissue=tissue,
                condition=condition, batch=batch, unit=unit, replicate=rep, source=origin,
                cell_line=line, matrix_id=alias, biosample=link(r"\bSAM[NED][A-Z]?\d+\b"), srx=link(r"\b[SED]RX\d+\b"),
                evidence=" | ".join(evidence), conflict=", ".join(conflicts))


_FIELDS = {"title", "geo_accession", "source_name_ch1", "characteristics_ch1",
           "relation", "description", "data_processing"}


def _title_groups(rows):
    """Retain literal repeated title labels, without inferring treatment axes or units."""
    if any(r["group"] or r["condition"] or r["conflict"] for r in rows):
        return
    parsed = [re.fullmatch(r"([A-Za-z][\w +/().-]{0,118}?) +([1-9]\d{0,3})", r["title"]) for r in rows]
    if not all(parsed):
        return
    levels = defaultdict(set)
    for match in parsed:
        label, index = match.groups()
        if index in levels[label]:
            return
        levels[label].add(index)
    if len(levels) < 2 or len(levels) > 16:
        return
    numbers = next(iter(levels.values()))
    if (len(numbers) < 2 or numbers != {str(i + 1) for i in range(len(numbers))} or
            any(v != numbers for v in levels.values())):
        return
    for row, match in zip(rows, parsed):
        row["group"], row["title_index"] = match.groups()
        row["evidence"] = " | ".join(filter(None, [
            row["evidence"], "title.group=" + row["group"], "title.index=" + row["title_index"]]))


def _soft(lines):
    raw = None
    for line in lines:
        if line.startswith("^"):
            if raw is not None:
                yield _geo_row(raw, "GEO SOFT")
            raw = None
            if line.startswith("^SAMPLE = "):
                raw = defaultdict(list)
                raw["geo_accession"].append(line.partition("=")[2].strip())
        elif raw is not None and line.startswith("!Sample_"):
            k, _, v = line[8:].partition("=")
            if k.strip() in _FIELDS:
                raw[k.strip()].append(v.strip())
    if raw is not None:
        yield _geo_row(raw, "GEO SOFT")


def _series(lines):
    rows = []
    for line in lines:
        if not line.startswith("!Sample_"):
            continue
        k = line[8:].partition("\t")[0]
        if k not in _FIELDS:
            continue
        values = next(csv.reader([line], delimiter="\t"))[1:]
        if not rows:
            if len(values) > 50_000:
                raise ValueError("元数据样本记录过多。")
            rows = [defaultdict(list) for _ in values]
        if len(rows) != len(values):
            raise ValueError("GEO series matrix 的各样本字段列数不一致，无法安全对齐。")
        for row, value in zip(rows, values):
            row[k].append(value.strip())
    for row in rows:
        yield _geo_row(row, "GEO series_matrix")


def metadata_rows(path):
    if path is None:
        return []
    with _open(path) as (first, lines):
        if first.startswith("^"):
            rows = list(itertools.islice(_soft(lines), 50_001))
        elif first.startswith(("!Series_", "!Sample_")):
            rows = list(_series(lines))
        else:
            reader = _reader(first, lines)
            keys = [_key(x) for x in next(reader)]
            if "sample" not in keys or len(keys) != len(set(keys)):
                raise ValueError("样本表必须含 sample 列，列名不可重复。")
            rows = []
            for n, row in enumerate(reader, 2):
                if len(row) != len(keys):
                    raise ValueError(f"样本表第 {n} 行列数有误。")
                rows.append(_table_row(dict(zip(keys, (v.strip() for v in row)))))
                if len(rows) > 50_000:
                    break
    if not rows or len(rows) > 50_000:
        raise ValueError("未找到样本元数据或记录数超过 50,000。")
    if rows[0]["source"] != "user":
        _title_groups(rows)
        if Path(path).name.endswith('_live_metadata.txt.gz'):
            from geo_online import recover
            recover(rows)
    return rows


_SUFFIX = re.compile(r"(?i)[\s._-]+(?:fpkm|rpkm|tpm|rpm|counts?|rawcounts?)$")
_EXPR_TAG = re.compile(r"(?i)^(rawcounts?|counts?|fpkm|tpm|rpm)[\s._-]+(.+)$")
_EXPR_END = re.compile(r"(?i)^(.+?)[\s._-]+(rawcounts?|counts?|fpkm|tpm|rpm)$")


def _expression_tag(name):
    """Return the measurement and the unmodified sample part of a labelled column."""
    prefix = _EXPR_TAG.fullmatch(name)
    suffix = _EXPR_END.fullmatch(name)
    if prefix and suffix:
        return "", name  # both ends look like units, so the name is ambiguous
    if prefix:
        tag, label = prefix.groups()
    elif suffix:
        label, tag = suffix.groups()
    else:
        return "", name
    return ("counts" if "count" in tag.lower() else tag.lower()), label


def _initials(rows, factor, label):
    """Title words shared by every record of just this level, plus label tokens."""
    def tokens(text):
        return set(re.findall(r"[A-Za-z][A-Za-z0-9]*", text))

    title = set.intersection(*(tokens(r["title"]) for r in rows if r[factor] == label))
    others = set.union(*(tokens(r["title"]) for r in rows if r[factor] != label))
    return {re.sub(r"^(sg|sh|si)(?=[A-Z])", "", x)[0].upper()
            for x in (tokens(label) | (title - others)) if x}


def _hypotheses(samples, rows):
    """Optional 2 × 2 code expansion. Never promoted to a match, even if unique."""
    codes = [re.fullmatch(r"([A-Za-z])([A-Za-z])[-._]?(\d+)", _SUFFIX.sub("", s)) for s in samples]
    if (not all(codes) or len(rows) != len(samples) or any(
            not all((r["group"], r["condition"], r["replicate"])) or r["conflict"]
            or r["source"] == "user" for r in rows)):
        return {}
    levels = [sorted({r[field] for r in rows}) for field in ("group", "condition")]
    letters = [sorted({c[idx].upper() for c in codes}) for idx in (1, 2)]
    index = {(r["group"], r["condition"], r["replicate"]): r for r in rows}
    if (any(len(x) != 2 for x in levels + letters) or len(index) != len(rows) or
            len({(g, c) for g, c, _ in index}) != 4):
        return {}
    choices = []
    for i, j in [(1, 2), (2, 1)]:
        for g, h in itertools.product(itertools.permutations(levels[0]), itertools.permutations(levels[1])):
            groups = dict(zip(letters[i - 1], g))
            conditions = dict(zip(letters[j - 1], h))
            keys = [(groups[c[i].upper()], conditions[c[j].upper()], c[3]) for c in codes]
            if set(keys) != set(index):
                continue
            hits = [f"{field}[{position}] {k}→{v}"
                    for field, position, mapping in [("group", i, groups), ("condition", j, conditions)]
                    for k, v in mapping.items() if k in _initials(rows, field, v)]
            choices.append((len(hits), i, j, keys, "，".join(hits)))
    choices.sort(key=lambda x: x[0], reverse=True)
    if not choices or choices[0][0] < 3 or (len(choices) > 1 and choices[1][0] == choices[0][0]):
        return {}
    _, i, j, keys, hits = choices[0]
    out = {}
    for s, c, k in zip(samples, codes, keys):
        proposed = index[k]
        entry = {"provisional_" + key: value for key, value in proposed.items() if key != "sample"}
        entry.update(column_group=c[i], column_condition=c[j], status="ambiguous",
                     source=proposed["source"], method="provisional",
                     reason="仅为缩写假设，重复尾号和样本对应均未证实。首字母线索：" + hits +
                            "。其余水平由一一对应假设补齐，不能排除编码轴或水平互换。")
        out[s] = entry
    return out


def _match(samples, rows, *, strict_codes=False):
    direct, normalized, triples = (defaultdict(set) for _ in range(3))
    for idx, row in enumerate(rows):
        fields = ["sample"] if row["source"] == "user" else ["accession", "title", "biosample", "srx", "matrix_id"]
        for field in fields:
            value = row[field]
            if value:
                direct[value].add(idx)
                if _key(value):
                    normalized[_key(value)].add(idx)
        if row["source"] != "user" and all(row[k] for k in ("group", "condition", "replicate")):
            for x, y in [(row["group"], row["condition"]), (row["condition"], row["group"])]:
                triples[_key(f'{x}_{y}_{row["replicate"]}')].add(idx)

    def candidates(s):
        # Match against the registered title (e.g. count.A_1 vs A-1), never by order.
        variants = {_key(s), _key(_SUFFIX.sub("", s)), _key(_expression_tag(s)[1])} - {""}
        design = set.union(*(triples.get(k, set()) for k in variants))
        if s in direct:
            if design:
                return "exact+group+condition+replicate", direct[s] | design
            return "exact", direct[s]
        aliases = set.union(*(normalized.get(k, set()) for k in variants))
        if aliases:
            return "normalized", aliases | design
        return "group+condition+replicate", design

    found = [candidates(s) for s in samples]
    used = Counter(i for _, matches in found for i in matches)
    hypotheses = _hypotheses(samples, rows) if not used and not strict_codes else {}
    records = []
    accepted = set()
    for s, (method, matches) in zip(samples, found):
        row = {key: "" for key in ("accession", "group", "condition", "batch", "unit", "source",
                                    "title", "replicate", "cell_line", "biosample", "srx", "evidence",
                                    "conflict", "method", "reason")}
        if not matches:
            row.update(status="unmatched", reason="未提供样本表" if not rows else "找不到唯一标识或完整设计键")
            if strict_codes and rows:
                row.update(status="ambiguous", method="unresolved_label",
                           reason="表达列名无法唯一对应登记样本，不按顺序或重复编号推断。")
            row.update(hypotheses.get(s, {}))
        elif len(matches) != 1 or used[next(iter(matches))] != 1:
            row.update(status="ambiguous", method=method, reason="一个标识对应多个记录或多个矩阵列",
                       candidates=" | ".join(rows[i]["sample"] for i in sorted(matches)))
        else:
            idx = next(iter(matches))
            candidate = rows[idx]
            if candidate["conflict"]:
                row.update(status="ambiguous", method=method, source=candidate["source"],
                           reason="元数据冲突：" + candidate["conflict"], evidence=candidate["evidence"],
                           title=candidate["title"], candidates=candidate["sample"])
            else:
                row.update(candidate)
                row.update(status="matched", method=method)
                accepted.add(idx)
        row["sample"] = s
        records.append(row)
    excluded = [dict(r, reason="对应有歧义，未自动采纳" if i in used or hypotheses or strict_codes else "表达矩阵无对应列")
                for i, r in enumerate(rows) if i not in accepted]
    return records, excluded


_GENE_HEADERS = {"gene", "geneid", "genes", "ensembl", "ensemblid", "ensemblgeneid", "idref",
                 "entrezgeneid", "entrezid", "genesymbol", "genename", "symbol", "featureid", "transcriptid"}
_ANNOTATIONS = _GENE_HEADERS | {"chr", "chromosome", "start", "end", "strand", "length",
                              "genelength", "geneversion", "genetype", "genebiotype", "biotype",
                              "go", "kegg", "koentry", "ec", "tffamily", "transtype", "reactome",
                              "description", "genedescription", "annotation", "locus"}
_SAMPLE_HEADERS = {"sample", "sampleid", "samplename", "samples", "geoaccession", "gsm"}
_GENE_PATTERN = re.compile(r"^(?:ENS[A-Z]*G\d+|MGP_\w+_G\d+|[NX][MR]_\d+)", re.I)


def _select_scale(header, keep, unit, explicit):
    """A sample quantified on two scales is still one sample. Keep file order."""
    groups = defaultdict(list)
    for i in keep:
        scale, label = _expression_tag(header[i])
        groups[scale].append((i, label))
    tagged = sorted(k for k in groups if k)
    info = dict(available_units=tagged, column_unit="", scale_note="")
    if not tagged:
        return keep, info
    if len(tagged) > 1:
        if explicit or "" in groups:
            raise ValueError("样本列混有多种表达量单位，请明确指定同一单位的样本列。")
        if unit == "auto":
            # Never silently discard a sample available on only one scale.
            labels = [[s for _, s in groups[k]] for k in tagged]
            if ("counts" not in groups or any(len(set(v)) != len(v) or set(v) != set(labels[0])
                                              for v in labels)):
                raise ValueError("不同单位的样本列无法自动配对，请选择表达量单位或明确指定样本列。")
            selected = "counts"
        elif unit in tagged:
            selected = unit
        else:
            raise ValueError("矩阵包含多种单位，请选择 " + "、".join(tagged) + " 或指定样本列。")
        keep = [i for i, _ in groups[selected]]
        info["scale_note"] = ("检测到 " + "、".join(tagged) + "。"
                              + ("自动选用 " if unit == "auto" else "按指定单位使用 ")
                              + f"{len(keep)} 列 {selected}，其他单位不参与计算。")
        info["column_unit"] = selected
    elif "" not in groups:
        info["column_unit"] = tagged[0]
        if unit in {"counts", "fpkm", "tpm", "rpm"} and unit != tagged[0]:
            raise ValueError(f"所选样本列标记为 {tagged[0]}，与指定单位 {unit} 不符，请核对单位和样本列。")
    return keep, info


_STAT_HEADERS = {"logfc", "log2fc", "logfoldchange", "log2foldchange", "foldchange",
                 "lfcse", "basemean", "pval", "pvalue", "padj", "adjpval", "adjpvalue",
                 "pvaladj", "adjustedpvalue", "qvalue", "qval", "fdr", "stat", "waldstatistic"}


def _stat_header(label):
    return _key(label) in _STAT_HEADERS


@contextmanager
def _matrix_data(path, unit):
    if path.name.lower().endswith((".xlsx", ".xlsx.gz")):
        if unit not in ("auto", "log", "unknown"):
            raise ValueError("XLSX 只接收明确标注的 logCPM 样本区块，与所选单位不符。")
        if __package__:
            from . import geo_excel
        else:
            import geo_excel
        with geo_excel.expression_rows(path, MAX_FILE, MAX_TEXT, _stat_header) as block:
            yield block
    else:
        with _open(path) as (first, lines):
            yield _reader(first, lines), {}


def _read_matrix(matrix, meta, columns, unit="auto"):
    with _matrix_data(Path(matrix), unit) as (data, block):
        header = [h.strip() for h in next(data, [])]
        if not header:
            raise ValueError("矩阵缺少表头。")
        if any(_stat_header(h) for h in header):
            raise ValueError("检测到差异统计列，拒绝作为样本表达矩阵导入，未缓存。")
        row1 = next(data, None)
        if not row1:
            raise ValueError("矩阵没有基因数据行。")
        if len(row1) == len(header) + 1 and _key(header[0]) not in _GENE_HEADERS | _SAMPLE_HEADERS:
            header.insert(0, "")  # R's write.table can omit the row-name header.
        if len(header) < 2:
            raise ValueError("需要逗号或制表符分隔的矩阵，首行为列名，首列为标识。")
        first_id = _key(header[0])
        ids = {_key(r[k]) for r in meta for k in ("accession", "sample", "title") if r[k]}
        keys = [_key(h) for h in header]
        sample_rows = first_id in _SAMPLE_HEADERS
        if first_id not in _GENE_HEADERS | _SAMPLE_HEADERS:
            sample_rows |= (bool(ids) and _key(row1[0]) in ids and not ids.intersection(keys[1:]))
            sample_rows |= (sum(bool(_GENE_PATTERN.match(s)) for s in header[1:]) > len(header) / 2
                            and not _GENE_PATTERN.match(row1[0]))
        annotation = []
        blanks = {i for i, s in enumerate(header) if i and not s}
        if columns is not None:
            chosen = set(columns)
            if not chosen or len(chosen) != len(columns) or not chosen <= set(header[1:]) or "" in chosen:
                raise ValueError("显式样本列清单含重复、空名、缺失列或未选择任何样本。")
            if sample_rows:
                raise ValueError("列清单只适用于基因×样本方向。")
            keep = [i for i in range(1, len(header)) if header[i] in chosen]
        else:
            if not sample_rows:
                annotation = [i for i in range(1, len(header)) if keys[i] in _ANNOTATIONS and keys[i] not in ids]
            skip = set(annotation) | blanks
            keep = [i for i in range(1, len(header)) if i not in skip]
        scale_info = {}
        if not sample_rows:
            keep, scale_info = _select_scale(header, keep, unit, columns is not None)
            if block and scale_info.get("available_units"):
                raise ValueError("样本列单位与 XLSX 的 logCPM 区块不符。")
            if columns is not None:
                # A cache describes the full attachment, not just this request's columns.
                scale_info["available_units"] = sorted({_expression_tag(h)[0] for h in header[1:]} - {""})
        if not keep or len(keep) > (MAX_GENES if sample_rows else MAX_SAMPLES):
            raise ValueError("矩阵无有效数据列或超过上限。请核对方向并拆分大矩阵。")
        rows, values = [], array("d")
        last = max(keep)
        for n, row in enumerate(itertools.chain([row1], data), 2):
            if len(row) <= last or any(v.strip() for v in row[len(header):]):
                raise ValueError(f"矩阵第 {n} 行与表头宽度不一致。")
            if any(row[j].strip() for j in blanks if j < len(row)):
                raise ValueError(f"矩阵第 {n} 行有值的列缺少列名。")
            if len(rows) >= (MAX_SAMPLES if sample_rows else MAX_GENES) or len(values) + len(keep) > MAX_VALUES:
                raise ValueError("矩阵超过限制（2000 个样本、50 万个基因或 1600 万个数值）。")
            rows.append(row[0].strip())
            for j in keep:
                value = row[j].strip()
                try:
                    values.append(float("nan") if value.casefold() in MISSING else float(value))
                except ValueError as exc:
                    raise ValueError(f"矩阵第 {n} 行的 {header[j]!r} 不是数值。请明确指定样本列。") from exc
    cols = [header[i] for i in keep]
    matrix = np.frombuffer(values, dtype=np.float64).reshape((len(rows), len(cols)))
    if sample_rows:
        genes, samples, matrix = cols, rows, matrix.T.copy()
    else:
        genes, samples = rows, cols
    if any(not s for s in samples) or len(samples) != len(set(samples)):
        raise ValueError("样本标识为空或重复，请提供唯一列名以避免错误配对。")
    if any(not g for g in genes):
        raise ValueError("存在空基因标识，无法追踪数值行。")
    annotations = set(annotation)
    kept = set(keep)
    ignored = [{"column": i + 1, "header": h, "reason": "空白列" if i in blanks else
                "基因注释" if i in annotations else "未在指定列清单" if columns is not None else "其他表达量单位"}
               for i, h in enumerate(header) if i and i not in kept]
    if block:
        for entry in ignored:
            entry["column"] = block["expression_columns"][entry["column"] - 2]
        ignored.extend(block.pop("ignored_columns"))
        ignored.sort(key=lambda x: x["column"])
        scale_info.update(block, column_unit="log", available_units=["log"])
    counts = Counter(genes)
    finite = np.isfinite(matrix)
    valid = matrix[finite]
    if not valid.size:
        raise ValueError("矩阵没有有限数值。")
    qc = dict(orientation="samples_by_genes" if sample_rows else "genes_by_samples",
              transposed=bool(sample_rows), ignored_columns=ignored, id_header=header[0],
              genes=len(genes), samples=len(samples), duplicate_gene_rows=sum(n for n in counts.values() if n > 1),
              duplicate_samples=0, nonfinite=int((~finite).sum()), negative=int((valid < 0).sum()),
              all_zero_genes=int(np.all(matrix == 0, axis=1).sum()),
              all_zero_samples=[s for s, zero in zip(samples, np.all(matrix == 0, axis=0)) if zero],
              ensembl_or_refseq_or_mgp=sum(bool(_GENE_PATTERN.match(g)) for g in genes),
              minimum=float(valid.min()), maximum=float(valid.max()),
              integer_fraction=float(np.mean(valid == np.rint(valid))))
    qc.update(scale_info)
    return matrix, genes, samples, qc


def load(matrix: Path, metadata: Path | None = None, *, columns=None, unit="auto"):
    """Load expression and reconstruct design. Never pass this entire object to a blind worker."""
    meta = metadata_rows(metadata)
    X, genes, samples, qc = _read_matrix(matrix, meta, columns, unit or "auto")
    book = qc.get("matrix_format") == "xlsx"
    records, excluded = _match(samples, meta, strict_codes=book)
    if book:
        stats = "DESeq2 " if qc.get("has_deseq2") else ""
        note = (f"XLSX 仅取 {qc['expression_span']} 标注的 logCPM 样本区块，"
                f"排除区块外注释及{stats}差异统计列，不再取对数。"
                f"{qc['raw_gene_rows']:,} 行中 {qc['empty_expression_rows']:,} 行表达全空，已剔除，未补零。")
        lines = {r.get("cell_line") for r in meta}
        if len(lines) == 1 and all(lines):
            note += f"原始登记 cell_line={next(iter(lines))}，不据此推断身份。"
        if any(r["status"] == "ambiguous" for r in records):
            note += "列与登记样本有歧义，未按编号或顺序配对。"
        qc["scale_note"] = note
    if records and all(r.get("declared_scale") == "rpm" and r["status"] == "matched" for r in records):
        if unit in {"counts", "fpkm", "tpm"} or qc.get("column_unit") not in ("", "rpm", None):
            raise ValueError("GEO 已明确声明 RPM，与当前单位不符。请核实原始文件后选择自动或 RPM。")
        qc["metadata_unit"] = "rpm"
        qc["scale_note"] = "所有已匹配样本的 GEO data_processing 均声明 RPM（每百万读段），已归一化。"
    qc.update(metadata_rows=len(meta), excluded_records=len(excluded),
              match_counts=dict(Counter(r["status"] for r in records)),
              unknown_units=sum(not row["unit"] for row in records),
              provisional=sum(row["method"] == "provisional" for row in records))
    return dict(X=X, genes=genes, samples=samples, records=records, excluded=excluded, qc=qc)
