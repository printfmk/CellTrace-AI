"""Blind expression analysis. The caller supplies all inputs, including configuration."""
from __future__ import annotations

import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform
from scipy.stats import rankdata


def _json(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2),
                          encoding="utf-8")


def _cell(value):
    if value is None:
        return ""
    if isinstance(value, (list, dict, bool)):
        return json.dumps(value, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    return value


def _tsv(path, fields, rows):
    with Path(path).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows([_cell(x) for x in row] for row in rows)


def _table(path, fields, rows):
    _tsv(path, fields, ([row.get(field) for field in fields] for row in rows))


def _matrix(path, ids, a):
    _tsv(path, ["id", *ids],
         ([sid, *(float(x) if np.isfinite(x) else None for x in row)]
          for sid, row in zip(ids, a)))


def _z_scores(values, cfg):
    v = np.array(values, dtype=float)
    valid = np.isfinite(v)
    result = np.full(len(v), np.nan)
    if valid.sum() >= cfg["minimum_screen_samples"]:
        m = np.median(v[valid])
        mad = np.median(np.abs(v[valid] - m))
        if mad > cfg["epsilon"]:
            result[valid] = (v[valid] - m) / (mad * cfg["mad_scale"])
    return [float(x) if np.isfinite(x) else None for x in result]


def _column_qc(X, ids, eps):
    qc = []
    for sid, col in zip(ids, X.T):
        obs = col[np.isfinite(col)]
        row = dict(id=sid, missing=int(col.size - obs.size), negative=int((obs < 0).sum()),
                   zero=int((obs == 0).sum()), detected=int((obs > 0).sum()), retained=False,
                   noninteger=int((np.abs(obs - np.rint(obs)) > eps).sum()), reason="")
        if obs.size:
            q = np.quantile(obs, [0, .25, .5, .75, .99, 1])
            row.update(zip(("min", "q25", "median", "q75", "q99", "max"), map(float, q)))
            row.update(total=float(obs.sum()), iqr=float(q[3] - q[1]))
        if not obs.size:
            row["reason"] = "no_finite_values"
        elif np.all(obs == 0):
            row["reason"] = "all_zero"
        elif np.ptp(obs) <= eps:
            row["reason"] = "constant"
        qc.append(row)
    return qc


def _abstain(out, message):
    _json(out / "abstention.json", {"status": "insufficient", "reason": message})
    raise ValueError(message)


def _prepare(X, genes, ids, unit, out, cfg):
    eps = cfg["epsilon"]
    flags, warnings = [], []
    qc = _column_qc(X, ids, eps)
    qc_fields = ["id", "retained", "reason", "missing", "negative", "zero", "detected",
                 "noninteger", "total", "library", "min", "q25", "median", "q75", "q99", "max",
                 "iqr", "detected_z", "iqr_z", "log_total_z", "duplicate_of"]
    _table(out / "qc.tsv", qc_fields, qc)
    if unit == "counts" and any(r["negative"] for r in qc):
        _abstain(out, "原始计数含负数，需确认单位或修正输入。")
    good = [i for i, r in enumerate(qc) if not r["reason"]]
    if len(good) < cfg["minimum_samples"]:
        _abstain(out, "清洗前有效样本不足，详见 qc.tsv。")
    g = [str(x).strip() if x is not None else "" for x in genes]
    freq = Counter(g)
    raw = X[:, good]
    finite = np.isfinite(raw).all(axis=1)
    zero = (raw == 0).all(axis=1)
    date_like = re.compile(r"(?:0?[1-9]|[12]\d|3[01])[-/](?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)", re.I)
    date_count = sum(bool(date_like.fullmatch(x)) for x in g)
    if date_count:
        warnings.append(f"检测到 {date_count} 行日期形式的基因标识，可能存在表格格式转换。已排除并保留原标识，不推测基因名。")
    reason = ["empty_id" if not x else "duplicate_id" if freq[x] > 1 else
              "date_like_id" if date_like.fullmatch(x) else
              "nonfinite" if not finite[i] else "all_zero" if zero[i] else "retained"
              for i, x in enumerate(g)]
    kept = np.flatnonzero([r == "retained" for r in reason])
    x = raw[kept]
    def save_reasons():
        _tsv(out / "gene_qc.tsv", ["row", "gene", "status"],
             ((i + 1, name, r) for i, (name, r) in enumerate(zip(g, reason))))
    if len(x) < cfg["minimum_features"]:
        save_reasons()
        _abstain(out, "无重复标识、数值完整的非零特征不足，详见 gene_qc.tsv。")
    # Repeated nonzero profiles can arise from sparse measurements. Do not merge genes.
    distinct = len({hashlib.sha256(v.tobytes()).digest() for v in x})
    library = x.sum(axis=0)
    if not np.isfinite(library).all():
        _abstain(out, "列总量溢出，请核对数值尺度。")
    for i, m in zip(good, library):
        qc[i]["library"] = float(m)
    metrics = dict(unit=unit, raw_genes=len(g), raw_samples=len(ids),
                   clean_genes=len(x), repeated_profiles=len(x)-distinct,
                   minimum=float(x.min()), maximum=float(x.max()),
                   q99=float(np.quantile(x, .99)), fractional=bool(any(r["noninteger"] for r in qc)))
    possible_log = any(r["negative"] for r in qc) or (
        metrics["maximum"] <= cfg["possible_log_max"] and metrics["q99"] <= cfg["possible_log_q99"])
    metrics["possible_log"] = possible_log
    linear = False
    threshold = None
    if unit == "counts":
        linear = True
        if metrics["fractional"]:
            warnings.append("含非整数计数，按连续估计量归一化，未作原始读段计数检验。")
        if possible_log:
            warnings.append("计数范围较小，请核实原始计数声明及是否已变换。")
        # A zero clean library is flagged below and never used for a distance.
        x = np.divide(x, library, out=np.zeros_like(x), where=library > 0) * 1e6
        threshold = cfg["counts_cpm_floor"]
        transform = f"log2(CPM+{cfg['pseudocount']:g})"
    elif unit in ("fpkm", "tpm", "rpm") and not possible_log:
        threshold = cfg["continuous_floor"]
        linear = True
        transform = f"log2({unit.upper()}+{cfg['pseudocount']:g})"
    else:
        transform = "as_is"
        if unit == "unknown":
            warnings.append("单位未知，按输入数值描述。尺度和是否取过对数均待核实。")
        elif unit != "log":
            warnings.append("连续表达范围较小或含负值，可能已变换。保留原尺度。")
    n_floor = int(np.ceil(cfg["minimum_fraction"] * x.shape[1]))
    if linear:
        expressed = (x >= threshold).sum(axis=1) >= n_floor
        x = np.log2(x + cfg["pseudocount"])
    else:
        expressed = np.ones(len(x), dtype=bool)
    variable = np.ptp(x, axis=1) > eps
    for j, k in enumerate(kept):
        if not expressed[j]:
            reason[k] = "low_expression"
        elif not variable[j]:
            reason[k] = "invariant"
    select = expressed & variable
    x = x[select]
    kept = kept[select]
    save_reasons()
    if len(x) < cfg["minimum_features"]:
        _abstain(out, "表达量及变化过滤后有效特征不足，详见 gene_qc.tsv。")
    valid = (np.ptp(x, axis=0) > eps) & (np.linalg.norm(x - x.mean(axis=0), axis=0) > eps)
    for j, i in enumerate(good):
        qc[i]["retained"] = bool(valid[j])
        if not valid[j]:
            qc[i]["reason"] = "constant_after_filter"
    retained = [i for i, ok in zip(good, valid) if ok]
    for i, row in enumerate(qc):
        if row["reason"]:
            flags.append(dict(id=ids[i], code="excluded", detail=row["reason"]))
        if row["missing"]:
            flags.append(dict(id=ids[i], code="missing", detail=f"非有限值 {row['missing']} 项。"))
    # Equal vectors on cleaned, untransformed observations are kept for QC and sensitivity.
    duplicates = defaultdict(list)
    complete_rows = np.flatnonzero(finite & ~zero)
    for i in retained:
        clean_col = X[complete_rows, i]
        clean_col[clean_col == 0] = 0.
        duplicates[hashlib.sha256(clean_col.tobytes()).digest()].append(i)
    for same in duplicates.values():
        if len(same) > 1:
            for i in same:
                others = sorted(ids[j] for j in same if j != i)
                qc[i]["duplicate_of"] = others
                flags.append(dict(id=ids[i], code="identical_profile",
                                  detail="清洗前完整行数值与 " + "、".join(others) + " 相同。"))
    # The sum of per-million normalized expression is fixed by construction.
    # Scoring its tiny rounding discrepancies as library-size outliers is misleading.
    score_totals = linear and unit not in {"rpm", "tpm"}
    for key in ["detected", "iqr"] + (["log_total"] if score_totals else []):
        scores = _z_scores([np.log2(qc[i]["total"] + 1) if key == "log_total" else qc[i][key]
                            for i in retained], cfg)
        for i, z in zip(retained, scores):
            qc[i][key + "_z"] = z
            if z is not None and abs(z) >= cfg["screen_mad_z"]:
                flags.append(dict(id=ids[i], code=key + "_outlier", detail=f"{key} 稳健 z = {z:.4g}"))
    _table(out / "qc.tsv", qc_fields, qc)
    if len(retained) < cfg["minimum_samples"]:
        _abstain(out, "过滤后有效样本不足，不能计算样本相关。")
    metrics.update(transform=transform, min_detected_samples=n_floor if linear else None,
                   detection_threshold=threshold, gene_reasons=dict(Counter(reason)),
                   n_samples=len(retained), n_features=len(kept))
    _json(out / "filtering.json", metrics)
    return (x[:, valid], [g[i] for i in kept], [ids[i] for i in retained],
            transform, warnings, flags, metrics)


def _distance(x, eps):
    centered = x - x.mean(axis=0)
    norms = np.linalg.norm(centered, axis=0)
    normed = np.divide(centered, norms, out=np.full_like(centered, np.nan), where=norms > eps)
    dist = 1 - np.clip(normed.T @ normed, -1., 1.)
    dist[dist < eps] = 0.
    return dist


def _neighbors(dist, ids, cfg):
    d = dist.copy()
    np.fill_diagonal(d, np.nan)
    result = []
    for sid, row in zip(ids, d):
        finite = np.sort(row[np.isfinite(row)])
        nearest = None if not len(finite) else float(finite[0])
        ties = [] if nearest is None else sorted(ids[j] for j, v in enumerate(row)
                                                 if abs(v - nearest) <= cfg["epsilon"])
        isolation = float(np.median(finite[:cfg["neighbors"]])) if len(finite) else None
        result.append(dict(id=sid, neighbor=ties[0] if ties else None, neighbors=ties,
                           distance=nearest, correlation=1-nearest if ties else None,
                           isolation=isolation))
    for row, score in zip(result, _z_scores([r["isolation"] for r in result], cfg)):
        row.update(score=score, flag=None if score is None else score >= cfg["screen_mad_z"])
    return result


def _pca(x, ids, out, cfg):
    centered = x - x.mean(axis=1, keepdims=True)
    eig, axes = np.linalg.eigh(centered.T @ centered)
    positive = eig > cfg["epsilon"] * max(float(eig.max()), 0.)
    eig = eig[positive][::-1]
    axes = axes[:, positive][:, ::-1]
    if not len(eig):
        _abstain(out, "样本间无可用方差。")
    n_pc = min(len(eig), cfg["max_pcs"])
    v = (eig[:n_pc] / eig.sum()).tolist()
    coords = axes[:, :n_pc] * np.sqrt(eig[:n_pc])
    signs = np.sign(coords[np.abs(coords).argmax(axis=0), np.arange(n_pc)])
    coords *= signs
    fields = ["pc" + str(j + 1) for j in range(max(2, n_pc))]
    pcs = [dict(id=sid, **{field: float(z[k]) if k < n_pc else 0.
                            for k, field in enumerate(fields)}) for sid, z in zip(ids, coords)]
    _table(out / "pca.tsv", ["id", *fields], pcs)
    _tsv(out / "variance.tsv", ["pc", "fraction", "eigenvalue"],
         ((fields[k], p, float(eig[k] / (len(ids) - 1))) for k, p in enumerate(v)))
    return pcs, v


def compute(X, genes, ids, unit, out, config):
    """Persist blind matrices, flags and sensitivity diagnostics. Return JSON-safe summary."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    cfg = config
    if (cfg["primary"], cfg["alternative"], cfg["linkage"], cfg["inference"]) != (
            "pearson", "spearman", "average", "descriptive_only"):
        raise ValueError("不支持的统计配置。")
    _json(out / "statistics.json", cfg)
    X = np.asarray(X, dtype=np.float64)
    if X.ndim != 2 or X.shape != (len(genes), len(ids)):
        _abstain(out, "矩阵方向应为基因 × 样本，标识长度须与维度一致。")
    if len(set(ids)) != len(ids) or any(not str(k).strip() for k in ids):
        _abstain(out, "匿名列键重复或为空，不能回接。")
    if unit not in {"counts", "fpkm", "tpm", "rpm", "log", "unknown"}:
        _abstain(out, "单位参数无效。不能确定时请传 unknown。")
    x, g, aids, transform, warnings, flags, metrics = _prepare(X, genes, ids, unit, out, cfg)
    eps = cfg["epsilon"]
    np.save(out / "normalized.npy", x, allow_pickle=False)
    _json(out / "genes.json", g)
    _json(out / "ids.json", aids)
    d = _distance(x, eps)
    if not np.isfinite(d).all():
        _abstain(out, "主相关矩阵含不可计算项，请检查尺度和常数列。")
    np.fill_diagonal(d, 0.)
    _matrix(out / "distance.tsv", aids, d)
    _matrix(out / "correlation.tsv", aids, 1-d)
    pcs, variance = _pca(x, aids, out, cfg)
    tree = linkage(squareform(d, checks=False), method=cfg["linkage"])
    _tsv(out / "cluster.tsv", ["node", "left", "right", "distance", "size"],
         ((i + len(aids), int(a), int(b), h, int(n)) for i, (a,b,h,n) in enumerate(tree)))
    _tsv(out / "leaves.tsv", ["node", "id"], enumerate(aids))
    sd = _distance(rankdata(x, axis=0), eps)
    var = x.var(axis=1)
    target = max(cfg["minimum_features"], int(np.ceil(len(g)*cfg["alternative_variance_fraction"])))
    top = var >= np.sort(var)[-target] - eps
    hd = _distance(x[top], eps)
    _matrix(out / "alternate_distance.tsv", aids, sd)
    _matrix(out / "variable_distance.tsv", aids, hd)
    _json(out / "variable_genes.json", [name for name, keep in zip(g, top) if keep])
    near = _neighbors(d, aids, cfg)
    for row, alt, high in zip(near, _neighbors(sd, aids, cfg), _neighbors(hd, aids, cfg)):
        for method, comp in (("alternate", alt), ("variable", high)):
            stable = (bool(set(comp["neighbors"]) & set(row["neighbors"]))
                      if comp["neighbors"] else None)
            row.update({method: comp["neighbor"],
                        method + "_neighbors": comp["neighbors"],
                        method + "_distance": comp["distance"], method + "_stable": stable,
                        method + "_score": comp["score"], method + "_flag": comp["flag"]})
        row["stable"] = row["alternate_stable"]
        if row["flag"]:
            flags.append(dict(id=row["id"], code="isolation",
                              detail=f"局部距离稳健 z = {row['score']:.4g}"))
    if not any(r["score"] is not None for r in near):
        warnings.append("样本过少或局部距离 MAD 为零，孤立分数不可用。")
    if not np.isfinite(hd).all():
        warnings.append("高方差特征筛选后有常数列，相应距离及稳定性留空。")
    _table(out / "nearest.tsv", list(near[0]), near)
    _table(out / "flags.tsv", ["id", "code", "detail"], flags)
    result = dict(unit=unit, transform=transform, n_genes=len(genes), n_samples=len(aids),
                  n_features=len(g), n_input_samples=len(ids), pcs=pcs, variance=variance,
                  nearest=near, flags=flags, warnings=warnings, status="ok",
                  n_variable_features=int(top.sum()), fractional=metrics["fractional"])
    _json(out / "molecular.json", result)
    return result
