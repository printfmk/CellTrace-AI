"""Descriptive design analysis after release of the frozen blind output."""
from __future__ import annotations

import csv
import json
import re
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np

if __package__:
    from .molstats import _json, _table, _tsv
else:
    from molstats import _json, _table, _tsv

FACTORS = ("group", "condition", "batch")


def _read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _median(values):
    return float(np.median(values)) if len(values) else None


def _encode(rows, keys):
    cols = [np.ones(len(rows))]
    labels = ["intercept"]
    for key in keys:
        levels = sorted(set(r[key] for r in rows))
        for level in levels[1:]:
            cols.append(np.array([r[key] == level for r in rows], dtype=float))
            labels.append(f"{key}={level}")
    return np.column_stack(cols), labels


def _rank(A):
    return int(np.linalg.matrix_rank(A)) if A.size else 0


def _residual_ss(gram, design):
    # Project a samples × samples Gram matrix, avoiding gene-wise hypothesis tests.
    u = np.linalg.svd(design, full_matrices=False)[0][:, :_rank(design)]
    residual = np.eye(len(gram)) - u @ u.T
    return max(0., float(np.trace(residual @ gram @ residual)))


def _gram(x):
    centered = x - x.mean(axis=1, keepdims=True)
    return centered.T @ centered


def _fraction(numerator, denominator, eps):
    return float(np.clip(numerator / denominator, 0., 1.)) if denominator > eps else None


def _alignment(rows, ids, d, factor, other, eps):
    """Compare labels only after neighbor computation. All ties have equal weight."""
    result = []
    for i, row in enumerate(rows):
        if not row[factor] or (other and not row[other]):
            continue
        candidates = [j for j, rr in enumerate(rows) if j != i and rr[factor]
                      and (not other or rr[other] and rr[other] != row[other])]
        if not candidates:
            continue
        distance = min(d[i,j] for j in candidates)
        ties = [j for j in candidates if d[i,j] <= distance + eps]
        agreement = sum(row[factor] == rows[j][factor] for j in ties) / len(ties)
        result.append(dict(id=ids[i], factor=factor, across=other or "", level=row[factor],
                           neighbors=[ids[j] for j in ties], levels=[rows[j][factor] for j in ties],
                           distance=float(distance), agreement=agreement, candidates=len(candidates),
                           same_level_available=any(rows[j][factor] == row[factor] for j in candidates),
                           other_level_available=any(rows[j][factor] != row[factor] for j in candidates)))
    return result


def _factor_analysis(rows, ids, x, d, out, cfg, warnings):
    eps = cfg["epsilon"]
    keys = [key for key in FACTORS if any(r[key] for r in rows)]
    complete = [i for i, r in enumerate(rows) if all(r[k] for k in keys)]
    complete_rows = [rows[i] for i in complete]
    A, names = _encode(complete_rows, keys)
    rank, columns = _rank(A), A.shape[1]
    _tsv(out / "design_matrix.tsv", ["id", *names],
         ([ids[i], *vec] for i, vec in zip(complete, A)))
    if rank < columns:
        warnings.append("完整记录的加性设计不满秩，混叠因素不能独立归因。")
    if rank >= len(complete):
        warnings.append("完整记录没有剩余自由度，不报告偏 R²。")
    if len(complete) < len(rows):
        warnings.append("加性设计仅纳入所有可用因素均有记录的样本，边际与完整记录分母可能不同。")
    full = _gram(x[:, complete]) if complete else None
    residual = _residual_ss(full, A) if complete else None
    joint = (_fraction(float(np.trace(full))-residual, float(np.trace(full)), eps)
             if complete and rank > 1 else None)
    alignments, factors = [], []
    for key in FACTORS:
        have = [i for i, r in enumerate(rows) if r[key]]
        labels = [rows[i] for i in have]
        levels = sorted(set(r[key] for r in labels))
        w, b = [], []
        for i,j in combinations(have, 2):
            (w if rows[i][key] == rows[j][key] else b).append(d[i,j])
        r2 = partial = None
        gain = 0
        if len(levels) > 1:
            gram = _gram(x[:, have])
            total = float(np.trace(gram))
            reduced = _residual_ss(gram, _encode(labels, [key])[0])
            r2 = _fraction(total - reduced, total, eps)
            if len(have) == len(levels):
                warnings.append(f"{key} 各水平仅一条记录，边际 R² 饱和，无法衡量重复性。")
            if complete:
                sub, _ = _encode(complete_rows, [k for k in keys if k != key])
                gain = rank - _rank(sub)
                if gain == len(levels) - 1 and rank < len(complete):
                    base = _residual_ss(full, sub)
                    partial = _fraction(base - residual, base, eps * max(1., float(np.trace(full))))
        neighbors = _alignment(rows, ids, d, key, None, eps)
        alignments.extend(neighbors)
        agree = (sum(r["agreement"] for r in neighbors)/len(neighbors)
                 if len(levels) > 1 and neighbors else None)
        factors.append(dict(factor=key, levels=levels, counts=dict(Counter(r[key] for r in labels)),
                            n=len(have), within=_median(w), between=_median(b), within_pairs=len(w),
                            between_pairs=len(b), r2=r2, agreement=agree, partial_r2=partial,
                            rank_gain=gain, full_n=len(complete), target_df=max(0, len(levels)-1)))
    cross = []
    for f, other in (("group", "condition"), ("condition", "group")):
        a = _alignment(rows, ids, d, f, other, eps)
        alignments.extend(a)
        eligible = [r for r in a if r["same_level_available"] and r["other_level_available"]]
        same, different = [], []
        for i, j in combinations(range(len(rows)), 2):
            left, right = rows[i], rows[j]
            if (all(r[f] and r[other] for r in (left, right)) and left[other] != right[other]):
                (same if left[f] == right[f] else different).append(d[i,j])
        cross.append(dict(factor=f, across=other, n=len(a), n_eligible=len(eligible),
                          agreement=sum(r["agreement"] for r in eligible)/len(eligible) if eligible else None,
                          within=_median(same), between=_median(different),
                          within_pairs=len(same), between_pairs=len(different),
                          exceptions=[r["id"] for r in eligible if r["agreement"] < 1.]))
    _table(out / "alignment.tsv",
           ["id", "factor", "across", "level", "neighbors", "levels", "distance", "agreement",
            "candidates", "same_level_available", "other_level_available"], alignments)
    _table(out / "cross.tsv", list(cross[0]), cross)
    _table(out / "factors.tsv", list(factors[0]), factors)
    return dict(rank=rank, columns=columns, n_design=len(complete), joint_r2=joint,
                factors=factors, cross=cross, terms=names)


def _pair_tables(rows, ids, d, out):
    _tsv(out / "pairs.tsv", ["id_left", "id_right", "distance", *["same_" + k for k in FACTORS]],
         ([ids[i], ids[j], float(d[i,j]),
           *(rows[i][k] == rows[j][k] if rows[i][k] and rows[j][k] else None for k in FACTORS)]
          for i,j in combinations(range(len(ids)), 2)))
    cells = []
    for key1, key2 in combinations(FACTORS, 2):
        c = defaultdict(list)
        for sid, r in zip(ids, rows):
            if r[key1] and r[key2]:
                c[r[key1], r[key2]].append(sid)
        for level1 in sorted({a for a,b in c}):
            for level2 in sorted({b for a,b in c}):
                samples = c.get((level1, level2), [])
                cells.append([key1, key2, level1, level2, len(samples), samples])
    _tsv(out / "contingency.tsv", ["factor1","factor2","level1","level2","n","ids"], cells)


def _contrast_specs(rows):
    for factor, fixed in [("group", "condition"), ("condition", "group")]:
        strata = sorted({r[fixed] for r in rows if r[fixed]}) or [""]
        for level in strata:
            groups = defaultdict(list)
            for i, r in enumerate(rows):
                if r[fixed] == level and r[factor]:
                    groups[r[factor]].append(i)
            for left, right in combinations(sorted(groups), 2):
                yield factor, fixed, level, left, right, groups[left], groups[right]


def _combine(x, rows, indices, use_units):
    members = defaultdict(list)
    for i in indices:
        members[rows[i]["unit"] if use_units else rows[i]["id"]].append(i)
    return {k: x[:, idx].mean(axis=1) for k, idx in members.items()}


def _sensitivity(left, right, mean_l, mean_r):
    # Delete a unit simultaneously from both cells when it contributes to both.
    nl, nr = len(left), len(right)
    lo = hi = None
    count = 0
    for k in sorted(left.keys() | right.keys()):
        if (k in left and nl == 1) or (k in right and nr == 1):
            continue
        ml = (mean_l * nl - left[k]) / (nl - 1) if k in left else mean_l
        mr = (mean_r * nr - right[k]) / (nr - 1) if k in right else mean_r
        value = mr - ml
        lo = value if lo is None else np.minimum(lo, value)
        hi = value if hi is None else np.maximum(hi, value)
        count += 1
    return lo, hi, count


def _contrast(spec, index, rows, x, genes, d, duplicated, out, cfg, matrices):
    factor, fixed, level, left, right, il, ir = spec
    key = f"C{index:03d}"
    filename = f"effects/{key}.tsv"
    active = [rows[i] for i in il + ir]
    limitations = []
    if not level:
        limitations.append("另一因素未提供，无法分层。")
    units = all(r["unit"] for r in active)
    if not units:
        limitations.append("独立培养单元记录不全，按样本记录描述，不能确认独立重复。")
    L, R = _combine(x, rows, il, units), _combine(x, rows, ir, units)
    if units and (len(L) != len(il) or len(R) != len(ir)):
        limitations.append("同一侧同一单元的多条记录已取平均。")
    overlap = len(L.keys() & R.keys()) if units else 0
    if overlap and not L.keys() == R.keys():
        limitations.append("仅部分单元配对，均值差包含非配对记录。")
    if min(len(L), len(R)) <= 1:
        limitations.append("至少一侧为单例，不能在该侧进行逐一删除。")
    if any(r["id"] in duplicated for r in active):
        limitations.append("涉及数值完全相同的记录，不能视为新增独立重复。")
    nuisance = []
    n_batch = sum(bool(r["batch"]) for r in active)
    if n_batch == len(active):
        nuisance.append("batch")
    elif n_batch:
        limitations.append("批次仅部分可用，无法判断控制批次后是否可估。")
    else:
        limitations.append("缺少批次信息，无法排除批次混杂。")
    if overlap:
        nuisance.append("unit")
    model, names = _encode(active, [*nuisance, factor])
    rank, columns = _rank(model), model.shape[1]
    gain = rank - _rank(model[:, :-1])
    estimable = bool(gain) if not (0 < n_batch < len(active)) else None
    if not gain:
        limitations.append("目标因素与批次或单元混叠，不能单独归因。")
    if rank >= len(active):
        limitations.append("设计饱和，没有剩余自由度。")
    matrices.extend([key, row["id"], names, vec.tolist()] for row, vec in zip(active, model))
    m_left, m_right = np.mean(list(L.values()), axis=0), np.mean(list(R.values()), axis=0)
    delta = m_right - m_left
    lo, hi, ndeleted = _sensitivity(L, R, m_left, m_right)
    fields = ["gene", "left_mean", "right_mean", "delta", "low", "high", "direction"]
    # Use the same precision for the summary and exported gene rows.
    def effect_row(j):
        diff = float(delta[j])
        return [genes[j], float(m_left[j]), float(m_right[j]), diff,
                float(lo[j]) if ndeleted else None, float(hi[j]) if ndeleted else None,
                "up" if diff > cfg["epsilon"] else "down" if diff < -cfg["epsilon"] else "flat"]
    _tsv(out / filename, fields, (effect_row(j) for j in range(len(genes))))
    order = np.argsort(-np.abs(delta), kind="stable")[:cfg["top_genes"]]
    top = [dict(zip(fields, effect_row(j))) for j in order]
    within_left = [d[i,j] for i,j in combinations(il, 2)]
    within_right = [d[i,j] for i,j in combinations(ir, 2)]
    between = [d[i,j] for i in il for j in ir]
    return dict(id=key, factor=factor, stratum=f"{fixed}={level}" if level else "unstratified",
                stratum_factor=fixed, stratum_level=level, left=left, right=right,
                n_left=len(il), n_right=len(ir), ids_left=[rows[i]["id"] for i in il],
                ids_right=[rows[i]["id"] for i in ir], units_known=units,
                units_left=len(L) if units else None, units_right=len(R) if units else None,
                paired=overlap if units else None, rank=rank, columns=columns, rank_gain=gain,
                estimable=estimable, terms=names, n_loo=ndeleted,
                within_left=_median(within_left), within_right=_median(within_right),
                within=_median(within_left + within_right), between=_median(between),
                within_pairs=len(within_left) + len(within_right), between_pairs=len(between),
                median_abs_delta=float(np.median(np.abs(delta))), top=top, file=filename,
                limitations=limitations)


def _factorial(rows, x, genes, out):
    """Descriptive four-cell contrast. Preserve the original labels and never split arbitrary names."""
    if any(r['condition'] or r['batch'] for r in rows):
        return None
    units=[r['unit'] for r in rows]
    if any(units) and (not all(units) or len(set(units))!=len(units)):
        return None
    groups=defaultdict(list)
    for j,r in enumerate(rows):
        groups[r['group']].append(j)
    if len(groups)!=4 or '' in groups or min(map(len,groups.values()))<2:
        return None
    bases=[g for g in groups if g.casefold() in ('control','vehicle','untreated')]
    if len(bases)!=1:return None
    candidates=[]
    for both in groups:
        parts=re.split(r'\s+(?:with|and|\+)\s+',both,flags=re.I)
        if len(parts)==2 and {bases[0],both,*parts}==set(groups):
            candidates.append([bases[0],*parts,both])
    if len(candidates)!=1:return None
    labels=candidates[0]
    means=[x[:,groups[g]].mean(axis=1) for g in labels]
    z,a,b,ab=means
    diff=(ab-b)-(a-z)
    lo,hi=diff.copy(),diff.copy()
    for g,mean,sign in zip(labels,means,[1,-1,-1,1]):
        for j in groups[g]:
            variant=diff+sign*(mean-x[:,j])/(len(groups[g])-1)
            lo=np.minimum(lo,variant)
            hi=np.maximum(hi,variant)
    _tsv(out/'factorial.tsv',['feature','baseline','A','B','AB','A_minus_baseline','AB_minus_B','difference_of_differences','loo_min','loo_max'],
         zip(genes,z,a,b,ab,a-z,ab-b,diff,lo,hi))
    return dict(labels=labels,sizes=[len(groups[g]) for g in labels],median_absolute_difference=float(np.median(np.abs(diff))),
                file='factorial.tsv',descriptive_only=True,
                note='根据四个完整登记组名提出的双因素解释。按变换后的表达量计算 (AB − B) − (A − 对照)，逐条删除得到敏感性范围。未核实随机化和独立性，不推断协同作用或显著性。')


def analyze(blind, records, out, config):
    """Join by exact anonymous key only. No identity claims or hypothesis tests."""
    out, blind = Path(out), Path(blind)
    out.mkdir(parents=True, exist_ok=True)
    if config["inference"] != "descriptive_only":
        raise ValueError("该版本仅支持描述统计。")
    all_ids, genes = _read(blind / "ids.json"), _read(blind / "genes.json")
    x = np.load(blind / "normalized.npy", allow_pickle=False)
    if x.shape != (len(genes), len(all_ids)) or len(set(all_ids)) != len(all_ids):
        raise ValueError("盲计算样本或基因索引不一致。")
    dist = _rows(blind / "distance.tsv")
    if [r["id"] for r in dist] != all_ids:
        raise ValueError("距离矩阵与盲计算匿名索引不一致。")
    d = np.array([[float(r[sid]) for sid in all_ids] for r in dist])
    duplicated = {r["id"] for r in _rows(blind / "qc.tsv") if r["duplicate_of"]}
    by_id = defaultdict(list)
    for record in records:
        if record.get("id"):
            by_id[record["id"]].append(record)
    rows, selected, excluded = [], [], []
    for i, sid in enumerate(all_ids):
        candidates = by_id.get(sid, [])
        if len(candidates) != 1 or candidates[0].get("status") != "matched":
            why = ("missing" if not candidates else "nonunique" if len(candidates) != 1
                   else candidates[0].get("status", "unmatched"))
            excluded.append([sid, why])
            continue
        source = candidates[0]
        row = {k: str(source[k]).strip() if source.get(k) is not None else ""
               for k in [*FACTORS, "unit", "source", "sample", "accession"]}
        row["id"] = sid
        rows.append(row)
        selected.append(i)
    ids = [r["id"] for r in rows]
    _table(out / "design.tsv", ["id","sample","accession",*FACTORS,"unit","source"], rows)
    _tsv(out / "excluded.tsv", ["id", "reason"], excluded)
    warnings = ["全部对比均为观测均值差（右减左），删除范围不代表置信区间。身份混杂尚无法验证。"]
    if excluded:
        warnings.append(f"{len(excluded)} 个有效表达样本没有唯一匹配，未进入设计分析。")
    if not any(r["batch"] for r in rows):
        warnings.append("未提供批次，无法评估批次与分组的关系。")
    if not rows or not all(r["unit"] for r in rows):
        warnings.append("独立实验单元信息不足，不能把所有记录视为独立培养。")
    if duplicated.intersection(ids):
        warnings.append("存在完整观测值相同的记录，需核查重复测量。")
    x, d = x[:, selected], d[np.ix_(selected, selected)]
    summary = _factor_analysis(rows, ids, x, d, out, config, warnings)
    if not excluded and not duplicated.intersection(ids) and len(records)==len(rows):
        factorial=_factorial(rows,x,genes,out)
        if factorial:summary['factorial']=factorial
    _pair_tables(rows, ids, d, out)
    (out / "effects").mkdir(exist_ok=True)
    matrices = []
    contrasts = [_contrast(spec, idx, rows, x, genes, d, duplicated, out, config, matrices)
                 for idx, spec in enumerate(_contrast_specs(rows), 1)]
    _tsv(out / "contrast_matrices.tsv", ["contrast", "id", "terms", "values"], matrices)
    _table(out / "contrasts.tsv",
           [k for k in contrasts[0] if k != "top"] if contrasts else ["id","factor","stratum"],
           contrasts)
    if not contrasts:
        warnings.append("缺少有两侧记录的可比水平，未计算分层表达差异。")
    summary.update(n_matched=len(rows), contrasts=contrasts, warnings=warnings,
                   status="ok" if contrasts else "insufficient",
                   transform=_read(blind / "filtering.json")["transform"])
    _json(out / "analysis.json", summary)
    return summary
