"""Pairwise mouse SNP concordance. No metadata, network, identity calls or external panels."""
from __future__ import annotations

import csv
import gzip
import itertools
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np


def _position(label):
    match = re.fullmatch(r"(?:chr)?([0-9]+|[XYM]|MT):([1-9][0-9]{0,10})(?::([ACGT]):([ACGT]))?", label, re.I)
    if match:
        chrom, pos, ref, alt = match.groups()
        if ref and ref.upper() == alt.upper():
            raise ValueError("REF 与 ALT 必须不同")
        chrom = int(chrom) if chrom.isdigit() else -1
        return (chrom, int(pos)), chrom if 1 <= chrom <= 19 else -1
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]{0,95}", label):
        raise ValueError("位点需为 chrom:pos[:REF:ALT] 或简单标记 ID")
    return label, 0


def _call(ref, alt, config, strict=False):
    prefix = "strict_" if strict else ""
    depth = ref + alt
    if depth < config[prefix + "depth_min"]:
        return -1
    minor = min(ref, alt) / depth
    if minor <= config[prefix + "homozygous_minor_max"]:
        return 2 if alt > ref else 0
    if minor >= config[prefix + "heterozygous_minor_min"]:
        return 1
    return -1


def _read(path, config):
    calls, strict, depth, labels, chroms, seen = [], [], [], [], [], set()
    mode, excluded = None, 0
    with (gzip.open if path.suffix.lower() == ".gz" else open)(path, "rt", encoding="utf-8-sig", newline="") as handle:
        first = handle.readline(65536)
        delim = "\t" if "\t" in first else ","
        header = next(csv.reader([first], delimiter=delim), [])
        if not header or header[0] != "variant":
            raise ValueError("遗传表首列需要命名为 variant")
        names = header[1:]
        if not 2 <= len(names) <= config["max_samples"] or len(set(names)) != len(names):
            raise ValueError("匿名样本列应唯一且数量在预设范围内")
        if not all(re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.-]{0,95}", name) for name in names):
            raise ValueError("匿名样本列仅允许简短的字母、数字、下划线、点和连字符")
        for n, row in enumerate(csv.reader(handle, delimiter=delim), 1):
            if n > config["max_variants"] or n * len(names) > config["max_cells"]:
                raise ValueError("遗传表超过容量限制")
            if len(row) != len(header):
                raise ValueError(f"遗传表第 {n + 1} 行列数异常")
            key, chrom = _position(row[0])
            if key in seen:
                raise ValueError(f"遗传表第 {n + 1} 行位点重复")
            seen.add(key)
            if chrom < 0:
                excluded += 1
                continue
            labels.append(row[0])
            chroms.append(chrom)
            parsed = []
            for value in row[1:]:
                if value in ("", ".", "NA", "./.", ".|."):
                    parsed.append((-1, -1, -1))
                    continue
                encoding = "counts" if ":" in value else "genotype"
                if mode is not None and mode != encoding:
                    raise ValueError("不允许混合等位计数与基因型")
                mode = encoding
                if mode == "counts" and re.fullmatch(r"[0-9]{1,9}:[0-9]{1,9}", value):
                    r, a = map(int, value.split(":"))
                    parsed.append((_call(r, a, config), _call(r, a, config, True), r + a))
                elif mode == "genotype" and value in ("0", "1", "2"):
                    parsed.append((int(value), int(value), -1))
                else:
                    raise ValueError(f"遗传表第 {n + 1} 行剂量或计数非法")
            primary, sensitivity, depths = zip(*parsed)
            calls.append(primary)
            strict.append(sensitivity)
            depth.append(depths)
    if not seen:
        raise ValueError("遗传观测表没有位点行")
    gt = np.array(calls, dtype=np.int8).reshape(-1, len(names))
    alt = np.array(strict, dtype=np.int8).reshape(gt.shape)
    dp = np.array(depth, dtype=np.int32).reshape(gt.shape)
    if mode == "genotype":
        alt[(gt >= 0).mean(axis=1) < config["strict_cohort_call_fraction"], :] = -1
    return names, labels, np.array(chroms, dtype=int), gt, alt, dp, mode or "missing", excluded


def _write(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _mean(depths):
    valid = depths[depths >= 0]
    return float(valid.mean()) if valid.size else None


def _metrics(a, b):
    mask = (a >= 0) & (b >= 0)
    delta = np.abs(a[mask] - b[mask])
    common = int(delta.size)
    count_equal = int((delta == 0).sum())
    return mask, dict(shared=common, equal=count_equal, opposite_homozygotes=int((delta == 2).sum()),
                      concordance=count_equal / common if common else None,
                      distance=float(delta.mean() / 2) if common else None)


def _pair(i, j, names, gt, alt, depths, chroms, variable, config, sensitivity):
    a, b = gt[:, i], gt[:, j]
    mask, primary = _metrics(a, b)
    _, strict = _metrics(alt[:, i], alt[:, j])
    both = primary["shared"]
    union = int(((a >= 0) | (b >= 0)).sum())
    overlap = both / union if union else 0.0
    by_chr = np.bincount(chroms[mask], minlength=20)
    matches = np.bincount(chroms[mask & (a == b)], minlength=20)
    known = int((by_chr[1:] > 0).sum())
    max_fraction = float(by_chr[1:].max() / both) if both else None
    polymorphic = int((mask & variable).sum())
    loo = []
    for chrom in range(1, 20):
        if not by_chr[chrom]:
            continue
        remain = both - int(by_chr[chrom])
        score = (primary["equal"] - int(matches[chrom])) / remain if remain else None
        sensitivity.append([names[i], names[j], chrom, int(by_chr[chrom]), remain, score])
        if score is not None:
            loo.append(score)
    scores = [v for v in [primary["concordance"], strict["concordance"], *loo] if v is not None]
    shift = max(abs(v - scores[0]) for v in scores) if scores else None
    reasons = []
    if both < config["min_shared"]:
        reasons.append("共同有效位点不足")
    if strict["shared"] < config["min_strict_shared"]:
        reasons.append("加严后共同位点不足")
    if overlap < config["min_overlap"]:
        reasons.append("可调用位点重合率低")
    if by_chr[0]:
        reasons.append("含未定位的共同位点")
    if known < config["min_autosomes"]:
        reasons.append("常染色体覆盖不足")
    if max_fraction is not None and max_fraction > config["max_autosome_fraction"]:
        reasons.append("位点集中于单条染色体")
    if polymorphic < config["min_shared_polymorphic"]:
        reasons.append("共同位点中队列可变位点不足")
    if shift is not None and shift > config["max_stability_delta"]:
        reasons.append("敏感性分析波动过大")
    status = "abstain"
    if not reasons:
        if min(scores) >= config["close_concordance_min"]:
            status = "close"
        elif (max(scores) <= config["divergent_concordance_max"]
              and primary["opposite_homozygotes"] >= config["min_opposite_homozygotes"]):
            status = "divergent"
        else:
            reasons.append("处于不确定区间或不同视图不支持同一趋势")
    return dict(sample_a=names[i], sample_b=names[j], **primary, union=union, overlap=overlap,
                autosomes=known, max_autosome_fraction=max_fraction, shared_polymorphic=polymorphic,
                mean_depth_a=_mean(depths[mask, i]), mean_depth_b=_mean(depths[mask, j]),
                strict_shared=strict["shared"], strict_concordance=strict["concordance"],
                strict_distance=strict["distance"], leave_one_min=min(loo, default=None),
                leave_one_max=max(loo, default=None), max_delta=shift,
                status=status, reason="、".join(reasons))


def compute(path: Path, out: Path, config: dict) -> dict:
    """One anonymized wide matrix. Return JSON-safe counts; evidence tables use the same IDs."""
    path, out = Path(path), Path(out)
    if config.get("schema") != "mouse-pairwise-exploratory-v1":
        raise ValueError("遗传参数版本不匹配")
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("遗传分析输出目录须为空")
    names, labels, chroms, gt, alt, depths, mode, excluded = _read(path, config)
    out.mkdir(parents=True, exist_ok=True)
    valid = gt >= 0
    variable = np.where(valid, gt, 3).min(axis=1) < gt.max(axis=1)
    for name, values in (("observations", gt), ("strict_observations", alt), ("depth", depths)):
        if name == "depth" and mode != "counts":
            continue
        _write(out / f"{name}.tsv", ["variant", *names],
               ([label, *("." if cell < 0 else int(cell) for cell in row)]
                for label, row in zip(labels, values)))
    coverage = []
    for i, name in enumerate(names):
        seen = int(valid[:, i].sum())
        coverage.append([name, len(labels), seen, len(labels) - seen,
                         seen / len(labels) if labels else None, int((alt[:, i] >= 0).sum()),
                         int((gt[:, i] == 1).sum()), _mean(depths[valid[:, i], i]),
                         int(((depths[:, i] >= 0) & (depths[:, i] < config["depth_min"])).sum()),
                         int(((depths[:, i] >= config["depth_min"]) & ~valid[:, i]).sum())])
    _write(out / "coverage.tsv", ["sample", "variants", "callable", "missing", "call_fraction",
                                  "strict_callable", "heterozygous", "mean_callable_depth",
                                  "low_depth", "ambiguous_ratio"], coverage)
    pairs, sensitivity = [], []
    matrix = [[None] * len(names) for _ in names]
    for i in range(len(names)):
        if valid[:, i].any():
            matrix[i][i] = 0.0
    for i, j in itertools.combinations(range(len(names)), 2):
        row = _pair(i, j, names, gt, alt, depths, chroms, variable, config, sensitivity)
        pairs.append(row)
        matrix[i][j] = matrix[j][i] = row["distance"]
    _write(out / "pairs.tsv", pairs[0].keys(), (r.values() for r in pairs))
    _write(out / "distance.tsv", ["sample", *names], ([name, *row] for name, row in zip(names, matrix)))
    _write(out / "leave_chromosome_out.tsv",
           ["sample_a", "sample_b", "left_out", "removed", "remaining", "concordance"], sensitivity)
    counts = Counter(p["status"] for p in pairs)
    comparable = len(pairs) - counts["abstain"]
    limitations = [
        "阈值未经独立校准。高一致和差异仅指当前可评估位点，无法识别品系、细胞系或污染。",
        "位点可能连锁，且缺失会影响成对比较。样本对并非独立重复，距离只作描述。",
        "要求用户保证物种、组装版本和等位方向一致。未执行跨组装或链方向转换。",
        "混样、拷贝数改变和错误比对仍可影响结果。"
    ]
    if mode == "counts":
        limitations.append("计数模式下，RNA 表达依赖的覆盖、等位偏倚和编辑可能扭曲近似基因型。")
    elif mode == "genotype":
        limitations.append("硬调用输入不含原始测序深度，加严分析按队列完整率筛选，不反推覆盖。")
    else:
        limitations.append("无可用观测，缺失未转成参考型。")
    reasons = Counter(reason for p in pairs for reason in p["reason"].split("、") if reason)
    summary = dict(status="exploratory" if comparable else "abstain", identity="unknown",
                   mode=mode, samples=len(names), variants=len(labels), excluded_non_autosomal=excluded,
                   polymorphic=int(variable.sum()), callable=int(valid.sum()), pairs=len(pairs),
                   comparable=comparable, close=counts["close"], divergent=counts["divergent"],
                   abstained=counts["abstain"], reasons=dict(reasons),
                   min_shared=min(p["shared"] for p in pairs), max_shared=max(p["shared"] for p in pairs),
                   limitations=limitations)
    for filename, data in (("summary.json", summary), ("parameters.json", config)):
        (out / filename).write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                                    encoding="utf-8")
    return summary

