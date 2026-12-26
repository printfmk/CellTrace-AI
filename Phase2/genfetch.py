"""Separate acquisition step for public MGP v5 data. Never imported by genetics.py."""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import io
import json
import re
import struct
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from itertools import groupby
from pathlib import Path
from urllib.parse import urlsplit


ROOT = Path(__file__).resolve().parent
PLAN = ROOT / "reference/genetics/plan.json"
CACHE = ROOT / "dev/genetics"
INPUT = ROOT / "inputs/genetics"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def save_json(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def download(url, name, limit, region, online):
    """Read only the pre-registered public endpoints, with no redirects or uploads."""
    u = urlsplit(url)
    if (u.scheme != "https" or u.netloc not in ("ftp.ebi.ac.uk", "hgdownload.soe.ucsc.edu")
            or u.query or u.fragment or not u.path.endswith((".vcf.gz", ".vcf.gz.tbi"))):
        raise ValueError("只接受计划中的正式 HTTPS 镜像")
    cache = CACHE / name
    record = CACHE / (name + ".json")
    expected = dict(url=url, region=region)
    if cache.exists() and record.exists() and cache.stat().st_size <= limit:
        info = json.loads(record.read_text("utf-8"))
        data = cache.read_bytes()
        if expected.items() <= info.items() and data and info["sha256"] == digest(data):
            return data, info
    if not online:
        raise ValueError("本地缓存未命中或校验失败，请显式加 --online 联网获取")
    cmd = ["curl.exe" if sys.platform == "win32" else "curl", "-q",
           "--fail", "--silent", "--show-error", "--connect-timeout", "20",
           "--max-time", "80", "--max-filesize", str(limit), "--dump-header", "-"]
    if region:
        cmd += ["--range", region]
    res = subprocess.run(cmd + [url], capture_output=True, timeout=90)
    if res.returncode:
        raise ValueError(res.stderr.decode(errors="replace").strip()[:500])
    head, _, data = res.stdout.partition(b"\r\n\r\n")
    while data.startswith(b"HTTP/"):
        head, _, data = data.partition(b"\r\n\r\n")
    headers = head.decode("latin-1")
    if region:
        match = re.search(r"Content-Range: bytes ([0-9]+-[0-9]+)/([0-9]+)", headers, re.I)
        if (" 206" not in headers.splitlines()[0] or not match or match[1] != region
                or len(data) != limit):
            raise ValueError("响应范围或字节数与所请求范围不符")
    if ((not region or region.startswith("0-")) and not data.startswith(b"\x1f\x8b")) or len(data) > limit:
        raise ValueError("传输大小或 gzip 格式异常")
    cache.write_bytes(data)
    info = dict(**expected, bytes=len(data), sha256=digest(data),
                time=datetime.now(timezone.utc).isoformat(), response=headers.splitlines())
    save_json(record, info)
    return data, info


def regions(index, plan):
    """Tabix linear index points to the first overlapping record per 16 kb bin."""
    raw = gzip.decompress(index)
    if raw[:4] != b"TBI\x01":
        raise ValueError("Tabix 索引头错误")
    nref, kind, seq, beg, end, meta, skip, length = struct.unpack_from("<8i", raw, 4)
    names = raw[36:36 + length].rstrip(b"\0").decode().split("\0")
    if nref != len(names) or kind != 2 or (seq, beg) != (1, 2):
        raise ValueError("预期与 VCF 相符的 Tabix 索引")
    pos, offsets = 36 + length, {}
    for name in names:
        nbin, = struct.unpack_from("<i", raw, pos)
        pos += 4
        for _ in range(nbin):
            _, chunks = struct.unpack_from("<Ii", raw, pos)
            pos += 8 + 16 * chunks
        n, = struct.unpack_from("<i", raw, pos)
        pos += 4
        linear = struct.unpack_from(f"<{n}Q", raw, pos)
        pos += 8 * n
        first, last = ((plan["start_bp"] - 1) >> 14) - 1, ((plan["end_bp"] - 1) >> 14) + 2
        if 0 <= first < last < n and 0 < linear[first] < linear[last]:
            offsets[name.removeprefix("chr")] = (
                linear[first] >> 16, (linear[last] >> 16) + 65535)
    return offsets


def inflate(data):
    """Validate each full BGZF block and omit only the trailing partial block."""
    blocks = []
    offset = 0
    while len(data) - offset >= 18:
        if data[offset:offset + 4] != b"\x1f\x8b\x08\x04" or data[offset + 12:offset + 14] != b"BC":
            raise ValueError("BGZF 偏移量错误")
        size = struct.unpack_from("<H", data, offset + 16)[0] + 1
        if offset + size > len(data):
            break
        if size < 26:
            raise ValueError("损坏的 BGZF 块")
        blocks.append(gzip.decompress(data[offset:offset + size]))
        offset += size
    return b"".join(blocks).decode("ascii").splitlines()


def extract(data, chrom, samples, plan):
    rows = [line.split("\t") for line in inflate(data)[1:-1] if line.split("\t", 1)[0].removeprefix("chr") == str(chrom)]
    start, end = plan["start_bp"], plan["end_bp"]
    if not rows or int(rows[0][1]) >= start or int(rows[-1][1]) <= end:
        raise ValueError("所取字节未覆盖完整窗口")
    info, used, outputs = Counter(), set(), []
    for bp, group in groupby(rows, lambda cells: int(cells[1])):
        if not start <= bp <= end:
            continue
        batch = list(group)
        info["records"] += len(batch)
        if len(batch) != 1:
            info["duplicate_position"] += len(batch)
            continue
        row = batch[0]
        ref, alt = row[3:5]
        if not re.fullmatch("[ACGT]", ref) or not re.fullmatch("[ACGT]", alt) or ref == alt:
            info["not_biallelic_snp"] += 1
            continue
        if row[6] not in ("PASS", "."):
            info["filter"] += 1
            continue
        index = (bp - start) // plan["bin_bp"]
        if index in used:
            info["bin_already_used"] += 1
            continue
        if len(row) != 9 + len(samples):
            raise ValueError("VCF 样本数不一致")
        fmt = row[8].split(":")
        if not {"GT", "DP", "FI"}.issubset(fmt):
            raise ValueError("VCF FORMAT 不含 GT、DP 或 FI")
        gt, dp, fi = (fmt.index(k) for k in ("GT", "DP", "FI"))
        calls, depths = [], []
        for cell in row[9:]:
            values = cell.split(":")
            if (len(values) > max(gt, dp, fi) and values[fi] == "1"
                    and values[dp].isdigit() and int(values[dp]) >= 8
                    and re.fullmatch(r"[01][/|][01]", values[gt])):
                calls.append(str(values[gt].count("1")))
                depths.append(values[dp])
            else:
                calls.append(".")
                depths.append(".")
        if calls.count(".") * 5 > len(samples):
            info["low_call_rate"] += 1
            continue
        used.add(index)
        outputs.append((f"{chrom}:{bp}:{ref}:{alt}", calls, depths, "\t".join(row)))
        info["retained"] += 1
    return outputs, info


def pieces(url, name, start, size, online):
    """Assemble byte-identical contiguous ranges with a checksum for each part."""
    block = 131072
    def take(a):
        limit = min(start + size - a, block)
        return download(url, name + "." + str(a), limit, f"{a}-{a + limit - 1}", online)
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        contents = list(pool.map(take, range(start, start + size, block)))
    data = b"".join(x for x, _ in contents)
    if len(data) != size or not data.startswith(b"\x1f\x8b"):
        raise ValueError("连续分块合并失败")
    return data, dict(url=url, bytes=len(data), sha256=digest(data), chunks=[v for _, v in contents])


def byte_windows(url, manifest, samples, lines, online):
    """Bounded alternative when the remote Tabix index cannot be completed."""
    path = PLAN.with_name("ranges.json")
    plan = json.loads(path.read_text("utf-8"))
    manifest.update(ranges_sha256=digest(path.read_bytes()), fixed_byte_sample=True)
    size, slices, total = plan["size"], plan["slices"], plan["total_source_bytes"]
    if slices * size > 3 << 20:
        raise ValueError("抽样预算过大")

    def fetch(i):
        a = total * (2 * i + 1) // (2 * slices)
        item = dict(window=i, region=f"{a}-{a + size - 1}")
        try:
            data, item["download"] = download(url, f"byte-{i}.bin", size, item["region"], online)
            if not any(h.lower().endswith("/" + str(total)) for h in item["download"]["response"]):
                raise ValueError("来源数据长度改变")
            head = data.find(b"\x1f\x8b\x08\x04")
            if head < 0:
                raise ValueError("区段无完整 BGZF 块")
            data = data[head:]
            records = [line.split("\t", 2) for line in inflate(data)[1:-1]]
            if not records or len({r[0] for r in records}) != 1:
                raise ValueError("空区段或跨染色体")
            chrom = records[0][0].removeprefix("chr")
            if not chrom.isdigit() or not 1 <= int(chrom) <= 19:
                raise ValueError("不属于常染色体")
            item.update(chrom=int(chrom), start=int(records[0][1]) + 1, end=int(records[-1][1]) - 1)
            result, item["qc"] = extract(data, chrom, samples, dict(
                start_bp=item["start"], end_bp=item["end"], bin_bp=1))
            print(i, chrom, len(result), flush=True)
            return item, result
        except (ValueError, OSError, subprocess.SubprocessError) as err:
            item.update(error=str(err))
            print(i, err, flush=True)
            return item, []

    result = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for item, rows in pool.map(fetch, range(slices)):
            manifest["windows"].append(item)
            result.extend(rows)
    if not result:
        save_json(CACHE / "ranges-failure.json", manifest)
        raise SystemExit("无完整的合格区段")
    save_rows(manifest, samples, lines, result, INPUT)


def main(online=False, mirror=0, compact=False, fragment=False, ranges=False):
    plan = json.loads(PLAN.read_text("utf-8"))
    url = plan["candidates"][mirror]["url"]
    CACHE.mkdir(parents=True, exist_ok=True)
    INPUT.mkdir(parents=True, exist_ok=True)
    manifest = dict(plan_sha256=digest(PLAN.read_bytes()), assembly="GRCm38",
                    organism="laboratory mouse strains", source=url, windows=[])
    if compact or fragment:
        amendment = PLAN.with_name("compact.json")
        plan.update(json.loads(amendment.read_text("utf-8")))
        manifest.update(amendment_sha256=digest(amendment.read_bytes()), compact=True)
    if not fragment and not ranges:
        if compact:
            size_index = plan["ucsc_index_bytes" if mirror else "ebi_index_bytes"]
            index, manifest["index"] = pieces(url + ".tbi", f"{mirror}-index.tbi", 0, size_index, online)
        else:
            index, manifest["index"] = download(url + ".tbi", f"{mirror}-index.tbi", 8 << 20, None, online)
        offsets = regions(index, plan)
    header, manifest["header"] = download(url, f"header_{mirror}.bin", 131072, "0-131071", online)
    lines = [line for line in inflate(header) if line.startswith("#")]
    if not any(line.startswith("##reference=") and "GRCm38" in line for line in lines):
        raise ValueError("文件头中无法确认 GRCm38")
    samples = next(line for line in lines if line.startswith("#CHROM\t")).split("\t")[9:]
    if not samples or len(set(samples)) != len(samples):
        raise ValueError("VCF 样本列缺失或重复")
    if ranges:
        if mirror != 0 or compact or fragment:
            raise ValueError("字节抽样只支持 EBI 固定版本")
        return byte_windows(url, manifest, samples, lines, online)
    if fragment:
        raw = [x.split("\t") for x in inflate(header) if not x.startswith("#")]
        plan.update(start_bp=int(raw[0][1]) + 1, end_bp=int(raw[-2][1]) - 1)
        rows, info = extract(header, 1, samples, plan)
        manifest.update(fragment=True, windows=[dict(chrom=1, start=plan["start_bp"], end=plan["end_bp"], qc=info)])
        save_rows(manifest, samples, lines, rows, INPUT / "fragment")
        return
    print("windows", {k: z - a + 1 for k, (a, z) in offsets.items()}, flush=True)
    total = len(index) + len(header)
    jobs = []
    for chrom in plan["chromosome_order"]:
        a, z = offsets[str(chrom)]
        size = z - a + 1
        if not 0 < size <= plan["per_range_limit"] or total + size > plan["total_limit"]:
            manifest["windows"].append(dict(chrom=chrom, error="超过下载预算"))
            continue
        total += size
        jobs.append((chrom, a, z))
    def fetch(job):
        chrom, a, z = job
        item = dict(chrom=chrom, start=plan["start_bp"], end=plan["end_bp"], region=f"{a}-{z}")
        try:
            if compact:
                data, item["download"] = pieces(url, f"{mirror}-chr{chrom}.bgz", a, z - a + 1, online)
            else:
                data, item["download"] = download(url, f"{mirror}-chr{chrom}.bgz", z - a + 1, item["region"], online)
            rows, item["qc"] = extract(data, chrom, samples, plan)
            print(chrom, "retained", len(rows), flush=True)
            return item, rows
        except (ValueError, OSError, subprocess.SubprocessError) as error:
            item["error"] = str(error)
            print(chrom, str(error), flush=True)
            return item, []
    result = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=1 if compact else 3) as pool:
        for item, rows in pool.map(fetch, jobs):
            manifest["windows"].append(item)
            result.extend(rows)
    if sum("qc" in w for w in manifest["windows"]) < 3:
        save_json(CACHE / f"{mirror}-failure.json", manifest)
        raise SystemExit("完整窗口不足三条常染色体，未形成可用示例")
    save_rows(manifest, samples, lines, result, INPUT)


def save_rows(manifest, samples, lines, result, destination):
    destination.mkdir(parents=True, exist_ok=True)
    manifest.update(samples=len(samples), retained=len(result), output_sha256={})
    artifacts = {}
    for filename, idx in (("mgp_v5.tsv", 1), ("mgp_depth.tsv", 2)):
        with io.StringIO(newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["variant", *samples])
            writer.writerows([r[0], *r[idx]] for r in result)
            artifacts[filename] = handle.getvalue().encode("utf-8")
    artifacts["mgp_retained.vcf.gz"] = gzip.compress(
        ("\n".join(lines + [r[3] for r in result]) + "\n").encode(), mtime=0)
    manifest["output_sha256"] = {k: digest(v) for k, v in artifacts.items()}
    if (destination / "source.json").exists():
        original = json.loads((destination / "source.json").read_text("utf-8"))
        if (original["output_sha256"] != manifest["output_sha256"]
                or any(digest((destination / f).read_bytes()) != expected
                       for f, expected in manifest["output_sha256"].items())):
            raise ValueError("重建内容与已封存的输入不一致，原文件已保留，请在新副本中运行。")
        print("reconstructed inputs matched archived SHA-256", len(result), len(samples))
        return
    for filename, data in artifacts.items():
        with (destination / filename).open("xb") as handle:
            handle.write(data)
    save_json(destination / "source.json", manifest)
    print("retained", len(result), "samples", len(samples), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--online", action="store_true")
    cli.add_argument("--compact", action="store_true")
    cli.add_argument("--fragment", action="store_true")
    cli.add_argument("--ranges", action="store_true")
    cli.add_argument("--mirror", type=int, choices=[0, 1], default=0)
    args = cli.parse_args()
    main(args.online, args.mirror, args.compact, args.fragment, args.ranges)
