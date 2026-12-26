"""Strict OOXML reader for an explicitly bounded sample-level expression block."""
from __future__ import annotations

import gzip
import io
import re
import xml.etree.ElementTree as ET
import zipfile
import zlib
from contextlib import closing, contextmanager
from xml.parsers import expat


_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
_RID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
_SHEET = "xl/worksheets/sheet1.xml"
_CELL = re.compile(r"([A-Z]{1,3})([1-9][0-9]{0,5})")
_MERGE = re.compile(r"([A-Z]{1,3})1:([A-Z]{1,3})1")
_LIMIT = 64 << 20


def _column(label):
    i = 0
    for char in label:
        i = 26 * i + ord(char) - 64
    if i > 512:
        raise ValueError("XLSX 超过 512 列。")
    return i


def _xml(data):
    # Only a small subset of UTF-8 OOXML is supported. No DTD, entities or includes.
    if b"\0" in data or b"<!" in data:
        raise ValueError("XLSX 不支持 DTD、实体声明或非 UTF-8 XML。")
    return ET.fromstring(data.decode("utf-8-sig"))


def _check(book, budget):
    entries = book.infolist()
    names = {e.filename.casefold() for e in entries}
    if (len(entries) > 128 or len(names) != len(entries) or
            sum(e.file_size for e in entries) > min(budget, 96 << 20)):
        raise ValueError("XLSX 部件过多、重名或解压大小超限。")
    for e in entries:
        name = e.filename.casefold()
        if (e.file_size > _LIMIT or e.flag_bits & 1 or e.compress_type not in (0, 8)
                or "\\" in name or ":" in name or name.startswith("/") or ".." in name.split("/")
                or any(token in name for token in ("vbaproject", "macrosheet", "externallink", "activex"))
                or re.fullmatch("xl/worksheets/[^/]+[.]xml", name) and name != _SHEET):
            raise ValueError("XLSX 含不支持的部件、多个工作表或超出限制。")
    def small(name):
        if book.getinfo(name).file_size > 1 << 20:
            raise ValueError("XLSX 工作簿元数据超限。")
        return _xml(book.read(name))
    sheets = small("xl/workbook.xml").findall(_NS + "sheets/" + _NS + "sheet")
    if len(sheets) != 1 or sheets[0].get("state", "visible") != "visible":
        raise ValueError("XLSX 必须只有一个可见工作表。")
    target = []
    for name in book.namelist():
        if not name.endswith(".rels"):
            continue
        for rel in small(name):
            if rel.get("TargetMode", "Internal") != "Internal":
                raise ValueError("XLSX 不允许外部链接。")
            if name == "xl/_rels/workbook.xml.rels" and rel.get("Type", "").endswith("/worksheet"):
                target.append((rel.get("Id"), rel.get("Target")))
    if (len(target) != 1 or not target[0][0] or target[0][0] != sheets[0].get(_RID)
            or target[0][1] not in ("worksheets/sheet1.xml", "/" + _SHEET)):
        raise ValueError("XLSX 工作表引用无法唯一核对。")


def _merges(book):
    """Find actual merged spans before reading any data cells. No character callback."""
    spans, used, stack = {}, set(), []

    def reject(*args):
        raise ValueError("XLSX 禁止公式、外部实体或 DTD。")

    def start(tag, attrs):
        if len(stack) >= 32:
            raise ValueError("XLSX XML 嵌套过深。")
        stack.append("{" + tag)
        if tag.rsplit("}", 1)[-1] == "f":
            reject()
        if stack[-1] == _NS + "mergeCell":
            hit = _MERGE.fullmatch(attrs.get("ref", ""))
            if not hit or stack[:-1] != [_NS + "worksheet", _NS + "mergeCells"]:
                raise ValueError("XLSX 只允许首行合并的量纲表头。")
            left, right = map(_column, hit.groups())
            span = set(range(left, right + 1))
            if left < 2 or right <= left or used & span:
                raise ValueError("XLSX 表头区间重叠或无效。")
            spans[left] = (right, attrs["ref"])
            used.update(span)
    parser = expat.ParserCreate(encoding="UTF-8", namespace_separator="}")
    parser.StartElementHandler = start
    parser.EndElementHandler = lambda tag: stack.pop()
    parser.StartDoctypeDeclHandler = parser.ExternalEntityRefHandler = reject
    with book.open(_SHEET) as fp:
        parser.ParseFile(fp)
    return spans


def _records(book, key, root, name):
    """Yield one row or shared string at a time and release completed XML nodes."""
    parser = ET.XMLPullParser(events=("start", "end"))
    parent, depth, tail, capture, size = None, 0, b"", None, 0
    container = _NS + ("sst" if name == "si" else "sheetData")
    level = 2 if name == "si" else 3
    saw_container = False
    with book.open(key) as fp:
        while chunk := fp.read(64 << 10):
            if b"\0" in chunk or b"<!" in tail + chunk:
                raise ValueError("XLSX 仅支持无 DTD 或实体声明的 UTF-8 XML。")
            tail = chunk[-1:]
            parser.feed(chunk)
            for event, node in parser.read_events():
                if event == "start":
                    depth += 1
                    if depth > 32 or depth == 1 and node.tag != _NS + root:
                        raise ValueError("XLSX XML 结构或嵌套深度异常。")
                    if node.tag == container:
                        if depth != level - 1 or saw_container:
                            raise ValueError("XLSX 表格或共享字符串容器重复或嵌套异常。")
                        saw_container = True
                        parent = node
                    if node.tag == _NS + name:
                        if parent is None or depth != level or capture:
                            raise ValueError("XLSX 单元格或行嵌套异常。")
                        capture, size = depth, 0
                    size += 1
                    if size > 4096:
                        raise ValueError("XLSX 单行或元数据节点过多。")
                else:
                    if depth == capture:
                        yield node
                        capture = None
                        parent.clear()
                    if node is parent:
                        parent = None
                    if capture is None:
                        node.clear()
                    depth -= 1
    parser.close()


def _text(item):
    value = "".join(x.text or "" for x in item.iter(_NS + "t")).strip()
    if len(value) > 1024 or any(ord(c) < 32 for c in value):
        raise ValueError("XLSX 字符串过长或含控制字符。")
    return value


def _value(node, strings):
    kind = node.get("t", "n")
    if len(node.findall(_NS + "v")) > 1:
        raise ValueError("XLSX 单元格值重复。")
    raw = node.findtext(_NS + "v", "")
    if kind == "s" and re.fullmatch("[0-9]{1,7}", raw) and int(raw) < len(strings):
        return strings[int(raw)]
    if kind == "inlineStr":
        return _text(node)
    if kind == "n" and len(raw) <= 128:
        return raw
    raise ValueError("XLSX 单元格类型或共享字符串索引错误。")


def _rows(book, info, is_stat):
    spans = _merges(book)
    strings = []
    if "xl/sharedStrings.xml" in book.namelist():
        for item in _records(book, "xl/sharedStrings.xml", "sst", "si"):
            if len(strings) >= 500_000:
                raise ValueError("XLSX 共享字符串数超限。")
            strings.append(_text(item))
    selected = None
    for n, row in enumerate(_records(book, _SHEET, "worksheet", "row"), 1):
        if n > 250_002 or row.get("r") != str(n):
            raise ValueError("XLSX 行号不连续或超过 25 万个基因。")
        fields, last = {}, 0
        for cell in row.findall(_NS + "c"):
            ref = _CELL.fullmatch(cell.get("r", ""))
            if not ref or int(ref[2]) != n or _column(ref[1]) <= last:
                raise ValueError("XLSX 单元格坐标错位、乱序或重复。")
            last = _column(ref[1])
            # Outside the authenticated expression span, inspect coordinates only.
            if n <= 2 or last == 1 or last in selected:
                fields[last] = _value(cell, strings)
        if n == 1:
            blocks = [i for i, v in fields.items() if v.casefold() == "logcpm"]
            if len(blocks) != 1 or blocks[0] not in spans:
                raise ValueError("XLSX 缺少可核对的独立 logCPM 样本表达区块，拒绝导入差异表。")
            left = blocks[0]
            right, ref = spans[left]
            selected = range(left, right + 1)
            if any(fields.get(i) for i in selected[1:]) or len(selected) > 256:
                raise ValueError("XLSX 表达区块含其他标题或过宽。")
            info.update(expression_span=ref, expression_columns=list(selected),
                        has_deseq2=any(v.casefold() == "deseq2" for v in fields.values()))
        elif n == 2:
            names = [fields.get(i, "") for i in selected]
            if (fields.get(1, "").lower() != "gene_id" or len(set(names)) != len(names)
                    or any(not x or is_stat(x) or re.search(
                        r"(?i)(?:^|[ _.-])(?:mean|median|avg|average|sd|sem)(?:$|[ _.-])", x)
                           for x in names)):
                raise ValueError("XLSX 需要 gene_id 和独立样本列，不能含统计量、空列名或重复列名。")
            info["ignored_columns"] = [
                dict(column=i, header=v, reason="非样本表达区块")
                for i, v in fields.items() if i != 1 and i not in selected]
            yield ["gene_id", *names]
        else:
            info["raw_gene_rows"] += 1
            if not fields.get(1):
                raise ValueError(f"XLSX 第 {n} 行缺少基因标识。")
            values = [fields.get(i, "") for i in selected]
            if not any(values):
                info["empty_expression_rows"] += 1
                continue
            yield [fields[1], *values]


@contextmanager
def expression_rows(path, max_file, max_text, is_stat):
    if not path.is_file() or not 0 < path.stat().st_size <= min(_LIMIT, max_file):
        raise ValueError("XLSX 为空或超过 64 MiB。")
    info = dict(matrix_format="xlsx", measurement="logCPM", metadata_unit="log",
                raw_gene_rows=0, empty_expression_rows=0)
    try:
        src = path
        if path.suffix.casefold() == ".gz":
            with gzip.open(path, "rb") as f:
                raw = f.read(min(_LIMIT, max_file) + 1)
            if len(raw) > min(_LIMIT, max_file):
                raise ValueError("XLSX 的 gzip 解压大小超限。")
            src = io.BytesIO(raw)
        with zipfile.ZipFile(src) as book, closing(_rows(book, info, is_stat)) as rows:
            _check(book, max_text)
            yield rows, info
    except (LookupError, OSError, EOFError, ET.ParseError, expat.ExpatError, zipfile.BadZipFile,
            UnicodeError, NotImplementedError, zlib.error) as exc:
        raise ValueError("XLSX 文件缺损、部件缺失或 XML 格式不合规。") from exc
