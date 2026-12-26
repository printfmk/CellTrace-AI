"""Offline acceptance checks for GEO titles and isolated XLSX expression columns."""
from __future__ import annotations

import gzip
import io
import json
import re
import tarfile
import tempfile
import unittest
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path
from unittest.mock import patch

import numpy as np
import geo
import ingest


_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
_REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
_BOOK = (f'<workbook xmlns="{_NS}" xmlns:r="{_REL}"><sheets>'
         '<sheet name="Example" sheetId="1" r:id="rId1"/></sheets></workbook>')
_RELS = ('<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
         f'<Relationship Id="rId1" Type="{_REL}/worksheet" Target="worksheets/sheet1.xml"/>'
         '</Relationships>')
_STRINGS = f'<sst xmlns="{_NS}"><si><t>logCPM</t></si><si><t>gene_id</t></si></sst>'
_XML = f'''<worksheet xmlns="{_NS}"><sheetData>
<row r="1"><c r="B1" t="s"><v>0</v></c><c r="D1" t="inlineStr"><is><t>DESeq2</t></is></c></row>
<row r="2"><c r="A2" t="s"><v>1</v></c><c r="B2" t="inlineStr"><is><t>TreatedB</t></is></c>
<c r="C2" t="inlineStr"><is><t>TreatedA</t></is></c>
<c r="D2" t="inlineStr"><is><t>logFC</t></is></c><c r="E2" t="inlineStr"><is><t>padj</t></is></c></row>
<row r="3"><c r="A3" t="inlineStr"><is><t>g1</t></is></c><c r="B3"><v>-1.5</v></c>
<c r="C3"><v>0</v></c><c r="D3" t="e"><v>Never a sample value</v></c></row>
<row r="4"><c r="A4" t="inlineStr"><is><t>g2</t></is></c><c r="C4"/><c r="E4"><v>123</v></c></row>
<row r="5"><c r="A5" t="inlineStr"><is><t>g3</t></is></c><c r="C5"><v>7.1</v></c></row>
<row r="6"><c r="A6" t="inlineStr"><is><t>g4</t></is></c><c r="B6"><v>2.6</v></c><c r="C6"><v>-3.1</v></c></row>
</sheetData><mergeCells><mergeCell ref="B1:C1"/><mergeCell ref="D1:E1"/></mergeCells></worksheet>'''


def _book(sheet=_XML, strings=_STRINGS, workbook=_BOOK, rels=_RELS, extra=None):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("xl/workbook.xml", workbook)
        z.writestr("xl/_rels/workbook.xml.rels", rels)
        z.writestr("xl/sharedStrings.xml", strings)
        z.writestr("xl/worksheets/sheet1.xml", sheet)
        for key in extra or ():
            z.writestr(key, "unused")
    return buf.getvalue()


class BulkFormats(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.matrix = self.root / "test.xlsx"
        self.matrix.write_bytes(_book())
        self.meta = self.root / "samples.txt"
        self.meta.write_text('!Sample_title\t"Treatment rep1"\t"Treatment rep2"\n'
                             '!Sample_geo_accession\t"GSM10"\t"GSM20"\n'
                             '!Sample_description\t"Treated 1"\t"Treated 2"\n'
                             '!Sample_characteristics_ch1\t"cell line: X9/GFP"\t"cell line: X9/GFP"\n',
                             encoding="utf8")

    def test_isolate_logcpm_and_keep_unresolved_codes_out_of_design(self):
        result = ingest.load(self.matrix, self.meta)
        self.assertEqual(result["samples"], ["TreatedB", "TreatedA"])
        self.assertEqual(result["genes"], ["g1", "g3", "g4"])
        np.testing.assert_array_equal(result["X"], [[-1.5, 0], [np.nan, 7.1], [2.6, -3.1]])
        qc = result["qc"]
        self.assertEqual((qc["metadata_unit"], qc["measurement"]), ("log", "logCPM"))
        self.assertEqual((qc["raw_gene_rows"], qc["empty_expression_rows"]), (4, 1))
        self.assertEqual(qc["match_counts"], {"ambiguous": 2})
        self.assertEqual(qc["provisional"], 0)
        self.assertEqual([i["column"] for i in qc["ignored_columns"]], [4, 5])
        self.assertIn("X9/GFP", qc["scale_note"])
        self.assertIn("DESeq2", qc["scale_note"])
        self.assertTrue(all(not r["accession"] and not r["group"] for r in result["records"]))
        self.assertEqual({r["matrix_id"] for r in result["excluded"]}, {"Treated 1", "Treated 2"})
        self.assertTrue(all(r["cell_line"] == "X9/GFP" for r in result["excluded"]))
        json.dumps(qc, allow_nan=False)

    def test_exact_labels_require_evidence_and_work_with_gzip(self):
        self.meta.write_text('sample,group\nTreatedA,a\nTreatedB,b\n', encoding="utf8")
        path = self.root / "test.xlsx.gz"
        path.write_bytes(gzip.compress(_book()))
        result = ingest.load(path, self.meta)
        self.assertEqual([r["group"] for r in result["records"]], ["b", "a"])
        subset = ingest.load(path, columns=["TreatedA"])
        self.assertEqual([r["column"] for r in subset["qc"]["ignored_columns"]], [2, 4, 5])
        for kwargs in (dict(unit="counts"), dict(unit="fpkm"), dict(columns=["padj"])):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                ingest.load(path, **kwargs)
        path.write_bytes(path.read_bytes()[:-4])
        with self.assertRaises(ValueError):
            ingest.load(path)

    def test_no_order_inference_and_source_line_preservation(self):
        self.meta.write_text('!Sample_title\t"vehicle 2"\t"drug 1"\t"drug 2"\t"vehicle 1"\n'
                             '!Sample_geo_accession\t"GSM4"\t"GSM2"\t"GSM3"\t"GSM1"\n'
                             '!Sample_source_name_ch1' + '\t"Y8/GFP cells"' * 4 + '\n'
                             '!Sample_characteristics_ch1' + '\t"tissue: graft"' * 4 + '\n',
                             encoding="utf8")
        matrix = self.root / "table.tsv"
        matrix.write_text("transcript_id\tGSM3\tGSM1\tGSM4\tGSM2\nid\t1\t2\t3\t4\n", encoding="utf8")
        data = ingest.load(matrix, self.meta)
        self.assertEqual([r["group"] for r in data["records"]], ["drug", "vehicle", "vehicle", "drug"])
        self.assertTrue(all(not r["unit"] and not r["replicate"] and r["cell_line"] == "Y8/GFP"
                            and r["tissue"] == "graft" for r in data["records"]))
        text = self.meta.read_text("utf8")
        for wrong in ("vehicle 2", "vehicle 3", "subject"):
            self.meta.write_text(text.replace("vehicle 1", wrong), encoding="utf8")
            self.assertFalse(any(r["group"] for r in ingest.metadata_rows(self.meta)))
        self.meta.write_text(text + '!Sample_characteristics_ch1' + '\t"injected cell line: Z9"' * 4 + '\n',
                             encoding="utf8")
        self.assertTrue(all(r["cell_line"] == "Z9" for r in ingest.metadata_rows(self.meta)))

    def test_differential_statistics_rejected_even_if_manually_selected(self):
        p = self.root / "values.txt"
        for header in ("log2FoldChange\tpadj", "logFC\tP.Value", "baseMean\tp_val_adj", "lfcSE\tFDR"):
            p.write_text("gene_id\tA\tB\t" + header + "\ng1\t0\t1\t2\t3\n", encoding="utf8")
            for cols in (None, ["A", "B"]):
                with self.subTest(header=header, cols=cols), self.assertRaisesRegex(ValueError, "差异"):
                    ingest.load(p, columns=cols)

    def test_reject_unsafe_or_ambiguous_workbooks(self):
        cases = [
            dict(sheet=_XML.replace('<mergeCell ref="B1:C1"/>', '')),
            dict(sheet=_XML.replace("B1:C1", "B1:D1")),
            dict(sheet=_XML.replace("TreatedA", "pvalue")),
            dict(sheet=_XML.replace("TreatedA", "treated_mean")),
            dict(sheet=_XML.replace("TreatedB", "TreatedA")),
            dict(sheet=_XML.replace('r="C5"', 'r="B4"')),
            dict(sheet=_XML.replace('<v>-1.5</v>', '<v>5</v><v>-1.5</v>')),
            dict(sheet=_XML.replace('<row r="3">', '<row r="3"><sheetData/>')),
            dict(sheet=_XML.replace('<row r="3">', '<row r="3">' + '<x>' * 35 + '</x>' * 35)),
            dict(sheet=_XML.replace("<v>-1.5</v>", "<f>3-4.5</f><v>-1.5</v>")),
            dict(sheet=_XML.replace('<v>123</v>', '<f>1+122</f><v>123</v>')),
            dict(sheet='<!DOCTYPE worksheet [<!ENTITY foo "bad">]>' + _XML),
            dict(strings='<!DOCTYPE sst [<!ENTITY foo "bad">]>' + _STRINGS),
            dict(strings=_STRINGS.replace("logCPM", "DESeq2")),
            dict(workbook=_BOOK.replace("<sheet ", '<sheet state="hidden" ')),
            dict(rels=_RELS.replace('<Relationship ', '<Relationship TargetMode="External" ')),
            dict(extra=["xl/vbaProject.bin"]), dict(extra=["../unsafe.xml"]),
            dict(extra=["xl/worksheets/sheet2.xml"]), dict(extra=["junk"] + [f"x{i}" for i in range(130)])
        ]
        for i, kwargs in enumerate(cases):
            with self.subTest(case=i), self.assertRaises(ValueError):
                self.matrix.write_bytes(_book(**kwargs))
                ingest.load(self.matrix)
        self.matrix.write_bytes(_book())
        with patch.object(ingest, "MAX_TEXT", 128), self.assertRaises(ValueError):
            ingest.load(self.matrix)

    def test_geo_cache_accepts_only_verified_block(self):
        acc = "GSE987654"
        name = acc + "_DESeq2.xlsx"
        meta = (f"!Series_geo_accession\t{acc}\n!Series_supplementary_file\t{geo._base(acc)}suppl/{name}\n" +
                self.meta.read_text("utf8"))
        cache = self.root / "cache"
        def fetch(url, path):
            path.write_bytes(self.matrix.read_bytes() if url.endswith(".xlsx") else gzip.compress(meta.encode()))
        with patch.object(geo, "_fetch", side_effect=fetch):
            self.matrix.write_bytes(_book(strings=_STRINGS.replace("logCPM", "DESeq2")))
            with self.assertRaises(ValueError):
                geo.acquire(acc, cache)
            self.assertFalse(list(cache.iterdir()))
            self.matrix.write_bytes(_book())
            result = geo.acquire(acc, cache)
            self.assertEqual(result[2], "log")
            self.assertEqual(geo.acquire(acc, cache, offline=True), result)


class InstalledBulkData(unittest.TestCase):
    cache = Path(__file__).resolve().parents[1] / "inputs" / "geo"

    def snapshot(self, acc):
        if not (self.cache / (acc + ".manifest.json")).exists():
            self.skipTest("离线原始数据包未安装")
        return geo.acquire(acc, self.cache, offline=True)

    def test_original_excel_block(self):
        path, metadata, unit = self.snapshot("GSE161908")
        data = ingest.load(path, metadata)
        self.assertEqual(unit, "log")
        self.assertEqual(data["samples"], ["CTLA", "CTLB", "PRMT1iA", "PRMT1iB"])
        self.assertEqual(data["qc"]["match_counts"], {"ambiguous": 4})
        self.assertTrue(all(r["cell_line"] == "MC38/gp100" for r in data["excluded"]))
        self.assertEqual(data["qc"]["empty_expression_rows"], 39248)
        # Independent oracle for this exact snapshot. Read only gene IDs and E:H.
        with zipfile.ZipFile(path) as z:
            strings = ["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
            sheet = z.read("xl/worksheets/sheet1.xml")
        genes, values = [], []
        for n, row in re.findall(rb'<row r="(\d+)"[^>]*>(.*?)</row>', sheet):
            if int(n) < 3:
                continue
            cells = dict(re.findall(rb'<c r="([AEFGH])\d+"[^>]*><v>([^<]+)</v></c>', row))
            if len(cells) > 1:
                genes.append(strings[int(cells[b"A"])])
                values.append([float(cells[c]) for c in (b"E", b"F", b"G", b"H")])
        self.assertEqual(data["genes"], genes)
        self.assertEqual(data["X"].shape, (12578, 4))
        np.testing.assert_array_equal(data["X"], values)

    def test_original_archive_and_groups(self):
        path, metadata, unit = self.snapshot("GSE172162")
        data = ingest.load(path, metadata)
        self.assertEqual(unit, "fpkm")
        self.assertEqual(data["X"].shape, (18474, 16))
        self.assertEqual(data["qc"]["match_counts"], {"matched": 16})
        self.assertEqual(Counter(r["group"] for r in data["records"]),
                         {"exercise": 4, "control": 4, "anti-PDL1": 4, "exercise with anti-PDL1": 4})
        self.assertTrue(all(r["cell_line"] == "MC38" and not r["unit"] for r in data["records"]))
        with tarfile.open(self.cache / "GSE172162_RAW.tar") as archive:
            for member in archive:
                idx = data["samples"].index(member.name.split("_")[0])
                with archive.extractfile(member) as stream:
                    rows = gzip.decompress(stream.read()).decode("utf8").splitlines()[1:]
                fields = [line.split("\t") for line in rows]
                freq = Counter(g for g, _ in fields)
                values = {g: float(v) for g, v in fields if freq[g] == 1}
                self.assertEqual(set(data["genes"]), values.keys())
                np.testing.assert_array_equal(data["X"][:, idx], [values[g] for g in data["genes"]])


if __name__ == "__main__":
    unittest.main()
