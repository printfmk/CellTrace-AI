"""Standalone ingestion checks. No live network access or project-context reads."""
from __future__ import annotations

import bz2
import csv
import gzip
import json
import lzma
import re
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

import numpy as np

import geo
import ingest


class InputChecks(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def write(self, text, name="matrix.csv"):
        p = self.root / name
        p.write_text(text, encoding="utf-8")
        return p

    def test_permuted_table_retains_all_columns_and_repeated_unit(self):
        matrix = self.write("gene_id,gene_name,B,A,Q,\ng1,n,0,1,2,\ng1,n,-1,NA,0,\n")
        meta = self.write("sample,group,condition,batch,unit,note\nA,x,y,k,U,ignore\n"
                          "C,z,y,k,V,ignore\nB,x,y,k,U,ignore\n", "metadata.csv")
        data = ingest.load(matrix, meta)
        self.assertEqual(data["samples"], ["B", "A", "Q"])
        self.assertEqual([r["unit"] for r in data["records"]], ["U", "U", ""])
        self.assertEqual(data["excluded"][0]["sample"], "C")
        self.assertEqual(data["records"][-1]["status"], "unmatched")
        self.assertNotIn("ignore", str(data["records"]))
        self.assertEqual(data["X"].dtype, np.float64)
        self.assertTrue(np.isnan(data["X"][1, 1]))
        self.assertEqual(data["qc"]["negative"], 1)
        self.assertEqual(data["qc"]["duplicate_gene_rows"], 2)
        json.dumps(data["qc"], allow_nan=False)

    def test_multiscale_selection_does_not_reorder(self):
        matrix = self.write("gene_id,a_tpm,a_count,b_tpm,b_count\ng,5,1,9,2\n")
        auto = ingest.load(matrix)
        self.assertEqual(auto["qc"]["column_unit"], "counts")
        np.testing.assert_array_equal(auto["X"], [[1, 2]])
        result = ingest.load(matrix, columns=["b_tpm", "a_tpm"])
        self.assertEqual(result["samples"], ["a_tpm", "b_tpm"])
        np.testing.assert_array_equal(result["X"], [[5, 9]])
        self.assertEqual(len(result["qc"]["ignored_columns"]), 2)
        with self.assertRaises(ValueError):
            ingest.load(matrix, columns=["missing"])

    def test_column_units_and_incomplete_pairs(self):
        matrix = self.write("gene,GO,EC,FPKM.x,FPKM.y,count.x\ng,term,1.2.3.4,5,7,1\n")
        with self.assertRaisesRegex(ValueError, "无法自动配对"):
            ingest.load(matrix)
        np.testing.assert_array_equal(ingest.load(matrix, unit="fpkm")["X"], [[5, 7]])
        with self.assertRaisesRegex(ValueError, "混有多种"):
            ingest.load(matrix, columns=["FPKM.x", "count.x"])
        with self.assertRaisesRegex(ValueError, "不符"):
            ingest.load(matrix, columns=["FPKM.x", "FPKM.y"], unit="counts")
        with self.assertRaisesRegex(ValueError, "不是数值"):
            ingest.load(self.write("gene,GO,count.x,count.y\ng,x,2,bad\n"))
        with self.assertRaisesRegex(ValueError, "不是数值"):
            ingest.load(self.write("gene,mystery,x,y\ng,unknown,2,3\n"))

    def test_geo_mixed_cache_respects_columns_and_unit(self):
        import web2
        acc = "GSE111222"
        matrix = "gene_id,GO,KEGG,FPKM.B_1,FPKM.A_1,count.A_1,count.B_1\ng,abc,def,1.2,2.1,50,60\n"
        name = acc + "_fpkm_expression.txt.gz"
        meta = (f'!Series_geo_accession\t"{acc}"\n'
                f'!Series_supplementary_file\t"{geo._base(acc)}suppl/{name}"\n'
                '!Sample_title\t"B-1"\t"A-1"\n!Sample_geo_accession\t"GSM2"\t"GSM1"\n')
        def fetch(url, path):
            path.write_bytes(gzip.compress((meta if "/matrix/" in url else matrix).encode()))
        from ct2 import execute
        def preview(**kwargs):
            opts=web2.options(dict(geo=acc,offline=False,**kwargs),self.root)
            return execute(dict(opts,cache=self.root/'cache',out=self.root,preview=True))[1]
        with patch.object(geo, "_fetch", side_effect=fetch) as network:
            auto = preview()
            self.assertEqual(auto["unit"], "counts")
            self.assertEqual([r["accession"] for r in auto["records"]], ["GSM1", "GSM2"])
            self.assertEqual(auto["qc"]["match_counts"], {"matched": 2})
            self.assertEqual(preview(unit="fpkm")["unit"], "fpkm")
            sub = preview(columns="FPKM.A_1, FPKM.B_1")
            self.assertEqual(sub["unit"], "fpkm")
            self.assertEqual([r["sample"] for r in sub["records"]], ["FPKM.B_1", "FPKM.A_1"])
            self.assertEqual(network.call_count, 2)
        # A manual choice is also respected BEFORE the initial cache promotion.
        matrix = "gene_id,unknown_notes,x,y\ng,non-numeric,1,2\n"
        with patch.object(geo, "_fetch", side_effect=fetch):
            m, md, _ = geo.acquire(acc, self.root/'manual', columns=["x", "y"])
            self.assertEqual(ingest.load(m, md, columns=["x","y"])["samples"], ["x","y"])

    def test_orient_and_compress(self):
        payload = b"sample\tg1\tg2\tg3\nB\t1\t0\t0\nA\t3\t0\t4\n"
        for suffix, compress in [("gz", gzip.compress), ("bz2", bz2.compress), ("xz", lzma.compress)]:
            with self.subTest(suffix=suffix):
                p = self.root / ("x." + suffix)
                p.write_bytes(compress(payload))
                data = ingest.load(p)
                np.testing.assert_array_equal(data["X"], [[1, 3], [0, 0], [0, 4]])
                self.assertTrue(data["qc"]["transposed"])
                self.assertEqual(data["qc"]["all_zero_genes"], 1)
        z = self.root / "x.zip"
        with zipfile.ZipFile(z, "w") as zp:
            zp.writestr("x.tsv", payload)
        self.assertEqual(ingest.load(z)["genes"], ["g1", "g2", "g3"])
        with zipfile.ZipFile(z, "a") as zp:
            zp.writestr("other.tsv", payload)
        with self.assertRaises(ValueError):
            ingest.load(z)

    def test_ambiguity_is_not_an_assignment(self):
        matrix = self.write("gene,A,B\ng,1,2\n")
        metadata = self.write("sample,group\nA,g1\nA,g2\nC,g3\n", "meta.csv")
        result = ingest.load(matrix, metadata)
        self.assertEqual(result["qc"]["match_counts"], {"ambiguous": 1, "unmatched": 1})
        self.assertEqual(len(result["excluded"]), 3)
        self.assertTrue(all(not r["group"] for r in result["records"]))

    def test_malformed_rejected(self):
        for case in ["gene,A,A\ng,1,2\n", "gene,,A\ng,1,2\n", "gene,A,B\ng,1\n",
                     "gene,A,B\ng,1,abc\n", "gene,A,B\n,1,3\n", "<html>error</html>"]:
            with self.subTest(case=case), self.assertRaises(ValueError):
                ingest.load(self.write(case))
        with self.assertRaises(ValueError):
            ingest.load(self.write("invalid", "bad.gz"))
        path = self.root / "truncated.gz"
        path.write_bytes(gzip.compress(b"gene,A,B\ng,1,2\n")[:-2])
        with self.assertRaises(ValueError):
            ingest.load(path)

    def test_conflicting_geo_characteristics(self):
        matrix = self.write("gene,GSM999,GSM888\ng,1,2\n")
        metadata = self.write("^SERIES = GSE999\n^SAMPLE = GSM999\n!Sample_title = Example rep1\n"
                              "!Sample_characteristics_ch1 = treatment: x\n"
                              "!Sample_characteristics_ch1 = treatment: y\n", "meta.txt")
        record = ingest.load(matrix, metadata)["records"][0]
        self.assertEqual(record["status"], "ambiguous")
        self.assertFalse(record["condition"])
        self.assertIn("treatment", record["reason"])

    def test_network_limits_and_origin(self):
        with self.assertRaises(ValueError):
            geo._fetch("https://example.org/geo/series/x", self.root / "x")
        with patch.object(geo, "_fetch") as fetch:
            for invalid in ["GSE123/../../abc", "xGSE123", "GSE12?x", "https://example.org", "GSE0"]:
                with self.assertRaises(ValueError):
                    geo.acquire(invalid, self.root)
            with self.assertRaises(ValueError):
                geo.acquire("GSE99999", self.root, offline=True)
            fetch.assert_not_called()
        for files in ([], ["a.txt.gz"], ["a_counts.txt.gz", "b_tpm.tsv"]):
            with self.assertRaises(ValueError):
                geo._choose(files)

    def test_fresh_cache_then_corruption(self):
        accession = "GSE777777"
        host = "ftp.ncbi.nlm.nih.gov"
        base = f"ftp://{host}/geo/series/GSE777nnn/{accession}/suppl/"
        name = accession + "_rawcounts.csv.gz"
        meta = (f'!Series_geo_accession\t"{accession}"\n'
                f'!Series_supplementary_file\t"{base}{name}"\n'
                f'!Series_supplementary_file\t"{base}{accession}_DEG_counts.csv.gz"\n'
                f'!Series_supplementary_file\t"{base.replace(host, "example.com")}{name}"\n'
                '!Sample_title\t"B"\t"A"\n!Sample_geo_accession\t"GSM2"\t"GSM1"\n')

        def fake_fetch(url, path):
            self.assertTrue(url.startswith("https://ftp.ncbi.nlm.nih.gov/geo/series/"))
            text = meta if "/matrix/" in url else "gene,A,B\ng,8,3\n"
            path.write_bytes(gzip.compress(text.encode()))

        with patch.object(geo, "_fetch", side_effect=fake_fetch) as fetch:
            m, p, unit = geo.acquire(accession, self.root)
            self.assertEqual(fetch.call_count, 2)
            self.assertEqual(unit, "counts")
            self.assertEqual(ingest.load(m, p)["records"][0]["accession"], "GSM1")
            self.assertEqual(geo.acquire(accession, self.root, offline=True), (m, p, unit))
            m.write_bytes(bytes(m.stat().st_size))
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                geo.acquire(accession, self.root)
            self.assertEqual(fetch.call_count, 2)

    def test_unnamed_cr_only_rpm_attachment_with_diet(self):
        acc = "GSE778822"
        name = acc + "_TumorCells.txt.gz"
        meta = (f'!Series_geo_accession\t"{acc}"\n'
                f'!Series_supplementary_file\t"{geo._base(acc)}suppl/{name}"\n'
                '!Sample_title\t"B-2"\t"A-1"\n!Sample_geo_accession\t"GSM22"\t"GSM11"\n'
                '!Sample_characteristics_ch1\t"diet: H"\t"diet: C"\n'
                '!Sample_data_processing\t"Samples were normalized as reads per million"\t'
                '"Samples were normalized as reads per million"\n')
        matrix = "Feature ID\tA-1\tB-2\rg1\t25.5\t7\rg2\t10\t49\rg3\t55\t6\r"
        def grab(url, path):
            path.write_bytes(gzip.compress((meta if '/matrix/' in url else matrix).encode()))
        with patch.object(geo, "_fetch", side_effect=grab) as fetch:
            m, s, unit = geo.acquire(acc,self.root)
            self.assertEqual(unit, 'rpm')
            r = ingest.load(m,s)
            self.assertEqual(r['qc']['metadata_unit'], 'rpm')
            self.assertEqual([x['condition'] for x in r['records']], ['C','H'])
            self.assertEqual([x['accession'] for x in r['records']], ['GSM11','GSM22'])
            np.testing.assert_array_equal(r['X'], [[25.5,7],[10,49],[55,6]])
            self.assertEqual(geo.acquire(acc,self.root,offline=True),(m,s,unit))
            self.assertEqual(fetch.call_count,2)
            with self.assertRaisesRegex(ValueError,'RPM'):
                ingest.load(m,s,unit='counts')
            meta=meta.replace('normalized as reads per million','normalized as reads per million on log2 scale',1)
            self.assertEqual(geo.acquire(acc,self.root/'unknown')[2],'unknown')
            for i, bad in enumerate(["gene_id\tlogFC\tpval", "sample_group\tA-1\tB-2"]):
                matrix=bad+"\rg1\t2\t3\rg2\t4\t5\rg3\t8\t9"
                cache=self.root/str(i)
                with self.assertRaisesRegex(ValueError,'未缓存'):
                    geo.acquire(acc,cache)
                self.assertFalse(list(cache.iterdir()))
            with self.assertRaises(ValueError):
                geo._choose([name,acc+'_second.txt.gz'],allow_probe=True)

    def test_universal_lines_and_limits(self):
        import io
        raw=b"x"*65535+b"\r\nz\ry\nlast"
        self.assertEqual(list(ingest._lines(io.BytesIO(raw))),['x'*65535+'\n','z\n','y\n','last'])
        with patch.object(ingest,"MAX_LINE",5):
            self.assertEqual(len(list(ingest._lines(io.BytesIO(b"a\rb\rc\rd\r")))),4)
            with self.assertRaises(ValueError):
                list(ingest._lines(io.BytesIO(b"a\r123456\r")))
        with patch.object(ingest,"MAX_TEXT",5), self.assertRaises(ValueError):
            list(ingest._lines(io.BytesIO(b"a\rb\rc\r")))

    def test_timeout_reports_exact_file(self):
        with patch.object(geo, "_fetch", side_effect=TimeoutError("timeout")):
            with self.assertRaisesRegex(ValueError, "GSE777777_series_matrix.txt.gz"):
                geo.acquire("GSE777777", self.root)
            self.assertFalse(list(self.root.iterdir()))

    def test_no_project_specific_branch(self):
        import geo_samples
        for module in (ingest, geo, geo_samples):
            text = Path(module.__file__).read_text(encoding="utf-8")
            self.assertIsNone(re.search(r"(?:GSE|GSM|SRR|SRX|PRJNA)\d{3,}", text, re.I))


class RawSnapshotChecks(unittest.TestCase):
    cache = Path(__file__).resolve().parents[1] / "inputs" / "geo"

    def snapshot(self, acc):
        if not (self.cache / (acc + ".manifest.json")).is_file():
            self.skipTest("离线原始数据包未安装")
        matrix, metadata, unit = geo.acquire(acc, self.cache, offline=True)
        return ingest.load(matrix, metadata), unit

    def test_mixed_attachment_matches_manually_checked_matrix(self):
        base = self.cache.parent / "holdout"
        if not (base / "raw.txt.gz").is_file():
            self.skipTest("未安装混合单位表达矩阵")
        with (base / "samples.tsv").open(encoding="utf-8-sig") as f:
            expected = list(csv.DictReader(f, delimiter="\t"))
        raw = base / "raw.txt.gz"
        meta = base / "GSE325667.txt"
        direct = ingest.load(raw, meta)
        reference = ingest.load(raw, base / "samples.tsv", columns=[r["sample"] for r in expected])
        self.assertEqual(direct["qc"]["column_unit"], "counts")
        self.assertEqual(direct["X"].shape, (28154, 6))
        self.assertEqual(direct["qc"]["match_counts"], {"matched": 6})
        self.assertEqual(direct["samples"], reference["samples"])
        np.testing.assert_array_equal(direct["X"], reference["X"])
        for key in ["accession", "group", "condition"]:
            self.assertEqual([r[key] for r in direct["records"]], [r[key] for r in expected])

    def test_original_matrix_join(self):
        data, unit = self.snapshot("GSE267071")
        self.assertEqual((data["X"].shape, unit), ((55450, 22), "counts"))
        self.assertEqual(data["qc"]["match_counts"], {"matched": 22})
        self.assertLess(data["qc"]["integer_fraction"], 1)
        self.assertEqual(len({r["accession"] for r in data["records"]}), 22)
        for r in data["records"]:
            self.assertEqual(r["sample"], r["matrix_id"])
            self.assertEqual(r["sample"], "_".join([r["condition"], r["group"], r["replicate"]]))
            self.assertFalse(r["unit"])

    def test_undocumented_codes_stay_provisional_even_when_shuffled(self):
        data, unit = self.snapshot("GSE195710")
        self.assertEqual((data["X"].shape, unit), ((42329, 12), "fpkm"))
        self.assertEqual(data["qc"]["match_counts"], {"ambiguous": 12})
        self.assertEqual(len(data["qc"]["ignored_columns"]), 27)
        self.assertEqual(len(data["excluded"]), 12)
        self.assertTrue(all(not r["group"] and not r["accession"] for r in data["records"]))
        self.assertEqual(len({r["provisional_accession"] for r in data["records"]}), 12)
        rematch, _ = ingest._match(data["samples"][::-1], data["excluded"][2:] + data["excluded"][:2])
        self.assertEqual([r["provisional_accession"] for r in rematch[::-1]],
                         [r["provisional_accession"] for r in data["records"]])


if __name__ == "__main__":
    unittest.main()
