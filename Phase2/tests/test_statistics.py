"""Synthetic fixtures only. Run from Phase2 with unittest discover -s tests -p test_statistics.py."""
import csv
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import design
import molstats


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class Statistics(unittest.TestCase):
    def setUp(self):
        self.cfg = read(ROOT / "configs" / "statistics.json")
        base = ROOT / "dev" / "stats"
        base.mkdir(exist_ok=True, parents=True)
        folder = tempfile.TemporaryDirectory(dir=base)
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name)
        self.rng = np.random.default_rng(4729)
        rates = self.rng.gamma(shape=2.4, scale=20., size=(120, 1))
        self.X = self.rng.poisson(rates, size=(120, 12)).astype(float)
        self.ids = [f"s_{n}" for n in self.rng.permutation(12)]
        self.genes = [f"feature_{i}" for i in range(120)]
        self.records = [dict(id=sid, group=f"g{i//6}", condition=f"h{(i//3)%2}", status="matched",
                             accession=f"fixture_{i}", source="synthetic", batch="", unit="")
                        for i, sid in enumerate(self.ids)]

    def compute(self, name="blind", unit="counts", X=None, genes=None, ids=None):
        return molstats.compute(self.X if X is None else X, self.genes if genes is None else genes,
                                self.ids if ids is None else ids, unit, self.path / name, self.cfg)

    def analyze(self, records=None, name="design"):
        return design.analyze(self.path / "blind", self.records if records is None else records,
                              self.path / name, self.cfg)

    def test_four_complete_groups_and_leave_one_out(self):
        groups=['vehicle','light','drug','light with drug']
        records=[dict(r,group=groups[i//3],condition='') for i,r in enumerate(self.records)]
        self.compute(unit='fpkm')
        check=self.analyze(records)['factorial']
        self.assertEqual(check['labels'],groups)
        table=rows(self.path/'design/factorial.tsv')
        for r in table:
            raw=self.X[self.genes.index(r['feature'])]
            def value(omit=None):
                cells=[[math.log2(1+v) for i,v in enumerate(raw) if i//3==j and i!=omit] for j in range(4)]
                z,a,b,ab=[sum(cell)/len(cell) for cell in cells]
                return ab-a-b+z
            loo=[value(i) for i in range(12)]
            for key,v in zip(['difference_of_differences','loo_min','loo_max'],[value(),min(loo),max(loo)]):
                self.assertAlmostEqual(v,float(r[key]),places=11)
        for i,changes in enumerate([{'batch':'B'},{'status':'ambiguous'},{'group':'unrelated'},{'unit':'paired'}]):
            self.assertNotIn('factorial',self.analyze([dict(records[0],**changes),*records[1:]],'negative'+str(i)))

    def test_independent_pearson_and_pca(self):
        result = self.compute()
        path = self.path / "blind"
        kept = read(path / "genes.json")
        # Scalar Python log and dot products independently rederive a correlation from raw counts.
        def centered(column):
            total = math.fsum(column)
            values = [math.log2(1 + 1e6 * v / total) for gene, v in zip(self.genes, column)
                      if gene in kept]
            return [v - math.fsum(values) / len(values) for v in values]
        a, b = map(centered, self.X.T[:2].tolist())
        r = math.fsum(x*y for x,y in zip(a,b)) / math.sqrt(math.fsum(x*x for x in a)
                                                            * math.fsum(y*y for y in b))
        self.assertAlmostEqual(r, float(rows(path / "correlation.tsv")[0][self.ids[1]]), places=12)
        self.assertAlmostEqual(1-r, float(rows(path / "distance.tsv")[0][self.ids[1]]), places=12)
        data = np.load(path / "normalized.npy")
        singular = np.linalg.svd(data - data.mean(1, keepdims=True), compute_uv=False)
        self.assertAlmostEqual(result["variance"][0], singular[0]**2 / (singular**2).sum(), places=12)
        self.assertEqual(len(rows(path / "cluster.tsv")), self.X.shape[1] - 1)
        self.assertEqual(len(rows(path / "alternate_distance.tsv")), self.X.shape[1])
        self.assertEqual(len(rows(path / "variable_distance.tsv")), self.X.shape[1])
        self.assertEqual(result, read(path / "molecular.json"))

    def test_blind_permutation_and_changed_labels(self):
        original = self.compute()
        perm = self.rng.permutation(len(self.ids))
        anonymous = [f"key_{i}" for i in self.rng.permutation(12)]
        other = self.compute("again", X=self.X[:, perm], ids=anonymous)
        for name in ("distance", "correlation", "alternate_distance", "variable_distance"):
            def matrix(folder, ids):
                return np.array([[float(r[k]) for k in ids] for r in rows(self.path / folder / (name+".tsv"))])
            np.testing.assert_allclose(matrix("blind", self.ids)[np.ix_(perm, perm)],
                                       matrix("again", anonymous), atol=1e-12)
        np.testing.assert_allclose(original["variance"], other["variance"], atol=1e-12)
        frozen = {p.name: p.read_bytes() for p in (self.path / "blind").iterdir()}
        first = self.analyze(self.records[::-1])
        self.records[0]["group"] = "g1"
        second = self.analyze(name="changed")
        self.assertNotEqual(first["factors"][0]["r2"], second["factors"][0]["r2"])
        self.assertNotEqual(first["contrasts"][0]["n_left"], second["contrasts"][0]["n_left"])
        self.assertEqual(frozen, {p.name: p.read_bytes() for p in (self.path / "blind").iterdir()})

    def test_injection_duplicate_and_invalid_rows(self):
        before = self.compute("before")
        self.X[:, 1] = self.X[:, 0]
        self.X[:, 6] = 0
        self.X[5] = 0
        self.X[7, 8] = np.nan
        self.genes[11] = self.genes[10]
        self.genes[12] = " "
        after = self.compute()
        self.assertGreater(before["nearest"][0]["distance"], 0.)
        self.assertEqual(after["nearest"][0]["distance"], 0.)
        self.assertEqual(after["nearest"][0]["neighbor"], self.ids[1])
        codes = {f["code"] for f in after["flags"]}
        self.assertTrue({"identical_profile", "excluded", "missing"} <= codes)
        m = read(self.path / "blind" / "filtering.json")
        self.assertEqual(m["gene_reasons"]["duplicate_id"], 2)
        self.assertEqual(m["gene_reasons"]["empty_id"], 1)
        self.assertEqual(m["gene_reasons"]["nonfinite"], 1)
        self.assertEqual(m["n_samples"], 11)
        self.assertEqual(self.analyze()["n_matched"], 11)

    def test_scales_and_noninteger_counts(self):
        log_data = self.rng.normal(4, .6, self.X.shape)
        for unit in ["log", "unknown", "tpm", "fpkm", "rpm"]:
            result = self.compute(unit, unit, log_data)
            self.assertEqual(result["transform"], "as_is")
            np.testing.assert_array_equal(np.load(self.path / unit / "normalized.npy"), log_data)
        for unit in ["tpm", "fpkm", "rpm"]:
            result = self.compute(unit+"_linear", unit, self.X + .25)
            self.assertEqual(result["transform"], f"log2({unit.upper()}+1)")
            np.testing.assert_allclose(np.load(self.path / (unit+"_linear") / "normalized.npy"),
                                       np.log2(self.X + 1.25))
        c = self.compute(X=self.X+.25)
        self.assertTrue(c["fractional"])
        self.assertIn("非整数", "".join(c["warnings"]))

    def test_date_like_gene_ids_are_not_renamed(self):
        result=self.compute(genes=["12-Sep","1-Mar","1-Mar",*self.genes[3:]])
        self.assertEqual(result['n_features'],len(self.genes)-3)
        self.assertIn('日期', ''.join(result['warnings']))
        self.assertEqual([r['status'] for r in rows(self.path/'blind/gene_qc.tsv')[:3]],
                         ['date_like_id','duplicate_id','duplicate_id'])

    def test_per_million_roundoff_is_not_an_outlier(self):
        scaled = self.X / self.X.sum(axis=0) * (1e6 + np.arange(self.X.shape[1])*1e-6)
        scaled[0,0] += 1e-4
        result = self.compute(unit="rpm", X=scaled)
        self.assertFalse(any(x['code']=='log_total_outlier' for x in result['flags']))
        self.assertTrue(all(not r['log_total_z'] for r in rows(self.path/'blind/qc.tsv')))

    def test_invalid_and_insufficient_inputs(self):
        for i, kwargs in enumerate([{"X": self.X.T}, {"X": -self.X}, {"X": self.X*0},
                                    {"ids": [self.ids[0]]*len(self.ids)}]):
            with self.assertRaises(ValueError):
                self.compute(f"bad{i}", **kwargs)
            self.assertEqual(read(self.path / f"bad{i}" / "abstention.json")["status"], "insufficient")
        small = self.compute(X=self.X[:,:2], ids=self.ids[:2])
        self.assertTrue(all(r["score"] is None for r in small["nearest"]))
        self.assertEqual(len(small["variance"]), 1)
        result = self.analyze([])
        self.assertEqual(result["status"], "insufficient")
        self.assertEqual(result["contrasts"], [])

    def test_alias_and_relabel_without_identity(self):
        # All samples share a baseline; a strong treatment is the only injected change.
        self.X[:40, 3:6] *= 20
        self.X[:40, 9:12] *= 20
        self.compute()
        for r in self.records:
            r["batch"] = r["group"]
        result = self.analyze()
        self.assertEqual((result["rank"], result["columns"]), (3,4))
        self.assertGreater(result["factors"][1]["r2"], .8)
        self.assertIsNone(result["factors"][0]["partial_r2"])
        self.assertGreater(result["factors"][1]["partial_r2"], .8)
        self.assertEqual(len(result["contrasts"]), 4)
        self.assertEqual([c["estimable"] for c in result["contrasts"]], [False, False, True, True])
        self.assertIn("身份混杂尚无法验证", " ".join(result["warnings"]))
        self.assertEqual(result["cross"][1]["n_eligible"], 12)
        self.assertEqual(result["cross"][1]["agreement"], 1.)
        self.assertEqual(result, read(self.path / "design" / "analysis.json"))
        for c in result["contrasts"]:
            self.assertFalse(c["units_known"])
            self.assertEqual(c["n_loo"], 6)
            self.assertEqual(c["between_pairs"], 9)
            self.assertTrue((self.path / "design" / c["file"]).is_file())

    def test_paired_units_and_duplicate_libraries(self):
        self.compute(unit="log")
        rec = self.records[:6]
        for i, r in enumerate(rec):
            r["unit"] = str(i % 3)
        rec[2]["unit"] = "1"
        rec[5]["unit"] = "1"
        result = self.analyze(rec)
        c = result["contrasts"][0]
        self.assertEqual((c["units_left"], c["units_right"], c["paired"], c["n_loo"]), (2,2,2,2))
        effect = rows(self.path / "design" / c["file"])[0]
        paired = [self.X[0,3] - self.X[0,0],
                  (self.X[0,4] + self.X[0,5] - self.X[0,1] - self.X[0,2])/2]
        self.assertAlmostEqual(float(effect["delta"]), sum(paired)/2)
        self.assertAlmostEqual(float(effect["low"]), min(paired))
        self.assertAlmostEqual(float(effect["high"]), max(paired))

    def test_ambiguous_mapping_and_partial_batch(self):
        self.compute()
        self.records[1]["status"] = "ambiguous"
        self.records[2]["status"] = "unmatched"
        self.records[3]["batch"] = "b1"
        self.records.append(self.records[-1].copy())
        r = self.analyze()
        self.assertEqual(r["n_matched"], 9)
        self.assertEqual(len(rows(self.path / "design" / "excluded.tsv")), 3)
        self.assertTrue(any(c["estimable"] is None for c in r["contrasts"]))
        self.assertEqual(r["n_design"], 1)
        self.assertTrue(all(f["partial_r2"] is None for f in r["factors"]))


if __name__ == "__main__":
    unittest.main()
