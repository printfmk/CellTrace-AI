"""Offline synthetic tests for GEO expression archives, without case-specific accessions."""
import gzip
import io
import tarfile
import tempfile
import unittest
from pathlib import Path

import numpy as np

import geo
import geo_samples
import ingest


class SampleTables(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.ids = ['GSM704002', 'GSM704001']
        self.names = [sid + '_' + stem + '.txt.gz' for sid, stem in zip(self.ids, ('B', 'A'))]
        self.titles = ['Other replicate', 'First replicate']
        self.declaration = 'Supplementary files format and content: raw gene counts'
        self.tables = [
            'gene_symbol\tfpkm_B\nrepeat\t999\nx\t1.25\ny\t2\nz\t3\nrepeat\t4\n',
            'gene_symbol\tfpkm_A\nz\t6\nrepeat\t9\nrepeat\t5\ny\t7\nx\t8\n',
        ]

    def run_merge(self, register=True):
        archive, meta, out = (self.root / n for n in ['raw.tar', 'metadata.txt', 'matrix.tsv.gz'])
        links = [f'ftp://ftp.ncbi.nlm.nih.gov/geo/samples/{s[:-3]}nnn/{s}/suppl/{n}'
                 for s, n in zip(self.ids, self.names)]
        rows = [('title', self.titles), ('geo_accession', self.ids), ('data_processing', [self.declaration]*2)]
        if register:
            rows.append(('supplementary_file_1', links))
        meta.write_text(''.join('!Sample_' + k + '\t' + '\t'.join(v) + '\n' for k, v in rows), 'utf8')
        with tarfile.open(archive, 'w') as tar:
            for name, body in zip(self.names, self.tables):
                content = gzip.compress(body.encode('utf8'))
                member = tarfile.TarInfo(name)
                member.size = len(content)
                tar.addfile(member, io.BytesIO(content))
        audit = geo_samples.merge(archive, meta, out, geo._FILE, geo._EXCLUDE)
        loaded = ingest.load(out, meta)
        geo._validate_probe(loaded['qc'])
        return audit, loaded

    def test_registered_filename_alias_and_all_duplicate_rows_quarantined(self):
        audit, loaded = self.run_merge()
        self.assertEqual(audit['resolution'], 'gene')
        self.assertEqual(audit['unit_hint'], 'fpkm')
        self.assertTrue(audit['raw_counts_declared'])
        self.assertIn('冲突', audit['unit_evidence'])
        self.assertEqual(audit['excluded_duplicate_symbols'], {'repeat': 2})
        self.assertEqual([m['source_rows'] for m in audit['members']], [5, 5])
        self.assertEqual(loaded['samples'], self.ids[::-1])
        self.assertEqual(loaded['genes'], ['x', 'y', 'z'])
        np.testing.assert_array_equal(loaded['X'], [[8, 1.25], [7, 2], [6, 3]])

    def test_filename_alias_requires_registration_unit_and_no_ambiguity(self):
        with self.assertRaises(ValueError):
            self.run_merge(register=False)
        original = self.tables[0]
        for label in ('fpkm_A', 'B', 'fpkm_missing', 'tpm_B'):
            self.tables[0] = original.replace('fpkm_B', label)
            with self.subTest(label=label), self.assertRaises(ValueError):
                self.run_merge()
        self.tables[0] = original
        self.titles[1] = 'B'
        with self.assertRaises(ValueError):
            self.run_merge()
        self.assertFalse((self.root / 'matrix.tsv.gz').exists())

    def test_duplicate_symbols_need_identical_multiplicities_and_type(self):
        original = self.tables[1]
        for wrong in [original.replace('repeat', 'other'), original + 'repeat\t5\n',
                      original.replace('repeat\t9\n', ''), original.replace('gene_symbol', 'gene_id')]:
            self.tables[1] = wrong
            with self.subTest(table=wrong), self.assertRaises(ValueError):
                self.run_merge()
        self.assertFalse((self.root / 'matrix.tsv.gz').exists())

    def salmon(self):
        self.names = [s + '_quant.sf.txt.gz' for s in self.ids]
        self.declaration = 'Supplementary files format and content: Salmon transcript quantification'
        fields = 'Name\tLength\tEffectiveLength\tTPM\tNumReads\n'
        self.tables = [
            fields + 't.2\t90\t45\t200000\t10.2\nt.1\t50\t31\t300000\t34\nu.7\t100\t55\t500000\t67\n',
            fields + 'u.7\t100\t55\t600000\t12\nt.1\t50\t31\t100000\t6\nt.2\t90\t44\t300000\t9\n',
        ]

    def test_salmon_preserves_transcript_versions_and_selects_only_tpm(self):
        self.salmon()
        audit, loaded = self.run_merge()
        self.assertEqual(audit['unit_hint'], 'tpm')
        self.assertEqual(audit['resolution'], 'transcript')
        self.assertEqual(loaded['qc']['id_header'], 'transcript_id')
        self.assertEqual(loaded['genes'], ['t.2', 't.1', 'u.7'])
        self.assertEqual([m['field'] for m in audit['members']], ['TPM', 'TPM'])
        self.assertEqual([m['tpm_sum'] for m in audit['members']], [1e6, 1e6])
        np.testing.assert_array_equal(loaded['X'], [[300000, 200000], [100000, 300000], [600000, 500000]])

    def test_salmon_rejects_unregistered_and_malformed_tables(self):
        self.salmon()
        with self.assertRaises(ValueError):
            self.run_merge(register=False)
        original = self.tables[0]
        for old, new in [('TPM', 'count'), ('t.2', 't.1'), ('t.2', 't.3'), ('10.2', 'NaN'),
                         ('200000', '-2'), ('90', '0'), ('45', 'inf'), ('NumReads', 'p_value')]:
            self.tables[0] = original.replace(old, new)
            with self.subTest(old=old, new=new), self.assertRaises(ValueError):
                self.run_merge()
        self.tables[0] = original
        self.declaration = 'gene counts'
        with self.assertRaises(ValueError):
            self.run_merge()
        self.assertFalse((self.root / 'matrix.tsv.gz').exists())
