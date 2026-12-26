"""Public-series acquisition tests with entirely synthetic per-sample data."""
import gzip,io,json,tarfile,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
import geo,ingest
import numpy as np


class ArchiveInput(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.acc='GSE888812'
        self.tar=self.acc+'_RAW.tar'
        self.sid=['GSM712303','GSM712301']
        self.names=[s+'_sample.txt.gz' for s in self.sid]
        self.ann=[f'ftp://ftp.ncbi.nlm.nih.gov/geo/samples/{s[:-3]}nnn/{s}/suppl/{n}' for s,n in zip(self.sid,self.names)]
        self.header=(f'!Series_geo_accession\t{self.acc}\n!Series_supplementary_file\t{geo._base(self.acc)}suppl/{self.tar}\n'
                     '!Sample_title\tOther\tFirst\n!Sample_geo_accession\t'+'\t'.join(self.sid)+'\n'
                     '!Sample_characteristics_ch1\tgenotype: B\tgenotype: A\n'
                     '!Sample_characteristics_ch1\tcell type: groupX\tcell type: groupX\n'
                     '!Sample_supplementary_file_1\t'+'\t'.join(self.ann)+'\n'
                     '!Sample_data_processing\t'+'\t'.join(['Supplementary files format and content: raw gene counts']*2)+'\n')
        self.a='gene_id\tOther\ng1\t1\ng2\t2\ng3\t3\n'
        self.b='gene_id\tFirst\rg2\t8\rg3\t9\rg1\t5\r'

    def raw(self,files):
        out=io.BytesIO()
        with tarfile.open(fileobj=out,mode='w') as t:
            for name,data in files:
                m=tarfile.TarInfo(name)
                if data is None:
                    m.type=tarfile.SYMTYPE
                    m.linkname='other'
                    t.addfile(m)
                else:
                    m.size=len(data)
                    t.addfile(m,io.BytesIO(data))
        return out.getvalue()

    def files(self):
        return [(self.names[0],gzip.compress(self.a.encode('utf8'))),
                (self.names[1],gzip.compress(self.b.encode('utf-16')))]

    def get(self,files=None):
        buf=self.raw(self.files() if files is None else files)
        def fetch(url,p):
            self.assertTrue(url.startswith(geo._base(self.acc)))
            p.write_bytes(buf if url.endswith(self.tar) else gzip.compress(self.header.encode()))
        with patch.object(geo,'_fetch',side_effect=fetch):
            return geo.acquire(self.acc,self.root)

    def test_mixed_encoding_and_permuted_rows(self):
        m,s,h=self.get()
        self.assertEqual(h,'counts')
        x=ingest.load(m,s)
        self.assertEqual(x['samples'],self.sid[::-1])
        self.assertEqual([r['group'] for r in x['records']],['A','B'])
        self.assertEqual(x['records'][0]['cell_type'],'groupX')
        np.testing.assert_array_equal(x['X'],[[5,1],[8,2],[9,3]])
        self.assertEqual(geo.acquire(self.acc,self.root,offline=True),(m,s,h))
        manifest=json.loads((self.root/(self.acc+'.manifest.json')).read_text('utf8'))
        self.assertEqual(manifest['matrix']['derived_from'],manifest['archive']['sha256'])
        self.assertEqual(manifest['members'][0]['encoding'],'utf-16')

    def test_declared_counts_with_fractional_values(self):
        self.a=self.a.replace('g2\t2','g2\t2.3')
        m,s,h=self.get()
        self.assertEqual(h,'unknown')
        self.assertEqual(ingest.load(m,s)['X'][1,1],2.3)

    def test_ambiguous_or_bad_files_not_cached(self):
        a,b=self.files()
        for files in ([a],[a,a,b],[a,('../'+b[0],b[1])],[a,(b[0],None)],[a,(b[0],b[1][:-1])],
                      [a,('GSM712302_sample.txt.gz',b[1])]):
            with self.subTest(case=[i[0] for i in files]),self.assertRaises(ValueError):
                self.get(files)
            self.assertFalse(list(self.root.iterdir()))

    def test_inconsistent_gene_keys_and_sample_labels(self):
        for wrong in ('gene_id\tOther\ng1\t2\ng2\t4\ng3\t6\n',self.b.replace('g3','g2'),
                      self.b.replace('g2','g5'),self.b.replace('\t9','\tNA'),self.b.replace('gene_id','pval')):
            with self.assertRaises(ValueError):
                self.get([self.files()[0],(self.names[1],gzip.compress(wrong.encode()))])
            self.assertFalse(list(self.root.iterdir()))

    def test_archive_and_joined_cache_tamper(self):
        m,s,h=self.get()
        for p in (m,self.root/self.tar):
            buf=p.read_bytes()
            p.write_bytes(b'!'+buf[1:])
            with self.assertRaisesRegex(ValueError,'SHA-256'):
                geo.acquire(self.acc,self.root,offline=True)
            p.write_bytes(buf)
        self.assertEqual(geo._choose([self.tar,self.acc+'_bulk.tsv.gz'],allow_probe=True),self.acc+'_bulk.tsv.gz')
        self.assertEqual(geo._choose([self.tar,self.acc+'_counts.csv.gz'],allow_probe=True),self.acc+'_counts.csv.gz')

