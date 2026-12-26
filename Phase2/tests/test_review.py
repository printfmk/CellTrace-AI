"""No-network contract tests for dataset selection before numerical analysis."""
from pathlib import Path
import gzip,json,tempfile,unittest
from unittest.mock import patch
import geo,geo_review,geo_species,ingest

class Routing(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.acc='GSE970011'
        self.base=geo._base(self.acc)+'suppl/'
    def body(self,lines,names):
        rows=['!Series_geo_accession\t"'+self.acc+'"']+lines
        rows+=['!Series_supplementary_file\t"'+self.base+self.acc+'_'+n+'"' for n in names]
        return ('\n'.join(rows)+'\n').encode()
    def load(self,lines,names):
        path=self.root/'record.txt'
        path.write_bytes(self.body(lines,names))
        return geo_review.describe(self.acc,path)
    def test_mixed_no_preference(self):
        p=self.load([],['human_counts.csv.gz','mouse_counts.csv.gz'])
        self.assertEqual(p['code'],'choose_species')
        self.assertRaises(geo_review.Decision,geo_review.gate,p,None)
        for o in ['human','mouse']:geo_review.gate(p,o)
        self.assertRaises(ValueError,geo._choose,[f['name'] for f in p['files']],allow_probe=True)
        self.assertRaises(ValueError,geo_review.gate,p,'both')
    def test_single_cell_and_pdx_precede_species(self):
        p=self.load(['!Series_title = single-cell PDX'],['mouse_expression.csv','human_expression.csv'])
        self.assertEqual(p['code'],'single_cell')
        self.assertTrue(p['pdx'])
        self.assertRaises(geo_review.Decision,geo_review.gate,p,'mouse')
    def test_different_assays_never_pool(self):
        p=self.load(['!Sample_library_strategy\t"RNA-Seq"\t"ATAC-seq"'],['RAW.tar'])
        self.assertEqual(p['code'],'multiome')
        self.assertRaises(geo_review.Decision,geo_review.gate,p,None)
    def test_de_vs_archive(self):
        for tag in ['treated_vs_control_DE_all.txt.gz','DESeq2_Wald.csv','markers.tsv','up_DEGs.txt','edgeR.txt','limma.tsv','results.csv']:
            stat=self.acc+'_'+tag
            raw=self.acc+'_RAW.tar'
            self.assertEqual(geo._choose([stat,raw],allow_probe=True),raw)
            self.assertRaises(ValueError,geo._choose,[stat],allow_probe=True)
    def test_unknown_and_oversize_never_get(self):
        for n in [-1,0,ingest.MAX_FILE+1]:
            with patch.object(geo,'_head',return_value=n),patch.object(geo.urllib.request,'build_opener') as get:
                self.assertRaises(ValueError,geo._fetch,self.base+self.acc+'_RAW.tar',self.root/'x')
                get.assert_not_called()
    def test_super_series_preflight_and_offline(self):
        calls=[]
        def download(url,f):
            calls.append(url)
            self.assertNotIn('/suppl/',url)
            f.write_bytes(gzip.compress(self.body(['!Series_relation = SuperSeries of: GSE970099'],['RAW.tar'])))
        with patch.object(geo,'_fetch',side_effect=download),patch.object(geo,'_head',return_value=1<<31),patch.object(geo,'_summarize_children'):
            for offline in (False,True):
                with self.assertRaises(geo_review.Decision) as err:geo.acquire(self.acc,self.root,offline=offline)
                p=err.exception.plan
                self.assertEqual(p['children'],['GSE970099'])
                self.assertTrue(p['files'][0]['over_limit'])
        self.assertEqual(len(calls),1)
    def test_platform_specific_copy_needs_unambiguous_taxa(self):
        p=self.root/'sample.txt'
        for sample,mixed in [('10090',False),('10090\t9606',True),('',True)]:
            p.write_text('!Series_sample_taxid\t9606\t10090\n!Sample_platform_id\tGPL1\n!Sample_taxid_ch1\t'+sample+'\n')
            self.assertEqual(geo_species.is_mixed(p),mixed)
    def test_old_auto_mouse_cache_is_rejected(self):
        raw=self.root/(self.acc+'_mouse_counts.txt')
        raw.write_text('gene\tS1\tS2\ng\t1\t2\n')
        meta=self.root/(self.acc+'_series_matrix.txt.gz')
        meta.write_bytes(gzip.compress(self.body([],['mouse_counts.txt','human_counts.txt'])))
        info=dict(accession=self.acc,schema=1,unit_hint='counts',matrix=geo._entry(raw,self.base+raw.name),
                  metadata=geo._entry(meta,geo._base(self.acc)+'matrix/'+meta.name))
        (self.root/(self.acc+'.manifest.json')).write_text(json.dumps(info))
        with self.assertRaises(geo_review.Decision):geo.acquire(self.acc,self.root,offline=True)

