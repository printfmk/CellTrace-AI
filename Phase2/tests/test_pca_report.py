"""Plotting may use only recorded metadata, and only after the coordinates are fixed."""
from copy import deepcopy
from pathlib import Path
import tempfile
import unittest
from xml.etree import ElementTree as ET
import report

def draw(records, export=None, plotted=None):
    rows=[dict({'id':str(i),'sample':f'sample{i}','status':'matched'},**r)
          for i,r in enumerate(records)]
    pcs=[dict(id=str(i),pc1=i,pc2=i%2) for i in (plotted if plotted is not None else reversed(range(len(rows))))]
    data={'pcs':pcs,'variance':[.4,.2]}
    before=deepcopy((data,rows))
    svg,legend=report.chart(data,rows,export)
    assert (data,rows)==before
    return ET.fromstring(svg),legend

def points(svg):
    return {a.get('href'):a.find('{*}circle').attrib for a in svg.findall('.//{*}a')}

class PcaReport(unittest.TestCase):
    def test_two_conditions_empty_group_export_and_reversed_order(self):
        rows=[{'group':' ','condition':'A' if i<8 else 'B'} for i in range(14)]
        with tempfile.TemporaryDirectory() as td:
            f=Path(td)/'pca.svg'
            svg,legend=draw(rows,f)
            saved=ET.parse(f).getroot()
        self.assertEqual(svg.get('data-color-by'),'condition')
        self.assertEqual(points(svg),points(saved))
        for label in ['按处理条件（condition）着色','A (n=8)','B (n=6)']:
            self.assertIn(label,legend)
            self.assertIn(label,''.join(saved.itertext()))
        dots=points(svg)
        self.assertNotEqual(dots['#r1']['fill'],dots['#r14']['fill'])
        for i in range(1,15):
            self.assertEqual(dots[f'#r{i}']['fill'],dots['#r1' if i<=8 else '#r14']['fill'])
        self.assertNotIn('未确认',legend)

    def test_varying_condition_beats_constant_group(self):
        svg,_=draw([dict(group='line',condition=c) for c in ('a','b')])
        self.assertEqual(svg.get('data-color-by'),'condition')

    def test_varying_group_wins_tie_with_condition(self):
        svg,legend=draw([dict(group='g1',condition='t1'),dict(group='g2',condition='t2')])
        self.assertEqual(svg.get('data-color-by'),'group')
        self.assertIn('g1 (n=1)',legend)
        self.assertNotIn('t1',legend)

    def test_no_per_point_mixing_or_unverified_assignment(self):
        rows=[dict(group='g1'),dict(group='g2'),dict(group='',condition='other'),
              dict(status='ambiguous',group='g1'),dict(status='unmatched',group='g1')]
        svg,legend=draw(rows)
        self.assertIn('未提供分组 (n=1)',legend)
        self.assertIn('映射有歧义 (n=1)',legend)
        self.assertIn('未匹配 (n=1)',legend)
        self.assertNotIn('other',legend)
        self.assertEqual(len({v['fill'] for v in points(svg).values()}),5)

    def test_plot_subset_not_entire_sheet(self):
        svg,legend=draw([dict(group='a',condition='diet1'),dict(group='a',condition='diet2'),
                         dict(group='b',condition='diet2')],plotted=[1,0])
        self.assertEqual(svg.get('data-color-by'),'condition')
        self.assertIn('diet2 (n=1)',legend)

    def test_matched_unlabelled_does_not_imply_unmatched(self):
        svg,legend=draw([dict(batch='b1'),dict(batch='b2')])
        self.assertEqual(svg.get('data-color-by'),'none')
        self.assertIn('未提供分组信息 (n=2)',legend)
        self.assertNotIn('未匹配',legend)

    def test_scenario_and_escaped_labels(self):
        svg,legend=draw([dict(group='<x & y>',scenario='provisional'),dict(group='z')])
        self.assertIn('含假设映射',legend)
        self.assertIn('&lt;x &amp; y&gt;',legend)
        self.assertIn('假设映射',svg.get('aria-label'))

