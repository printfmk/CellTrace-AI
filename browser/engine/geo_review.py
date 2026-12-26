"""GEO record routing. Only structural fields and file roles are used before data transfer."""
from __future__ import annotations
import csv, re
from collections import Counter
from urllib.parse import urlsplit
if __package__:
    from . import ingest
else:
    import ingest

DE = re.compile(r'(?:^|[_.-])(?:DE|DEGs?|DESeq2?|differential|diffexp|diff|edgeR|limma|Wald|results?|padj|markers?|logFC|enrichment|GSEA)(?=$|[_.-])',re.I)
SINGLE=re.compile(r'(?:single[ -]?(?:cells?|nucle(?:us|i))|(?:^|[^a-z])(?:sc|sn)[- _]?rna(?:[-_ ]?seq)?(?:$|[^a-z]))',re.I)
MULTI=re.compile(r'\bmulti[- ]?om(?:e|ic|ics)\b|(?:sn|sc)?atac[ -]*(?:\+|and|with)',re.I)
def species(name):
    marks=[k for k,pattern in (('mouse','mouse|mus|mm10|mm39|grcm3[89]'),('human','human|hg19|hg38|grch3[78]'))
           if re.search(r'(?:^|[_.-])(?:'+pattern+r')(?=$|[_.-])',name,re.I)]
    return marks[0] if len(marks)==1 else ''

def describe(acc,path):
    keys={'Series_geo_accession','Series_title','Series_type','Series_platform_id','Series_relation','Series_sample_id',
          'Sample_geo_accession','Sample_library_strategy','Sample_title','Sample_organism_ch1','Sample_platform_id'}
    fields={k:[] for k in keys}
    files=set()
    with ingest._open(path) as (_,lines):
        for line in lines:
            if not line.startswith(('!Series_', '!Sample_')):continue
            key=re.split(r'[\s=]',line[1:],maxsplit=1)[0]
            if key not in keys and not key.startswith('Series_supplementary_file'):continue
            vals=next(csv.reader([line],delimiter='\t'))[1:] if '\t' in line else [line.partition('=')[2].strip()]
            if key in keys:
                fields[key].extend(vals)
            else:
                for v in vals:
                    u=urlsplit(v)
                    name=u.path.split('/')[-1]
                    if (u.scheme in ('https','ftp') and u.netloc=='ftp.ncbi.nlm.nih.gov' and not u.query and not u.fragment and
                        u.path==f'/geo/series/{acc[:-3]}nnn/{acc}/suppl/{name}' and name.startswith(acc+'_')
                        and re.fullmatch(r'[a-zA-Z0-9_.+-]{1,180}',name)):files.add(name)
    series=set(fields['Series_geo_accession'])
    if series and series!={acc}:raise ValueError('GEO 元数据与请求的系列不一致。')
    title=' '.join(fields['Series_title'])
    children=sorted({m[1] for r in fields['Series_relation'] if (m:=re.fullmatch(r'SuperSeries of:\s*(GSE[1-9]\d{0,8})',r,re.I))})
    types=sorted(set(fields['Series_type']))
    species_set=sorted(set(fields['Sample_organism_ch1'])-{''})
    assays=Counter(fields['Sample_library_strategy'])
    samples=set(fields['Sample_geo_accession'] or fields['Series_sample_id'])-{''}
    text=title+' '+' '.join(fields['Sample_title'])
    taxa=sorted({species(n) for n in files if not DE.search(n)}-{''})
    single=bool(SINGLE.search(text))
    multi=bool(MULTI.search(title) or (any('atac' in x.lower() for x in assays) and any('rna' in x.lower() for x in assays)))
    code,reason='ready',''
    if children or re.search(r'\bSuperSeries\b',title,re.I):
        code,reason='super_series','这是 SuperSeries。各子研究的平台或检测方式不同，请单独选择子研究。'
    elif multi:
        code,reason='multiome','登记为多组学数据。RNA 和染色质可及性不能合并成 bulk 表达样本。请先独立完成各模态质控和按生物样本汇总。'
    elif single:
        code,reason='single_cell','这是单细胞或单核项目。细胞不能作为独立生物重复。请按物种与生物样本核对后导入独立汇总的表达矩阵。'
    elif any('profiling by array' in x.lower() or 'genome binding' in x.lower() for x in types) or (assays and not any('rna' in k.lower() for k in assays)):
        code,reason='unsupported_assay','该检测方式需要独立流程，当前 bulk RNA-seq 入口停止分析。'
    elif len(taxa)>1 or {'Mus musculus','Homo sapiens'}.issubset(species_set):
        code,reason='choose_species','同时存在人鼠信息。请按基因参考物种选择矩阵，另一物种的矩阵不会参与本次计算。'
    elif len(species_set)>1:
        code,reason='mixed','登记含多个物种，无法安全自动合并。'
    return dict(accession=acc,title=title[:500],samples=len(samples),platforms=sorted(set(fields['Series_platform_id'])),
                sample_platforms=sorted(set(fields['Sample_platform_id'])),
                types=types,organisms=species_set,assays=dict(assays),children=children,code=code,reason=reason,
                species_choices=taxa if code=='choose_species' else [],pdx=any('pdx' in f.lower() for f in files) or 'pdx' in title.lower(),
                files=[dict(name=n,species=species(n),role=('differential' if DE.search(n) else
                       'archive' if n.endswith('_RAW.tar') else 'annotation' if re.search('celltype|annotation|metadata',n,re.I)
                       else 'candidate')) for n in sorted(files)])
class Decision(ValueError):
    def __init__(self,plan):
        self.plan=plan
        names='、'.join(plan['children'] or plan['species_choices'])
        super().__init__(plan['reason']+(' '+names if names else '')+(' '+plan.get('size_note','') if plan.get('size_note') else ''))
def gate(plan,organism):
    if organism and organism not in ('mouse','human'):raise ValueError('物种选择无效。')
    if plan['code']=='choose_species' and organism in plan['species_choices']:return
    if plan['code']!='ready':raise Decision(plan)
    if organism:raise ValueError('只有明确提供两种物种矩阵的项目可使用物种选择。')

