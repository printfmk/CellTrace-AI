"""Screen public accessions only, no local historical result table or sample annotations."""
from pathlib import Path
import csv,json,re,gzip,hashlib,datetime
root=Path(__file__).resolve().parents[1]
docs=root/'docs'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(path):return list(csv.DictReader(path.open(encoding='utf8'),delimiter='\t'))
cfg=json.loads((root/'configs/protocol.json').read_text('utf8'))
lock=root/'configs/candidates.txt'
assert sha(lock) in (docs/'candidates.lock').read_text()
assert sha(root/'configs/protocol.json') in (docs/'protocol.lock').read_text()
ordering=lock.read_text().splitlines()
es=json.loads((docs/'candidates-summary.json').read_text())['result']
ordered=[es['200'+k[3:]] for k in ordering[:3]]
assert [x['n_samples'] for x in ordered]==[2,2,6]
study=ordered[2]
key=study['accession']
incoming=root/'inputs/holdout'
original=incoming/(key+'.txt')
matrix=incoming/'raw.txt.gz'
samples=incoming/'samples.tsv'
data=original.read_text('utf-8-sig')
assert study['taxon']=='Mus musculus'
url=re.search(r'!Series_supplementary_file = (\S+)',data)[1].replace('ftp://','https://')
assert url.startswith('https://ftp.ncbi.nlm.nih.gov/geo/series/')
titles=dict(re.findall(r'!Sample_title = ([^\n]+)\n!Sample_geo_accession = (\S+)',data))
provenance=[]
readruns=rows(docs/'holdout-ena.tsv')
with gzip.open(matrix,'rt',encoding='utf-8-sig') as f:
    header=f.readline().strip().split('\t')
    selected=[k for k in header if k.lower().startswith('count.')]
    assert (root/'configs/holdout-columns.txt').read_text()==','.join(selected)
    for line in f:pass
for s in rows(samples):
    assert s['sample'] in selected and s['title'].replace('-','_')==s['sample'].split('.',1)[1]
    assert titles[s['title']]==s['accession']
    part=data.split('!Sample_geo_accession = '+s['accession'],1)[1].split('^SAMPLE',1)[0]
    assert 'treatment: '+s['condition'] in part and 'cell line: '+s['group'] in part
    r,=[r for r in readruns if r['sample_alias']==s['accession']]
    assert r['library_strategy']=='RNA-Seq' and r['scientific_name']=='Mus musculus' and r['study_accession']==study['bioproject']
    provenance.append({**s,'run':r['run_accession'],'experiment':r['experiment_accession']})
assert len(provenance)==len(set(selected))==len(readruns)
new={r['run_accession'] for r in readruns}
raw=root.parent/'02_Data/raw'
oldgeo={f.stem for f in (raw/'geo').glob('GSE*.txt') if re.fullmatch('GSE[0-9]+',f.stem)}
oldprojects=[f for f in (raw/'ena').glob('PRJNA*.tsv') if re.fullmatch('PRJNA[0-9]+',f.stem)]
oldruns=set()
for p in oldprojects:
    with p.open(encoding='utf-8-sig') as f:
        assert next(f).split('\t')[0]=='run_accession'
        for row in f:
            srr=row.split('\t',1)[0]
            if re.fullmatch('[ESD]RR[0-9]+',srr):oldruns.add(srr)
assert len(oldgeo)==len(oldprojects)==23 and not new&oldruns and key not in oldgeo
assert study['bioproject'] not in {p.stem for p in oldprojects}
report=dict(locked_order=sha(lock),source='NCBI GDS esearch and esummary, sorted GSE numeric descending; only first three needed',trials=[
  [ordered[0]['accession'],'仅 2 条且为单细胞，排除'],[ordered[1]['accession'],'仅 2 条，材料为免疫细胞，排除'],
  [key,'4T1 培养细胞，含 6 条记录，2 个处理水平，按明确列名选择 count.*。其余顺序锁定，未继续筛。']],
  original_geo='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+key+'&targ=all&form=text&view=full',
  expression=url,bioproject=study['bioproject'],ena='https://www.ebi.ac.uk/ena/portal/api/filereport?accession='+study['bioproject']+'&result=read_run&fields=study_accession,sample_accession,sample_alias,sample_title,experiment_accession,run_accession,library_strategy,scientific_name&format=tsv',
  original_sha256=sha(original),ena_sha256=sha(docs/'holdout-ena.tsv'),matrix_sha256=sha(matrix),sample_sheet_sha256=sha(samples),
  old_geo_count=len(oldgeo),old_ena_count=len(oldprojects),old_unique_runs=len(oldruns),common_runs=sorted(new&oldruns),
  scope='旧版排重仅读取原始 GEO 文件的编号、原始 ENA 首列 run_accession。与表达进程隔离。未加载旧版样本表或研究结果。',
  caveat='GEO 写 Assembly: GRCH38，但登记物种与 ENA 是 Mus musculus，矩阵为 ENSMUSG 标识。未独立核查参考组装。仅演示表达描述，不作坐标推断。两种量纲并存，先选 count. 列。样本表按标题去前缀和连字符等价，人工整理并逐列断言，非无人值守自动准入。',
  columns=provenance)
(incoming/'provenance.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),'utf8')
print(key,len(new),len(oldruns),sorted(new&oldruns),sha(matrix))
