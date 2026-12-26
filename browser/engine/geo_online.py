"""Browser-side validation of a GEO series before reading any expression attachment."""
from pathlib import Path
import csv,re,json,gzip,hashlib
import geo_review,ingest
from collections import Counter
EXCLUDE=re.compile(r'(?:^|[_.-])(?:pvalues?|pval|fdr|adjp|significant|contrast|summary|fc|foldchange|normalizedDE|comparisons?|deseq2?|volcano|atac|chip|peaks?|mirna|annotation|sampleinfo|phenotype|celltype|bedpe|clusters?|seurat|rpkm)(?=$|[_.-])',re.I)
def scale(name):
    stem=name.lower()
    if re.search(r'(?:^|[_.-])log(?:2|10)?',stem):return 'log'
    if re.search(r'normaliz|normalis|scaled|vst|rlog|transformed|adjusted|batchcorrect|corrected|normcounts|(?:^|[_.-])norm[_.-]',stem):return 'unknown'
    choices=[k for k,p in [('counts',r'counts?(?:[_.-]|$)'),('fpkm','fpkm'),('tpm','tpm'),('rpm',r'(?:^|[_.-])rpm(?:[_.-]|$)')] if re.search(p,stem)]
    return choices[0] if len(choices)==1 else 'unknown'
def recover(rows):
    # Fall back only to an explicitly registered characteristic with adequate coverage.
    for field,keys in [('group',('immunophenotype','tissue','cell_type')),('condition',('development','time_point')),('unit',('donor_id',))]:
        if any(r[field] or r['conflict'] for r in rows):continue
        for key in keys:
            values=[r.get(key,'').strip() for r in rows]
            c=Counter(values)
            if any(v.casefold() in ('','na','n/a','unknown','not provided','-','none','not available') for v in values):continue
            if field=='unit':
                if not all(re.fullmatch(r'(?=[A-Za-z0-9_.-]*\d)[A-Za-z0-9_.-]{1,60}',v) for v in values):continue
            elif not (2<=len(c)<=8 and all(n>=2 for n in c.values())):continue
            for row,value in zip(rows,values):
                row[field]=value
                row['evidence']+=' | GEO '+key+' → '+field+'='+value
            break
    for row in rows:
        m=re.fullmatch(r'([A-Za-z][A-Za-z0-9-]*)\s+rep(?:licate)?\s+(\d+)',row['title'],re.I)
        if m and m[2]==row['replicate'] and not row['matrix_id'] and not row['conflict']:
            row['matrix_id']=m[1]+'_'+m[2]
            row['evidence']+=' | title + replicate → '+row['matrix_id']
def describe(acc,source):
    if not re.fullmatch(r'GSE[1-9]\d{0,8}',acc):raise ValueError('GSE 编号无效。')
    path=Path('assets')/source
    rows=[];series=set();n=0;declared=set()
    with ingest._open(path) as (_,lines):
        for line in lines:
            if line.startswith('!series_matrix_table_begin'):break
            # A family SOFT series lists accessions before the platform and sample blocks.
            # Stop at the next entity if it already exceeds the browser cohort limit.
            if line.startswith('!Series_sample_id = '):
                declared.add(line.partition('=')[2].strip())
            if line.startswith(('^SAMPLE = ','^PLATFORM = ')) and len(declared)>96:break
            n+=len(line)
            if n>24*1024**2:raise ValueError('登记文本过大，未继续下载表达附件。')
            if line.startswith('!Series_geo_accession'):
                series.add(line[len('!Series_geo_accession'):].strip(' \t=\r\n"'))
            if line.startswith(('!Series_','^SERIES = ','^SAMPLE = ')) or (line.startswith('!Sample_') and re.split(r'[\s=]',line[8:],maxsplit=1)[0] in ingest._FIELDS|{'library_strategy','platform_id','organism_ch1'}):
                if not line.startswith('!Series_contact'):rows.append(line)
    if series!={acc}:raise ValueError('返回数据与请求的 GSE 编号不一致，已停止。')
    subset=path.with_name(acc+'_registry.txt')
    subset.write_text(''.join(rows),'utf8')
    try:plan=geo_review.describe(acc,subset)
    finally:subset.unlink(missing_ok=True)
    plan.update(eligible=[],reference='',species_choices=[])
    def stop(reason):plan.update(code='blocked',reason=reason)
    if len(declared)>96 and plan['code']!='super_series':
        plan['samples']=len(declared)
        stop('本系列登记 '+str(len(declared))+' 个样本。浏览器版最多支持 96 个样本，未请求表达附件。')
    if plan['code']=='ready':
        if not 2<=plan['samples']<=96:stop('本系列登记 '+str(plan['samples'])+' 个样本。浏览器版支持 2 至 96 个样本，未请求表达附件。')
        elif len(plan['platforms'])>1 or len(plan['sample_platforms'])>1:stop('该系列包含多个平台，请核实平台后通过本地文件入口分别导入。')
        elif len(plan['organisms'])!=1:stop('无法确认单一物种，未请求表达附件。')
        elif {v.casefold() for v in plan['assays']}!={'rna-seq'} or sum(plan['assays'].values())!=plan['samples']:stop('未确认所有样本均为 RNA-Seq，已停止自动导入。')
    elif plan['code']=='choose_species':
        stop('检测到人鼠混合数据，联网入口暂停。已内置的分物种示例可切回“优先内置”后单独选择。')
    if plan['code']=='ready':
        plan['reference']={'Homo sapiens':'GRCh38.p13','Mus musculus':'GRCm39'}.get(plan['organisms'][0],'')
        for item in plan['files']:
            name=item['name']
            if item['role']!='candidate':continue
            if not re.search(r'\.(?:(?:tsv|csv|txt|tab)(?:\.gz)?|xlsx)$',name,re.I) or '..' in name or EXCLUDE.search(name):
                item['role']='excluded';continue
            tag=item['species']
            if tag and tag!={'Homo sapiens':'human','Mus musculus':'mouse'}.get(plan['organisms'][0]):
                item['role']='excluded';continue
            item['unit']=scale(name)
            item['named']=item['unit']!='unknown' or bool(re.search('matrix|expression',name,re.I))
            plan['eligible'].append(item)
        safe=[ln for ln in rows if ln.startswith('^SAMPLE = ') or ln.startswith('!Sample_') and re.split(r'[\s=]',ln[8:],maxsplit=1)[0] in ingest._FIELDS]
        meta=path.with_name(acc+'_live_metadata.txt.gz')
        meta.write_bytes(gzip.compress(''.join(safe).encode('utf8'),mtime=0))
        reg=ingest.metadata_rows(meta)
        if len(reg)!=plan['samples'] or len({r['accession'] for r in reg})!=len(reg) or any(not re.fullmatch('GSM[0-9]+',r['accession']) for r in reg) or (declared and declared!={r['accession'] for r in reg}):
            raise ValueError('登记表的样本编号不完整或重复，已停止。')
        plan['registered_ids']=[r['accession'] for r in reg]
        plan['metadata']={'file':meta.name,'bytes':meta.stat().st_size,'sha256':hashlib.sha256(meta.read_bytes()).hexdigest()}
    return json.dumps(plan,ensure_ascii=False)

