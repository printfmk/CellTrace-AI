"""Join registered GEO expression tables by GSM and exact gene or transcript ID."""
from __future__ import annotations
import csv
import gzip
import hashlib
import io
import math
import re
import tarfile
from array import array
from collections import defaultdict
from urllib.parse import urlsplit

if __package__:
    from . import ingest
else:
    import ingest

_LIMIT = 32 << 20
_TYPES = {"count":"counts","counts":"counts","rawcounts":"counts","readcount":"counts",
          "readcounts":"counts","fpkm":"fpkm","tpm":"tpm","rpm":"rpm"}
_SALMON = ["Name", "Length", "EffectiveLength", "TPM", "NumReads"]


def _declarations(meta):
    """Read GEO sample-file records solely to check membership, never as URLs to request."""
    ids, links, declarations = [], [], []
    current = None
    with ingest._open(meta) as (first, lines):
        for line in lines:
            if line.startswith('^'):
                current = line.partition('=')[2].strip() if line.startswith('^SAMPLE = ') else None
                if current:
                    ids.append(current)
                continue
            if not line.startswith(('!Sample_geo_accession','!Sample_supplementary_file','!Sample_data_processing')):
                continue
            if '\t' in line and not first.startswith('^'):
                key,*values = next(csv.reader([line], delimiter='\t'))
                if key == '!Sample_geo_accession':
                    ids = values
                elif key.startswith('!Sample_supplementary_file'):
                    links.append((None,values))
                else:
                    declarations.append((None,values))
            elif current:
                key,_,v = line.partition('=')
                if key.startswith('!Sample_supplementary_file'):
                    links.append((current,[v.strip()]))
                elif key.startswith('!Sample_data_processing'):
                    declarations.append((current,[v.strip()]))
    if not 2 <= len(ids) <= 256 or len(set(ids))!=len(ids) or any(not re.fullmatch(r'GSM[1-9]\d*',s) for s in ids):
        raise ValueError('分样本归档需要 2 至 256 条不重复的 GSM 登记。')
    def fields(rows):
        for sid,values in rows:
            keys = [sid] if sid else ids
            if len(keys)!=len(values):
                raise ValueError('样本附件字段与登记数不符。')
            yield from zip(keys,values)
    allowed = {sid:set() for sid in ids}
    for sid,value in fields(links):
        if not value or value.upper()=='NONE':
            continue
        url=urlsplit(value)
        filename=url.path.split('/')[-1]
        if (url.scheme not in ('ftp','https') or url.netloc!='ftp.ncbi.nlm.nih.gov' or url.query or url.fragment
            or url.path != f'/geo/samples/{sid[:-3]}nnn/{sid}/suppl/{filename}' or not filename.startswith(sid+'_')):
            raise ValueError('GSM 与官方样本附件路径不一致。')
        allowed[sid].add(filename)
    asserted={sid for sid,text in fields(declarations)
              if re.match(r'(?i)^supplementary[ _]files?[ _]format[ _]and[ _]content\s*:',text)
              and re.search(r'(?i)\braw (?:gene |read )?counts?\b',text)
              and not re.search(r'(?i)\b(?:[fr]pkm|[trc]pm|normalized|log2?)\b',text)}
    salmon={sid for sid,text in fields(declarations)
            if re.search(r'\bsalmon\b',text,re.I) and re.search(r'\btranscripts?\b',text,re.I)}
    return allowed, asserted==set(ids), salmon==set(ids)


def _aliases(row):
    return {ingest._key(row.get(k,'')) for k in ('accession','title','matrix_id','srx','biosample')}-{''}


def _file_labels(expected,records):
    """A registered filename may supply a unit-tagged label if it identifies just one GSM."""
    owners=defaultdict(set)
    stems={}
    for sid,names in expected.items():
        for alias in _aliases(records[sid]):
            owners[alias].add(sid)
        if len(names)==1:
            name,=names
            stem=re.sub(r'\.(?:csv|txt|tsv|tab)(?:\.gz)?$', '',name.partition('_')[2],flags=re.I)
            if ingest._key(stem):
                stems[sid]=stem
                owners[ingest._key(stem)].add(sid)
    return {sid:stem for sid,stem in stems.items() if owners[ingest._key(stem)]=={sid}}


def _column(buf, row, name, budget, file_label, salmon_allowed):
    limit=min(_LIMIT,budget)
    if name.lower().endswith('.gz'):
        with gzip.GzipFile(fileobj=io.BytesIO(buf)) as gz:
            plain=gz.read(limit+1)
    else:
        plain=buf
    if len(plain)>limit:
        raise ValueError('单个解压样本超过 32 MiB 或样本总量超过 384 MiB。')
    enc='utf-16' if plain.startswith((b'\xff\xfe',b'\xfe\xff')) else 'utf-8-sig'
    text=plain.decode(enc)
    if '\0' in text:
        raise ValueError('样本表中发现非文本数据。')
    stream=io.StringIO(text,newline=None)
    first=stream.readline(ingest.MAX_LINE+1)
    if len(first)>ingest.MAX_LINE:
        raise ValueError('样本表头超过限制。')
    stream.seek(0)
    tab=ingest._reader(first,stream)
    header=[s.strip() for s in next(tab,[])]
    sid=row['accession']
    salmon=header==_SALMON
    if salmon:
        if not salmon_allowed:
            raise ValueError(f'{name} 缺少 GSM 附件登记或一致的 Salmon 转录本定量说明。')
        axis='transcriptid'
        scale='tpm'
        index=header.index('TPM')
    else:
        if len(header)!=2 or ingest._key(header[0]) not in ingest._GENE_HEADERS:
            raise ValueError(f'{name} 需要标识与表达值两列，或完整 Salmon 定量表头。')
        axis=ingest._key(header[0])
        index=1
        key=ingest._key(header[index])
        tag,label=ingest._expression_tag(header[index])
        scale=_TYPES.get(key,tag)
        aliases=_aliases(row)
        by_file=tag and label==file_label
        if not by_file and key not in _TYPES and key not in aliases and ingest._key(label) not in aliases:
            raise ValueError(f'{name} 表头与 {sid} 的登记信息不符。')
    values={}
    duplicates={}
    rows=0
    for n,fields in enumerate(tab,2):
        if not fields:
            continue
        rows+=1
        if len(fields)!=len(header) or rows>250000:
            raise ValueError(f'{name} 第 {n} 行列数错误或特征数超限。')
        gene=fields[0].strip()
        if not gene or len(gene)>512 or any(ord(c)<32 for c in gene):
            raise ValueError(f'{name} 第 {n} 行标识为空或不合规。')
        try:
            x=float(fields[index])
            if not math.isfinite(x):
                raise ValueError
            if salmon:
                length,effective,reads=int(fields[1]),float(fields[2]),float(fields[4])
                if length<=0 or not (0<=effective<math.inf and 0<=reads<math.inf and 0<=x<=1e6):
                    raise ValueError
        except ValueError:
            raise ValueError(f'{name} 第 {n} 行缺少有效表达值，不能将缺失补成零。') from None
        if gene in values:
            if axis not in {'genesymbol','symbol'}:
                raise ValueError(f'{name} 第 {n} 行标识重复。')
            duplicates[gene]=duplicates.get(gene,1)+1
            continue
        values[gene]=x
    # A symbol is not a stable ID. Quarantine all copies, including the first.
    for gene in duplicates:
        del values[gene]
    if len(values)<3:
        raise ValueError(f'{name} 没有足够的唯一标识行。')
    info=dict(accession=sid,member=name,sha256=hashlib.sha256(buf).hexdigest(),bytes=len(buf),
              encoding=enc,field=header[index],scale=scale,id_field=header[0],source_rows=rows,
              genes=len(values),fractional=sum(not x.is_integer() for x in values.values()),
              uncompressed=len(plain),negative=sum(x<0 for x in values.values()))
    if salmon:
        info['tpm_sum']=math.fsum(values.values())
    return values,info,duplicates


def merge(archive,metadata,out,filename_re,excluded):
    expected,raw_declared,salmon_declared=_declarations(metadata)
    records={r['accession']:r for r in ingest.metadata_rows(metadata)}
    if set(expected)!=set(records):
        raise ValueError('GSM 列表和样本元数据不一致。')
    file_labels=_file_labels(expected,records)
    columns,ledger={},{}
    genes=None
    budget=ingest.MAX_TEXT
    if archive.stat().st_size>ingest.MAX_FILE or archive.stat().st_size%512:
        raise ValueError('RAW.tar 超限或传输不完整。')
    try:
        with tarfile.open(archive,mode='r:') as tar:
            for member in tar:
                name=member.name
                sid=name.partition('_')[0]
                if (not member.isreg() or member.issparse() or not filename_re.fullmatch(name)
                        or excluded.search(name) or sid not in expected or sid in columns
                        or expected[sid] and expected[sid]!={name}):
                    raise ValueError('归档含未登记、非表达表、非普通文件或同一样本多个文件，已停止自动合并。')
                if not 0<member.size<=_LIMIT:
                    raise ValueError(f'{name} 为空或超过单样本大小限制。')
                with tar.extractfile(member) as fp:
                    buf=fp.read(member.size)
                salmon_allowed=salmon_declared and expected[sid]=={name}
                vals,info,duplicates=_column(buf,records[sid],name,budget,file_labels.get(sid),salmon_allowed)
                budget-=info['uncompressed']
                if genes is None:
                    genes=tuple(vals)
                    excluded_symbols=duplicates
                    id_key=ingest._key(info['id_field'])
                    if len(genes)*len(expected)>ingest.MAX_VALUES:
                        raise ValueError('合并矩阵超过 1600 万个观测。')
                if ingest._key(info['id_field'])!=id_key or duplicates!=excluded_symbols:
                    raise ValueError(f'{name} 标识列类型或重复符号及其次数与其他样本不一致。')
                if len(vals)!=len(genes) or any(g not in vals for g in genes):
                    raise ValueError(f'{name} 的标识集合与其他样本不一致，未补零或截断。')
                columns[sid]=array('d',(vals[g] for g in genes))
                ledger[sid]=info
    except (OSError,EOFError,tarfile.TarError,csv.Error,UnicodeError) as exc:
        raise ValueError(f'RAW.tar、样本编码或 gzip 校验失败。{exc}') from exc
    if set(columns)!=set(expected):
        raise ValueError('归档缺少登记样本，未生成不完整矩阵。')
    scales={r['scale'] for r in ledger.values()}
    if len(scales)>1:
        raise ValueError('样本表的表达量单位不同或只有部分标注，无法安全合并。')
    hint=scales.pop() or ('counts' if raw_declared else 'unknown')
    noninteger=sum(r['fractional'] for r in ledger.values())
    negative=sum(r['negative'] for r in ledger.values())
    resolution='transcript' if id_key in {'name','transcriptid'} else 'gene'
    feature='转录本' if resolution=='transcript' else '基因'
    note=f"已按 GSM 核对 {len(columns)} 个文件，按{feature}标识对齐 {len(genes):,} 行。"
    if id_key=='name':
        note+='Salmon 定量使用 TPM 列，保留完整转录本编号及版本，未汇总到基因，也未将 NumReads 视作原始计数。'
    if excluded_symbols:
        note+=f'每个样本排除 {len(excluded_symbols)} 个重复基因符号的全部 {sum(excluded_symbols.values())} 行，未按顺序配对。'
    if raw_declared and hint not in {'counts','unknown'}:
        note+=f'GEO 附件说明写明 raw counts，与表头冲突。按全部样本一致标注的 {hint.upper()} 导入，不作原始计数分析。'
    elif hint=='counts' and (noninteger or negative):
        hint='unknown'
        note+=f'标注为计数，但有 {noninteger:,} 个非整数值、{negative:,} 个负值。单位待核实，自动模式保留原值，不做计数归一化或显著性检验。'
    elif hint=='unknown':
        note+='未找到一致的单位声明，自动模式按原值描述。'
    elif id_key!='name':
        note+=f'所选表达单位来自样本列或附件说明（{hint}）。'
    ordered=sorted(expected)
    with out.open('xb') as binary, gzip.GzipFile(filename='',fileobj=binary,mode='wb',mtime=0) as gz, io.TextIOWrapper(gz,encoding='utf8',newline='') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow([resolution+'_id',*ordered])
        for i,gene in enumerate(genes):
            writer.writerow([gene,*(columns[s][i] for s in ordered)])
    return dict(unit_hint=hint,unit_evidence=note,raw_counts_declared=raw_declared,
                resolution=resolution,excluded_duplicate_symbols=excluded_symbols,
                members=[ledger[k] for k in ordered],join=f'exact GSM and {resolution} ID, identical {resolution} sets')

