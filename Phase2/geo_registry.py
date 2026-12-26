"""GEO public registry and small file inventories. No read access to archive contents."""
from __future__ import annotations
import csv, hashlib, re, urllib.error, urllib.request, time
from http.client import HTTPException
from datetime import datetime, timezone

class RegistryError(ValueError):
    def __init__(self,msg,code=422):
        self.code=code
        super().__init__(msg)

class FixedURL(urllib.request.HTTPRedirectHandler):
    def redirect_request(self,*args):
        return None

def address(acc,kind):
    if not re.fullmatch(r'GSE[1-9][0-9]{0,8}',acc):raise RegistryError('请输入合法的 GSE 编号。',400)
    if kind=='list':return f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/suppl/filelist.txt'
    if kind not in ('self','gsm'):raise RegistryError('仅允许查询系列与样本登记。',400)
    return f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ={kind}&form=text&view=brief'

def retrieve(acc,kind):
    url=address(acc,kind)
    cap=(4 if kind=='gsm' else 1)*1024**2
    req=urllib.request.Request(url,headers={'Accept-Encoding':'identity','User-Agent':'CellTrace-Team/2.1.2 GEO'})
    try:
        with urllib.request.build_opener(FixedURL()).open(req,timeout=12) as f:
            if f.status!=200 or f.url!=url:raise RegistryError('GEO 登记地址与请求不符。')
            if f.headers.get_content_type() not in ('geo/text','text/plain','application/octet-stream') or f.headers.get('Content-Encoding','identity').lower()!='identity':
                raise RegistryError('GEO 返回了网页或非文本信息，无法确认公开登记，请稍后重试。',502)
            n=f.headers.get('Content-Length')
            if n is not None and (not n.isdecimal() or not 0<int(n)<=cap):raise RegistryError('公开登记大小超出限制。')
            # Query endpoints use chunked transfer. Only small registry requests may omit length.
            data=bytearray()
            start=time.monotonic()
            while len(data)<=cap:
                part=f.read1(min(65536,cap+1-len(data)))
                if not part:break
                data.extend(part)
                if time.monotonic()-start>20:raise RegistryError('读取公开登记超时。',504)
            if not data or len(data)>cap or (n is not None and int(n)!=len(data)):
                raise RegistryError('公开登记过大或传输不完整，未继续。')
            text=data.decode('utf-8-sig')
    except urllib.error.HTTPError as err:
        err.close()
        if err.code==404:raise RegistryError(f'{acc} 的公开登记或附件清单暂不可用，请检查编号和公开状态。',404) from None
        if err.code==429:raise RegistryError('NCBI 正在限流，请稍后重试。',429) from None
        raise RegistryError(f'GEO 登记接口返回 HTTP {err.code}，请稍后重试。',502) from None
    except (OSError,UnicodeError,HTTPException) as e:
        raise RegistryError('暂时无法读取 GEO 公开登记，请检查网络后重试。',502) from e
    return text,dict(url=url,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),retrieved_utc=datetime.now(timezone.utc).isoformat(timespec='seconds'))

def values(lines,key):
    return [line.split(' = ',1)[1].strip() for line in lines if line.startswith('!'+key+' = ')]

def series(acc,text):
    lines=text.splitlines()
    if not lines or [s for s in lines if s.startswith('^')]!=['^SERIES = '+acc] or values(lines,'Series_geo_accession')!=[acc]:
        raise RegistryError(f'{acc} 的标准登记文件暂不可用，备用接口也未返回匹配的公开记录。请核对编号和公开状态。')
    if not any(s.startswith('Public on ') for s in values(lines,'Series_status')):raise RegistryError('无法确认系列已公开。')
    ids=values(lines,'Series_sample_id')
    if len(ids)!=len(set(ids)) or not all(re.fullmatch('GSM[1-9][0-9]*',g) for g in ids):raise RegistryError('系列中存在重复或无效的 GSM 编号。')
    keep=[s for s in lines if re.match(r'^(?:\^SERIES|!Series_(?:title|status|geo_accession|type|sample_id|relation|platform_id|supplementary_file(?:_\d+)?)) = ',s)]
    return ids,keep

def samples(acc,ids,text):
    if not text.startswith('^SAMPLE = '):raise RegistryError('未能取得样本登记，未推断样本关系。')
    keep=[];rows={}
    for block in re.split(r'(?m)(?=^\^)',text):
        if not block:continue
        lines=block.splitlines()
        m=re.fullmatch(r'\^SAMPLE = (GSM[1-9][0-9]*)',lines[0])
        if not m or m[1] in rows or values(lines,'Sample_geo_accession')!=[m[1]] or acc not in values(lines,'Sample_series_id'):
            raise RegistryError('样本登记重复或不属于请求的系列，已停止。')
        def one(key):
            v=values(lines,'Sample_'+key)
            return v[0] if len(v)==1 else ''
        labels=[p.partition(':')[2].strip() for p in values(lines,'Sample_characteristics_ch1')
                if p.partition(':')[0].strip().lower() in ('treatment','condition','treatment group','experimental condition')]
        rows[m[1]]=dict(sample=m[1],accession=m[1],title=one('title'),condition=labels[0] if len(set(labels))==1 else '',
                        organism=one('organism_ch1'),platform=one('platform_id'),assay=one('library_strategy'))
        keep.extend(s for s in lines if re.match(r'^(?:\^SAMPLE|!Sample_(?:title|geo_accession|source_name_ch1|characteristics_ch1|relation|library_strategy|platform_id|organism_ch1|description|data_processing)) = ',s))
    if set(rows)!=set(ids):raise RegistryError('样本列表与系列登记不完全对应，未进入分析。')
    return [rows[g] for g in ids],keep

def lookup(acc,limit=96):
    text,src=retrieve(acc,'self')
    ids,lines=series(acc,text)
    sources=[src];records=[]
    if 0<len(ids)<=limit and not any(x.lower().startswith('superseries of:') for x in values(lines,'Series_relation')):
        text,src=retrieve(acc,'gsm')
        records,more=samples(acc,ids,text)
        sources.append(src);lines.extend(more)
    return dict(accession=acc,text='\n'.join(lines)+'\n',sources=sources,records=records)

def parse_list(acc,text):
    rows=csv.reader(text.splitlines(),delimiter='\t',quoting=csv.QUOTE_NONE)
    if next(rows,[])!=['#Archive/File','Name','Time','Size','Type']:raise RegistryError('无法识别 GEO 归档清单。')
    data=[r for r in rows if r]
    if not data or any(len(r)!=5 or not re.fullmatch('[1-9][0-9]{0,14}',r[3]) for r in data):raise RegistryError('归档清单不完整。')
    if data[0][:2]!=['Archive',acc+'_RAW.tar'] or data[0][4]!='TAR':raise RegistryError('归档清单与系列编号不一致。')
    size=int(data[0][3]);members=data[1:]
    if not members or any(r[0]!='File' for r in members) or sum(int(r[3]) for r in members)>size:raise RegistryError('归档成员或文件大小无法确认。')
    tracks={}
    for _,name,_,_,kind in members:
        m=re.fullmatch(r'(GSM[1-9][0-9]*)_[A-Za-z0-9_.+-]{1,220}\.(bw|bigwig)',name,re.I)
        if not m or kind.upper() not in ('BW','BIGWIG') or m[1] in tracks or '..' in name:return None
        tracks[m[1]]=name
    return dict(bytes=size,tracks=tracks)

def inventory(acc,ids):
    if not ids:return None
    text,src=retrieve(acc,'list')
    info=parse_list(acc,text)
    if not info or set(info['tracks'])!=set(ids) or len(ids)!=len(info['tracks']):return None
    info['source']=src
    n=len(info['tracks'])
    info['reason']=f'归档清单列出 {n} 个 BigWig（.bw）信号轨道，与 {n} 个 GSM 逐一对应。这些文件记录基因组位置上的信号，不能直接当作基因 × 样本表达矩阵。'
    info['size_note']=f'归档 {info["bytes"]/1048576:.1f} MiB，未下载归档。'
    return info

def allowed_id_list(acc,meta,ingest):
    ids=[r['accession'] for r in ingest.metadata_rows(meta)]
    return ids if len(set(ids))==len(ids) and all(re.fullmatch('GSM[1-9][0-9]*',g) for g in ids) else []

def annotate(acc,records):
    try:
        info=inventory(acc,[r['accession'] for r in records])
    except (RegistryError,csv.Error):
        return None
    if info:
        for row in records:row['track_file']=info['tracks'][row['accession']]
    return info

