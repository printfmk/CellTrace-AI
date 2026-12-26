"""GEO-only acquisition and verified offline snapshots for the independent input boundary."""
from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import shutil
import tempfile
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlsplit

if __package__:
    from . import ingest, geo_samples, geo_review, geo_species, geo_registry
else:
    import ingest, geo_samples, geo_review, geo_species, geo_registry


_HOST = "ftp.ncbi.nlm.nih.gov"
_FILE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._+-]{0,173}\.(?:csv|txt|tsv|tab)(?:\.gz)?\Z", re.I)
_BOOK = re.compile(r"[A-Za-z0-9][A-Za-z0-9._+-]{0,173}\.xlsx\Z", re.I)
_EXCLUDE = re.compile(r"(?:^|[_.-])(?:de|deg[s]?|gsea|deseq2?|diff(?:erential)?|markers?|edgeR|limma|wald|padj|diffexp|logfc|"
                      r"results?|enrichment|annotation|metadata|atac|chip|peaks?|mirna)(?=$|[_.-])", re.I)
_SCALES = {"unknown", "log", "counts", "fpkm", "tpm", "rpm"}
_MAX_SECONDS = 480
_TIMEOUT = 35


def _now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _base(acc):
    return f"https://{_HOST}/geo/series/{acc[:-3]}nnn/{acc}/"


def _hash(path):
    with path.open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def _scale(name):
    name = name.lower()
    if re.search(r"(?:^|[_.-])log(?:2|10)?", name):
        return "log"
    hints = [hint for hint, pattern in [("counts", "counts?"), ("fpkm", "fpkm"), ("tpm", "tpm"),
                                      ("rpm", r"(?:^|[_.-])rpm(?:[_.-]|$)")]
             if re.search(pattern, name)]
    return hints[0] if len(hints) == 1 else "unknown"


def _attachments(acc, path):
    """Read only the accession and series-level attachments. Never follow a URL in the text."""
    names = set()
    series = set()
    with ingest._open(path) as (_, lines):
        for line in lines:
            if line.startswith(("^SERIES = ", "!Series_geo_accession = ")):
                series.add(line.partition("=")[2].strip())
            elif line.startswith("!Series_geo_accession\t"):
                series.add(line.split("\t")[1].strip().strip('"'))
            elif line.startswith("!Series_supplementary_file"):
                values = (next(csv.reader([line], delimiter="\t"))[1:] if "\t" in line else
                          [line.partition("=")[2].strip()])
                for value in values:
                    url = urlsplit(value)
                    name = url.path.split("/")[-1]
                    if (url.netloc == _HOST and url.scheme in {"ftp", "https"} and
                            url.path == urlsplit(_base(acc)).path + "suppl/" + name and
                            not url.query and not url.fragment and name.startswith(acc + "_") and
                            ((_FILE.fullmatch(name) and not _EXCLUDE.search(name)) or name==acc+"_RAW.tar"
                             or (_BOOK.fullmatch(name) and not re.search('annotation|metadata|celltype',name,re.I)))):
                        names.add(name)
    if series != {acc}:
        raise ValueError(f"{acc} 的 GEO 系列编号与文件内容不符。")
    return sorted(names)


def _named_matrix(name):
    return _scale(name) != "unknown" or bool(re.search("expression|matrix", name, re.I))


def _choose(names, *, allow_probe=False):
    names=[s for s in names if not _EXCLUDE.search(s) or _BOOK.fullmatch(s)]
    # A workbook with statistical output can only be inspected for a separate
    # sample-level expression block. Never let it outrank an original archive.
    preferred=[s for s in names if not geo_review.DE.search(s)]
    if preferred:names=preferred
    tables=[name for name in names if not name.endswith("_RAW.tar")]
    if not tables and len(names)==1 and allow_probe:
        return names[0]
    names=tables
    eligible = [s for s in names if _named_matrix(s)]
    if allow_probe and not eligible and len(names) == 1:
        return names[0]  # provisional until content and sample IDs have been checked
    candidates = eligible
    if len(candidates) != 1:
        raise ValueError("未找到单一可确认的表达矩阵，请下载后用本地入口指定矩阵与单位。候选：" +
                         ("，".join((candidates or names)[:12]) or "无"))
    return candidates[0]


def _validate_probe(qc):
    # Filename-neutral files can also be design tables or downstream summaries.
    # Do not promote these to the verified cache based on numeric content alone.
    gene_axis = (ingest._key(qc["id_header"]) in ingest._GENE_HEADERS or
                 qc["ensembl_or_refseq_or_mgp"] >= qc["genes"] / 2)
    if not gene_axis or qc["genes"] < 3 or qc["samples"] < 2:
        raise ValueError("唯一附件缺少可核实的基因标识或有效样本列，未缓存。")
    if qc["match_counts"].get("matched", 0) != qc["samples"]:
        raise ValueError("唯一附件的数值列未能逐一对应 GEO 样本，请检查样本列名，未缓存。")


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def _head(url):
    if not re.fullmatch(r"https://ftp\.ncbi\.nlm\.nih\.gov/geo/series/GSE\d*nnn/GSE\d+/suppl/[A-Za-z0-9._+-]+",url):
        raise ValueError("只检查 GEO 官方附件的大小。")
    request=urllib.request.Request(url,method='HEAD',headers={'Accept-Encoding':'identity','User-Agent':'CellTrace-GEO/2.1'})
    with urllib.request.build_opener(_NoRedirect()).open(request,timeout=_TIMEOUT) as response:
        if response.status!=200 or response.url!=url:raise ValueError('附件长度预检响应无效。')
        return int(response.headers.get('Content-Length','-1'))


def _fetch(url, dest):
    parsed = urlsplit(url)
    brief=bool(re.fullmatch(r'https://www\.ncbi\.nlm\.nih\.gov/geo/query/acc\.cgi\?acc=GSE[1-9]\d{0,8}&targ=gse&form=text&view=full',url))
    if not brief and (parsed.scheme != "https" or parsed.netloc != _HOST or not parsed.path.startswith("/geo/series/")):
        raise ValueError("仅支持 GEO 官方 HTTPS 地址。")
    expected=None
    if '/suppl/' in parsed.path:
        expected=_head(url)
        if expected<=0:raise ValueError("无法预先确认附件大小，未请求正文。")
        if expected>ingest.MAX_FILE:raise ValueError(f"附件 {expected:,} 字节，超过 192 MiB，未请求正文。")
    limit=2<<20 if brief else ingest.MAX_FILE
    start = time.monotonic()
    opener = urllib.request.build_opener(_NoRedirect())
    request = urllib.request.Request(url, headers={"User-Agent": "CellTrace-GEO/2.1", "Accept-Encoding": "identity"})
    size = 0
    with opener.open(request, timeout=_TIMEOUT) as response, dest.open("xb") as f:
        if response.status != 200 or response.url != url:
            raise ValueError("GEO 响应状态或目标不符合下载要求。")
        length = response.headers.get("Content-Length")
        if length is not None and not 0 < int(length) <= limit:
            raise ValueError("附件为空或压缩包超过 192 MiB。")
        if response.headers.get_content_type() in {"text/html", "application/json"}:
            raise ValueError("服务器返回了网页或错误信息。")
        while True:
            chunk = response.read1(256 << 10)
            if time.monotonic() - start > _MAX_SECONDS:
                raise TimeoutError("超过 480 秒的单文件下载时限。")
            if not chunk:
                break
            size += len(chunk)
            if size > limit:
                raise ValueError("附件超过 192 MiB。")
            f.write(chunk)
    if not size or length is not None and size != int(length) or expected is not None and size!=expected:
        raise ValueError("文件为空或传输不完整。")


def _entry(path, url):
    return dict(name=path.name, bytes=path.stat().st_size, sha256=_hash(path), url=url,
                source="geo-https", recorded_utc=_now())


def _inside(root, name):
    path = root / name
    if path.is_symlink() or path.resolve().parent != root:
        raise ValueError("拒绝读取缓存目录之外的附件或链接。")
    return path


def _publish(src, dst):
    # Windows rename never replaces an existing path and works without hard-link privileges.
    if os.name == "nt":
        os.rename(src, dst)
    else:
        os.link(src, dst)


def branch(cache,organism):
    root=Path(cache).resolve()
    if not organism:return root
    if organism not in ('mouse','human'):raise ValueError('不支持的物种参数。')
    return root/organism


def _cached(acc,root,manifest,organism=None):
    try:
        if manifest.stat().st_size>512*1024:raise ValueError('缓存清单过大。')
        data=json.loads(manifest.read_text(encoding="utf-8-sig"))
        schema=data['schema']
        if data["accession"]!=acc or schema not in (1,2,3) or data['unit_hint'] not in _SCALES:
            raise ValueError('缓存清单的编号、格式或单位有误。')
        if (schema==3)!=bool(organism) or (schema==3 and data['species_check']['organism']!=organism):
            raise ValueError('物种选择与缓存不符。')
        roles=['metadata','matrix']+(['archive'] if schema==2 else ['original'] if schema==3 else [])
        paths={}
        for role in roles:
            entry=data[role]
            name=entry['name']
            section='suppl'
            derived=role=='matrix' and schema!=1
            if role=='metadata':
                if not re.fullmatch(acc+r'(?:\.txt|(?:-GPL\d+)?_series_matrix\.txt\.gz|_family\.soft\.gz)',name):
                    raise ValueError('元数据名称无效。')
                section='soft' if name.endswith('.soft.gz') else 'matrix'
            elif role=='archive':
                if name!=acc+'_RAW.tar':raise ValueError('归档名无效。')
            elif derived:
                src='archive' if schema==2 else 'original'
                if name!=acc+'_joined.tsv.gz' or entry['source']!='gene-id-join' or entry['derived_from']!=data[src]['sha256']:
                    raise ValueError('合并表及来源不一致。')
            elif not (_FILE.fullmatch(name) or _BOOK.fullmatch(name)) or not name.startswith(acc+'_'):
                raise ValueError('矩阵文件名不合规。')
            if not derived:
                if entry['source']=='geo-https':
                    if entry['url']!=_base(acc)+section+'/'+name:raise ValueError('缓存来源无效。')
                elif role=='metadata' and entry['source']=='geo-brief-pair':
                    parts=entry['parts']
                    if (name!=acc+'.txt' or entry['url']!=geo_registry.address(acc,'self') or
                        [part['url'] for part in parts]!=[geo_registry.address(acc,k) for k in ('self','gsm')] or
                        not all(re.fullmatch('[0-9a-f]{64}',part['sha256']) for part in parts)):
                        raise ValueError('备用登记来源不完整。')
                elif schema!=1 or entry['source']!='local-raw-copy':raise ValueError('未识别的缓存来源。')
            p=paths[role]=_inside(root,name)
            if not p.is_file() or not 0<p.stat().st_size==entry['bytes']<=ingest.MAX_FILE or _hash(p)!=entry['sha256']:
                raise ValueError(f'{name} 缺失、大小不符或 SHA-256 校验失败。')
        origin=paths[{1:'matrix',2:'archive',3:'original'}[schema]]
        if origin.name not in _attachments(acc,paths['metadata']):
            raise ValueError('附件未列入官方声明或属于下游结果。')
        plan=geo_review.describe(acc,paths['metadata'])
        platforms=plan['sample_platforms']
        pinned=(schema==1 and plan['code']=='choose_species' and len(platforms)==1
                and all(data[k]['source']=='local-raw-copy' for k in ('matrix','metadata'))
                and re.fullmatch(r'GPL\d+',platforms[0])
                and paths['metadata'].name==acc+'-'+platforms[0]+'_series_matrix.txt.gz'
                and len(plan['organisms'])==1
                and geo_review.species(origin.name)
                and geo_review.species(origin.name)=={'Mus musculus':'mouse','Homo sapiens':'human'}.get(plan['organisms'][0])
                and not geo_species.is_mixed(paths['metadata']))
        if not pinned:geo_review.gate(plan,organism)
        if schema==3 and any(data['species_check'][k]!=data[role]['sha256']
                            for k,role in [('matrix_sha256','original'),('metadata_sha256','metadata'),('sha256','matrix')]):
            raise ValueError('物种核验记录与原始数据不一致。')
        if organism and geo_review.species(origin.name)!=organism:raise ValueError('矩阵与选择物种不一致。')
        return paths['matrix'],paths['metadata'],data['unit_hint']
    except geo_review.Decision:raise
    except (KeyError, TypeError, OSError, ValueError) as e:
        raise ValueError(f'{acc} 缓存无效，请检查清单或改用空目录下载。{e}') from e


def _brief_url(acc):
    return 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+acc+'&targ=gse&form=text&view=full'


def _summarize_children(plan,tmp):
    from concurrent.futures import ThreadPoolExecutor
    def one(child):
        try:
            p=tmp/(child+'.txt')
            _fetch(_brief_url(child),p)
            details=geo_review.describe(child,p)
            return dict(accession=child,types=details['types'],title=details['title'],samples=details['samples'],
                        source=_entry(p,_brief_url(child)))
        except (ValueError,OSError):
            return dict(accession=child,types=[],title='子研究详情暂不可用')
    if plan['children']:
        with ThreadPoolExecutor(max_workers=3) as pool:
            plan['substudies']=list(pool.map(one,plan['children'][:12]))


def _record_stop(root,meta,url,plan,tmp):
    # The decision cache contains only metadata, never a result or expression matrix.
    acc=plan['accession']
    folder=root/'catalog'/acc
    folder.mkdir(parents=True,exist_ok=True)
    plan['metadata']=_entry(meta,url)
    for item in plan['files'][:15]:
        if item['role']!='archive':continue
        try:
            size=_head(_base(acc)+'suppl/'+item['name'])
            if size<=0:raise ValueError
            item.update(bytes=size,over_limit=size>ingest.MAX_FILE,method='HEAD')
            plan['size_note']=f"归档 {size:,} 字节（{size/2**20:.1f} MiB），"+('超过 192 MiB 限制，' if size>ingest.MAX_FILE else '')+'未下载正文。'
        except (ValueError,OSError):
            item['method']='HEAD failed'
            plan['size_note']='未能确认归档大小，已停止下载。'
    _summarize_children(plan,tmp)
    plan['reviewed_utc']=_now()
    for obj in [plan['metadata']]+[v['source'] for v in plan.get('substudies',[]) if v.get('source')]:
        path=_inside(folder,obj['name'])
        if not path.exists():shutil.copyfile(tmp/obj['name'],path)
        if _hash(path)!=obj['sha256']:raise ValueError('目录元数据与先前缓存不一致，请另用空缓存目录。')
    p=tmp/'catalog.json'
    p.write_text(json.dumps(plan,ensure_ascii=False,indent=2),'utf8')
    target=_inside(folder,'catalog.json')
    if not target.exists():_publish(p,target)


def _stopped(root,acc):
    folder=root/'catalog'/acc
    p=_inside(folder,'catalog.json')
    if not p.exists():return None
    try:
        if p.stat().st_size>1<<20:raise ValueError
        plan=json.loads(p.read_text('utf8'))
        name=plan['metadata']['name']
        if name not in (acc+'.txt', acc+'_family.soft.gz', acc+'_series_matrix.txt.gz'):raise ValueError
        meta=_inside(folder,name)
        if _hash(meta)!=plan['metadata']['sha256']:raise ValueError
        verified=geo_review.describe(acc,meta)
        if any(verified[k]!=plan[k] for k in ('code','accession','platforms','children','species_choices','samples','organisms','assays','types')):raise ValueError
        if [(f['name'],f['role'],f['species']) for f in verified['files']]!=[(f['name'],f['role'],f['species']) for f in plan['files']]:raise ValueError
        for study in plan.get('substudies',[]):
            child=study['accession']
            if child not in verified['children']:raise ValueError
            if 'source' not in study:continue
            path=_inside(folder,child+'.txt')
            if _hash(path)!=study['source']['sha256']:raise ValueError
            record=geo_review.describe(child,path)
            if any(record[k]!=study[k] for k in ('samples','title','types')):raise ValueError
        return plan,meta
    except (KeyError,ValueError,TypeError,OSError):
        raise ValueError('元数据预检缓存损坏，未加载任何表达值。') from None


def acquire(accession: str, cache: Path, offline=False, *, columns=None, unit="auto",organism=None):
    """Resolve the study before requesting any attachment. Cache each reference species separately."""
    acc=accession.upper().strip()
    if not re.fullmatch('GSE[1-9][0-9]{0,8}',acc):raise ValueError('请输入合法的 GEO 系列编号（GSE 加数字）。')
    parent=Path(cache).resolve()
    root=branch(cache,organism)
    manifest=_inside(root,acc+'.manifest.json')
    if manifest.exists():return _cached(acc,root,manifest,organism)
    previous=_stopped(parent,acc)
    if previous:geo_review.gate(previous[0],organism)
    if offline:raise ValueError(f'{acc} 缺少已校验的离线缓存 {manifest.name}。请先联网获取或指定本地文件。')
    root.mkdir(parents=True,exist_ok=True)
    url,attempted=_base(acc),[]
    registry=None
    def download(url,p):
        attempted.append(url)
        _fetch(url,p)
    try:
        with tempfile.TemporaryDirectory(dir=root,prefix='.geo-') as td:
            tmp=Path(td)
            if previous:
                plan,src=previous
                meta=tmp/src.name
                shutil.copyfile(src,meta)
                url=plan['metadata']['url']
            else:
                meta=tmp/(acc+'_series_matrix.txt.gz')
                url=_base(acc)+'matrix/'+meta.name
                try:download(url,meta)
                except urllib.error.HTTPError as exc:
                    if exc.code!=404:raise
                    brief=tmp/(acc+'.txt')
                    try:
                        download(_brief_url(acc),brief)
                        diag=geo_review.describe(acc,brief)
                    except (OSError,ValueError):
                        diag=None
                    if diag and diag['code']=='super_series':
                        _record_stop(parent,brief,_brief_url(acc),diag,tmp)
                        raise geo_review.Decision(diag)
                    meta=tmp/(acc+'_family.soft.gz')
                    url=_base(acc)+'soft/'+meta.name
                    try:download(url,meta)
                    except urllib.error.HTTPError as second:
                        if second.code!=404:raise
                        url=geo_registry.address(acc,'self')
                        registry=geo_registry.lookup(acc,256)
                        attempted.extend(s['url'] for s in registry['sources'])
                        meta=tmp/(acc+'.txt')
                        meta.write_text(registry['text'],encoding='utf-8',newline='\n')
                plan=geo_review.describe(acc,meta)
                if registry and plan['code']=='ready' and not registry['records']:
                    plan.update(code='registry_only',reason='已取得系列登记，样本清单为空或超过桌面 256 条限制，未下载表达附件。')
                if plan['code']!='ready' and not registry:_record_stop(parent,meta,url,plan,tmp)
                if registry and plan['code']=='super_series':_summarize_children(plan,tmp)
            geo_review.gate(plan,organism)
            meta_entry=_entry(meta,url)
            if registry:
                meta_entry.update(source='geo-brief-pair',parts=registry['sources'])
                plan['registry']=dict(records=registry['records'],sources=registry['sources'])
            names=_attachments(acc,meta)
            if organism:names=[n for n in names if geo_review.species(n)==organism]
            if not names:
                excluded=[f['name'] for f in plan['files'] if f['role']=='differential']
                raise ValueError('没有可用的样本表达矩阵。'+('已排除差异表 '+'、'.join(excluded[:4]) if excluded else '请检查附件格式与样本登记。'))
            name=_choose(names,allow_probe=True)
            src=tmp/name
            url=_base(acc)+'suppl/'+name
            def check_tracks():
                nonlocal registry
                if registry is None:
                    try:registry=geo_registry.lookup(acc,256)
                    except geo_registry.RegistryError:return
                records=registry['records']
                if not records or {v['accession'] for v in records}!=set(geo_registry.allowed_id_list(acc,meta,ingest)):return
                info=geo_registry.annotate(acc,records)
                if not info:return
                plan.update(code='tracks_only',reason=info['reason']+' 请从本地文件入口导入与这些 GSM 匹配的基因表达矩阵。',
                            size_note=info['size_note'],registry=dict(records=records,sources=registry['sources'],listing=info['source']))
                raise geo_review.Decision(plan)
            if registry and name==acc+'_RAW.tar':check_tracks()
            try:download(url,src)
            except ValueError as exc:
                if not registry and name==acc+'_RAW.tar' and '超过 192 MiB' in str(exc):check_tracks()
                raise
            payload=dict(schema=1,accession=acc,metadata=meta_entry,review=plan,requested_urls=attempted,
                         selection='filename' if _named_matrix(name) else 'single_verified_content')
            expr=src
            if name==acc+'_RAW.tar' or organism:
                expr=tmp/(acc+'_joined.tsv.gz')
                entry=_entry(src,url)
                if organism:
                    info=geo_species.prepare(src,meta,expr,organism)
                    other='小鼠' if organism=='human' else '人'
                    payload.update(schema=3,original=entry,selection='explicit_species',species_check=info,
                                   unit_hint=info['unit_hint'],unit_evidence=f'本次不纳入{other}基因矩阵。'+info['note'])
                else:
                    join=geo_samples.merge(src,meta,expr,_FILE,_EXCLUDE)
                    payload.update(schema=2,archive=entry,selection='sample_archive',**join)
                payload['matrix']=dict(name=expr.name,bytes=expr.stat().st_size,sha256=_hash(expr),
                    recorded_utc=_now(),source='gene-id-join',derived_from=entry['sha256'])
            try:
                qc=ingest.load(expr,meta,columns=columns,unit=unit)['qc']
                if _BOOK.fullmatch(name):
                    if qc.get('matrix_format')!='xlsx':raise ValueError('工作簿未验证样本表达区块。')
                    payload['selection']='validated_excel_expression_block'
                elif not _named_matrix(name) or organism:_validate_probe(qc)
            except ValueError as e:
                raise ValueError(f'附件已下载，矩阵解析失败。{e}') from e
            if payload['schema']==1:
                hint='unknown' if len(qc.get('available_units',[]))>1 else _scale(name)
                if not columns and hint=='unknown' and qc.get('metadata_unit'):hint=qc['metadata_unit']
                payload.update(unit_hint=hint,unit_evidence=qc.get('scale_note','') if not columns and qc.get('metadata_unit') else '',
                               matrix=_entry(expr,url))
            payload['ignored_files']=[dict(f,reason='差异统计排除' if f['role']=='differential' else '未选择此附件') for f in plan['files'] if f['name']!=name]
            for p in dict.fromkeys((meta,src,expr)):
                target=_inside(root,p.name)
                if target.exists():
                    if not target.is_file() or _hash(target)!=_hash(p):raise ValueError(f'同名文件内容不同，拒绝覆盖 {p.name}。')
                else:_publish(p,target)
            report=tmp/manifest.name
            report.write_text(json.dumps(payload,ensure_ascii=False,indent=2),encoding='utf8')
            _publish(report,manifest)
    except geo_review.Decision:raise
    except (OSError, ValueError, urllib.error.URLError) as e:
        raise ValueError(f'GEO 获取失败 {url}。{e}') from e
    return _cached(acc,root,manifest,organism)
