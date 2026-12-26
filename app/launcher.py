"""CellTrace Team. All listeners are loopback only. No installation and no remote app server."""
import sys,os,io,json,time,threading,webbrowser,hashlib,tempfile,urllib.request,urllib.parse,urllib.error,re,socket,shutil,contextlib
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from pathlib import Path
import geo_registry
ROOT=Path(__file__).resolve().parents[1]
WEB=ROOT/'browser'
MiB=1024**2
IP='127.0.0.1'
def digest(p):
    with p.open('rb') as s:return hashlib.file_digest(s,'sha256').hexdigest()
def check():
    files=json.loads((ROOT/'manifest.json').read_text('utf-8'))
    print('正在校验程序、公开示例和运行依赖，共',len(files),'个文件。',flush=True)
    bad=[]
    for name,h in files.items():
        p=ROOT/name
        if not p.is_file() or digest(p)!=h:bad.append(name)
    if bad:raise RuntimeError('文件缺失或发生变化，请从原始 ZIP 重新解压到空目录。'+str(bad[:6]))
    import scipy.stats,numpy,pandas,sqlite3,pypdf,web2,celltrace,fontTools.cffLib
    assert abs(scipy.stats.norm.cdf(0)-.5)<1e-9
    print('全部校验通过。',sys.version.split()[0],numpy.__version__,scipy.__version__,pandas.__version__,pypdf.__version__)
class Stop(Exception):
    def __init__(self,code,message):super().__init__(message);self.code=code
class StrictRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self,*args):return None
def source_for(path):
    match=re.fullmatch(r"/api/geo/(GSE[1-9][0-9]{0,8})/(matrix|soft|suppl|counts)(?:/([A-Za-z0-9_.+-]{1,180}))?",path)
    if match:
        key,mode,name=match.groups()
        block=key[:-3]+'nnn'
        host='https://ftp.ncbi.nlm.nih.gov/geo/'
        base=host+'series/'+block+'/'+key+'/'
        if mode=='matrix' and not name:return base+'matrix/'+key+'_series_matrix.txt.gz',12,False
        if mode=='soft' and not name:return base+'soft/'+key+'_family.soft.gz',8,False
        if mode=='counts' and name in ('GRCh38.p13','GRCm39'):
            return host+'rnaseq_counts/'+block+'/'+key+'_raw_counts_'+name+'_NCBI.tsv.gz',25,True
        if (mode=='suppl' and name and name.startswith(key+'_') and '..' not in name and
            re.search(r'\.(?:(?:csv|tsv|txt|tab)(?:\.gz)?|xlsx)$',name,re.I) and not
            re.search(r'(?:^|[._-])(?:DE|DEGs?|DESeq2?|differential|diffexp|diff|edgeR|limma|Wald|results?|padj|markers?|logFC|enrichment|GSEA|peaks?|annotation|metadata|bedpe)(?=$|[._-])',name,re.I)):
            return base+'suppl/'+name,25,True
    raise Stop(400,'只接受规范的 GSE 项目编号和支持的官方附件。')
def upstream(url,method,limit,expected=None):
    req=urllib.request.Request(url,headers={'Accept-Encoding':'identity','User-Agent':'CellTrace-Team/2.1.2 GEO'},method=method)
    with urllib.request.build_opener(StrictRedirect()).open(req,timeout=18) as res:
        if res.status!=200 or res.geturl()!=url:raise Stop(502,'官方地址返回异常，未跟随重定向。')
        size=res.headers.get('Content-Length','')
        if not size.isdigit() or int(size)<=0:raise Stop(422,'无法核实官方文件长度，已暂停。')
        n=int(size)
        if n>limit*MiB:raise Stop(413,f'文件约 {n/MiB:.1f} MiB，超过 {limit} MiB，已暂停。')
        if expected is not None and n!=expected:raise Stop(409,'文件大小发生变化，请重新核对。')
        if re.search(r'html|xml|json',res.headers.get('Content-Type',''),re.I) or res.headers.get('Content-Encoding','identity').lower()!='identity':
            raise Stop(502,'NCBI 返回的格式不符合预期。')
        if method=='HEAD':return n
        data=res.read(n+1)
        if len(data)!=n:raise Stop(502,'文件不完整，请稍后重试。')
        return data
def download(path):
    url,limit,preflight=source_for(path)
    start=time.monotonic()
    for attempt in range(2):
        try:
            size=upstream(url,'HEAD',limit) if preflight else None
            return url,upstream(url,'GET',limit,size)
        except urllib.error.HTTPError as e:
            e.close()
            if e.code==404:raise Stop(404,'GEO 该地址未找到文件（HTTP 404） '+url.rsplit('/',1)[-1])
            if e.code==429:raise Stop(429,'NCBI 正在限流，请稍后重试。')
            if e.code<500 or attempt:raise Stop(502,f'NCBI 返回 HTTP {e.code}，已停止获取。')
        except (OSError,ValueError,urllib.error.URLError):
            if attempt or time.monotonic()-start>30:raise Stop(502,'连接 NCBI 失败，请检查网络。内置项目和本地文件可离线使用。')
        time.sleep(1)
def registry(acc):
    doc=geo_registry.lookup(acc)
    rows=doc['records']
    if rows and '/suppl/'+acc+'_RAW.tar\n' in doc['text']:
        info=geo_registry.annotate(acc,rows)
        if info:
            doc['archive']=info
            species={r['organism'] for r in rows}
            ref={'Mus musculus':'GRCm39','Homo sapiens':'GRCh38.p13'}.get(rows[0]['organism'])
            if len(species)==1 and ref and all(r['assay'].lower()=='rna-seq' for r in rows):
                url,cap,_=source_for('/api/geo/'+acc+'/counts/'+ref)
                check={'url':url,'reference':ref,'state':'unknown'}
                try:
                    n=upstream(url,'HEAD',cap)
                    check.update(state='available',bytes=n)
                except urllib.error.HTTPError as exc:
                    if exc.code==404:check['state']='missing'
                    exc.close()
                except Stop as exc:
                    if exc.code==413:check['state']='too_large'
                except (OSError,ValueError):pass
                doc['counts_check']=check
    return doc

class LocalServer(ThreadingHTTPServer):
    allow_reuse_address=False
    def server_bind(self):
        if hasattr(socket,'SO_EXCLUSIVEADDRUSE'):
            self.socket.setsockopt(socket.SOL_SOCKET,socket.SO_EXCLUSIVEADDRUSE,1)
        super().server_bind()
class Home(BaseHTTPRequestHandler):
    def log_message(self,*args):pass
    capacity=threading.BoundedSemaphore(2)
    def respond(self,code,item,kind='application/json',extra=None):
        if isinstance(item,dict):item=json.dumps(item,ensure_ascii=False).encode()
        if isinstance(item,str):item=item.encode('utf8')
        self.send_response(code)
        self.send_header('Content-Type',kind)
        self.send_header('Content-Length',str(len(item)))
        self.send_header('X-Content-Type-Options','nosniff')
        self.send_header('Cache-Control','no-store')
        self.send_header('Referrer-Policy','no-referrer')
        self.send_header('Cross-Origin-Resource-Policy','same-origin')
        self.send_header('X-Frame-Options','SAMEORIGIN')
        if kind.startswith('text/html'):
            self.send_header('Content-Security-Policy',"default-src 'self'; script-src 'self' 'unsafe-inline'; style-src 'self' 'unsafe-inline'; connect-src 'self' blob:; img-src 'self' blob: data:; frame-src 'self' blob:; worker-src 'self'; frame-ancestors 'self'; object-src 'none'; base-uri 'none'")
        if kind.startswith('application/javascript'):
            self.send_header('Content-Security-Policy',"default-src 'none'; connect-src 'self' blob:; script-src 'self' 'unsafe-eval' 'wasm-unsafe-eval'; worker-src 'self' blob:")
        for k,v in (extra or {}).items():self.send_header(k,v)
        self.end_headers()
        try:self.wfile.write(item)
        except (ConnectionError,BrokenPipeError):pass
    def do_GET(self):
        host=self.headers.get('Host','')
        if (host!=f'{IP}:{self.server.server_port}' or self.headers.get('Origin','http://'+host)!='http://'+host or
            self.headers.get('Sec-Fetch-Site')=='cross-site'):
            return self.respond(403,{'error':'仅供本机访问。'})
        if self.path=='/api/geo/health':return self.respond(200,dict(ok=True,service='CellTrace GEO',mode='local',version='2.1.2'))
        if self.path.startswith('/api/geo/'):
            if not self.capacity.acquire(False):return self.respond(429,{'error':'已有两个请求，请稍后再试。'})
            try:
                match=re.fullmatch(r'/api/geo/(GSE[1-9][0-9]{0,8})/registry',self.path)
                if match:return self.respond(200,registry(match[1]))
                url,data=download(self.path)
                return self.respond(200,data,'application/octet-stream',{'X-Geo-URL':url,'X-Geo-Bytes':str(len(data)),'Content-Disposition':'attachment'})
            except (Stop,geo_registry.RegistryError) as e:return self.respond(e.code,dict(error=str(e)))
            except Exception:return self.respond(502,dict(error='GEO 文件接收失败，请检查网络或使用本地文件。'))
            finally:self.capacity.release()
        name='index.html' if self.path=='/' else self.path[1:]
        if name not in self.server.allowed:return self.respond(404,{})
        if name=='index.html':return self.respond(200,self.server.front,'text/html; charset=utf-8')
        f=WEB/name
        kind={'.json':'application/json','.js':'application/javascript','.wasm':'application/wasm','.txt':'text/plain; charset=utf-8','.zip':'application/zip','.gz':'application/gzip'}.get(f.suffix,'application/octet-stream')
        return self.respond(200,f.read_bytes(),kind)
def open_server(stack,handler,port):
    try:s=LocalServer((IP,port),handler)
    except OSError:s=LocalServer((IP,0),handler)
    stack.enter_context(s)
    return s
def url(server):return 'http://'+IP+':'+str(server.server_port)+'/'
def launch():
    os.chdir(ROOT)
    if '--verify' in sys.argv:return check()
    print('CellTrace AI  |  Windows x64  |  本机公开版 v2.1.2\n正在装载组件，请保留此窗口。',flush=True)
    import web2,celltrace
    scratch=ROOT/'Phase2/runs'
    scratch.mkdir(exist_ok=True)
    with tempfile.TemporaryFile(dir=scratch) as f:f.write(b'write-check')
    with contextlib.ExitStack() as stack:
        main=open_server(stack,Home,8768)
        desktop=open_server(stack,web2.Handler,8767)
        phase1=open_server(stack,celltrace.Handler,8766)
        mapping=dict(home=url(main),desktop=url(desktop),papers=url(phase1))
        main.allowed=set(json.loads((ROOT/'app/assets.json').read_text('utf8')))
        main.front=(WEB/'index.html').read_text('utf8').replace('@@DESKTOP@@',mapping['desktop']).replace('@@PAPERS@@',mapping['papers'])
        for s in [desktop,phase1,main]:
            threading.Thread(target=s.serve_forever,daemon=True).start()
            stack.callback(s.shutdown)
        print('\nGEO 工作台    '+mapping['home']+'\n桌面计算      '+mapping['desktop']+'\n文献核查      '+mapping['papers']+'\n\n若浏览器未打开，请复制上方网址。所有服务仅在本机运行。\n先下载需要保留的结果，再按 Ctrl+C 停止。',flush=True)
        try:webbrowser.open(mapping['home'])
        except Exception:print('请在浏览器中打开上方本机网址。')
        while True:time.sleep(.4)
if __name__=='__main__':
    try:launch()
    except KeyboardInterrupt:print('已关闭本机服务。')
    except Exception as exc:
        print('启动或校验失败，请先完整解压到较短且可写的本机路径。',exc,flush=True)
        raise

