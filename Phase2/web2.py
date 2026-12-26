"""Loopback-only Stage A workstation. No external labels are accepted here."""
import base64,html,http.server,json,tempfile,threading,urllib.parse,io,zipfile,traceback
import geo_review
from ct2 import ROOT,read,dump,execute,verify,re,Path,VERSION
EXAMPLES={a['id']:a for a in read(ROOT/'configs/examples.json')}
runlock=threading.BoundedSemaphore(2)
published=set()
def options(data,tmp):
    ex=data.get('example') or ''
    if ex:
        if ex not in EXAMPLES:raise ValueError('未知示例')
        opts=EXAMPLES[ex]['options'].copy()
        for f in ('matrix','metadata','genotypes','paper','provenance'):
            if f in opts:opts[f]=ROOT/opts[f]
    else:
        opts={'unit':data.get('unit','auto'),'geo':data.get('geo','').strip(),'offline':data.get('offline') is not False}
        if data.get('columns'):opts['columns']=data['columns']
        if data.get('organism'):opts['organism']=data['organism']
        for key,obj in (data.get('files') or {}).items():
            if key not in ('matrix','metadata','genotypes'):raise ValueError('不支持的文件类型')
            suf=''.join(s for s in Path(obj['name'].lower()).suffixes[-2:] if s in ('.txt','.tsv','.csv','.tab','.gz','.xlsx'))
            if not suf:raise ValueError('请选择 CSV、TXT、TSV、gzip 或支持的 XLSX 表格。')
            contents=base64.b64decode(obj['data'],validate=True)
            if not contents or len(contents)>60*1024**2:raise ValueError('文件为空或超过 60 MiB。')
            file=tmp/(key+suf);file.write_bytes(contents);opts[key]=file
        if opts.get('geo') and (opts.get('matrix') or opts.get('metadata')):raise ValueError('同次请求只能选择一种表达来源。')
    if data.get('edits'):
        file=tmp/'edits.json';dump(file,data['edits']);opts['edits']=file
    opts['accept_provisional']=data.get('accept_provisional') is True
    if not any(opts.get(x) for x in ('matrix','geo','genotypes')):raise ValueError('请先选择可分析的输入。')
    return opts
def run_data(data,preview):
    with tempfile.TemporaryDirectory(prefix='ct2_') as path:
        tmp=Path(path)
        opts=options(data,tmp)
        if preview:
            if not (opts.get('geo') or opts.get('matrix')):raise ValueError('仅遗传矩阵请直接开始计算。')
            opts.update(out=tmp,preview=True)
        r,d=execute(opts)
        if preview:return d
        published.add(r.name)
        m=d['molecular'];g=d['genetic']
        evidence=[]
        if m and d['qc'].get('reference_species'):evidence.append('本次仅分析'+('人' if d['qc']['reference_species']=='human' else '小鼠')+'参考矩阵。')
        if m and d['qc'].get('resolution')=='transcript':evidence.append('仅分析转录本 TPM，未汇总到基因。')
        if m:evidence.append(f"匿名计算后恢复分组。保留 {m['n_features']} 个特征，PC1 解释 {100*m['variance'][0]:.2f}% 变异，{len(d['design']['contrasts'])} 项条件内对比，{len(m['flags'])} 项质控线索。")
        if g:evidence.append(f"{g['samples']} 个样本，{g['variants']} 个位点，{g['close']} 对高一致，{g['divergent']} 对差异候选。")
        return dict(id=r.name,report='/runs/'+r.name+'/report.html',zip='/download/'+r.name,json='/runs/'+r.name+'/independent.json',summary=d['analysis']['summary'],evidence=' '.join(evidence),limit='表达差异可能同时反映处理、批次和组成。遗传相似度不证明具体细胞系身份。'+('缩写映射未经确认。' if d['analysis']['scenario'] else ''))
class Handler(http.server.BaseHTTPRequestHandler):
    def log_message(self,*args):pass
    def good(self):
        host=self.headers.get('Host','')
        return host in ('127.0.0.1:'+str(self.server.server_port),'localhost:'+str(self.server.server_port)) and self.headers.get('Origin','http://'+host)=='http://'+host
    def reply(self,data,status=200,kind='application/json',name=None):
        if isinstance(data,(list,dict)):data=json.dumps(data,ensure_ascii=False,allow_nan=False).encode('utf8')
        elif isinstance(data,str):data=data.encode('utf8')
        self.send_response(status)
        self.send_header('Content-Type',kind+('; charset=utf-8' if not name else ''))
        self.send_header('Content-Length',str(len(data)))
        self.send_header('Cache-Control','no-store')
        self.send_header('X-CellTrace-Version',VERSION)
        self.send_header('X-Content-Type-Options','nosniff')
        self.send_header('Referrer-Policy','no-referrer')
        self.send_header('Content-Security-Policy',"default-src 'none'; script-src "+("'unsafe-inline'" if self.path=='/' else "'none'")+"; connect-src 'self'; style-src 'unsafe-inline'; frame-src 'self'; frame-ancestors 'self'; img-src 'self' data:; base-uri 'none'; form-action 'none'")
        if name:self.send_header('Content-Disposition','attachment; filename="'+name+'"')
        self.end_headers()
        try:self.wfile.write(data)
        except (BrokenPipeError,ConnectionError):pass
    def do_GET(self):
        if not self.good():return self.reply({},403)
        p=urllib.parse.urlsplit(self.path).path
        if p=='/':return self.reply((ROOT/'static/index.html').read_bytes(),kind='text/html')
        if p=='/examples':return self.reply([{k:e[k] for k in ['id','title','note','has_preview']} for e in EXAMPLES.values()])
        if p=='/health':return self.reply(dict(service='CellTrace AI',stage='A',version=2))
        m=re.fullmatch(r'/(runs|download)/([A-Za-z0-9_-]+)(?:/([a-zA-Z0-9_./-]+))?',p)
        if not m or m[2] not in published:return self.reply({'error':'未在当前会话中生成此运行。'},404)
        root=(ROOT/'runs'/m[2]).resolve()
        if m[1]=='download':
            try:verify(root)
            except ValueError as exc:return self.reply({'error':str(exc)},409)
            stream=io.BytesIO()
            with zipfile.ZipFile(stream,'w',zipfile.ZIP_DEFLATED,compresslevel=2) as z:
                for file in root.rglob('*'):
                    if file.is_file():z.write(file,file.relative_to(root).as_posix())
            return self.reply(stream.getvalue(),kind='application/zip',name=m[2]+'.zip')
        if not m[3] or '..' in m[3].split('/'):return self.reply({},404)
        f=(root/m[3]).resolve()
        if not f.is_relative_to(root) or not f.is_file() or f.suffix not in ('.html','.tsv','.json') or m[3].startswith(('source/','blind/')):return self.reply({},404)
        return self.reply(f.read_bytes(),kind={'.tsv':'text/plain','.json':'application/json','.html':'text/html'}[f.suffix])
    def do_POST(self):
        if not self.good() or self.headers.get_content_type()!='application/json':return self.reply({},403)
        if self.path not in ('/preview','/run'):return self.reply({},404)
        if not runlock.acquire(False):return self.reply({'error':'已有两次计算在进行，请稍后重试。'},429)
        try:
            size=int(self.headers.get('Content-Length','0'))
            if not 1<=size<=100*1024**2:raise ValueError('请求超过 100 MiB 或为空，较大文件请使用 CLI。')
            payload=json.loads(self.rfile.read(size))
            if not isinstance(payload,dict):raise ValueError('预期 JSON 对象。')
            self.reply(run_data(payload,self.path=='/preview'))
        except geo_review.Decision as err:self.reply({'error':str(err),'decision':err.plan},422)
        except (ValueError,KeyError,TypeError,OSError,AttributeError,RuntimeError) as err:self.reply({'error':str(err)[:500]},422)
        except Exception as err:self.reply({'error':'计算停止，请核对输入和日志。'+type(err).__name__},500)
        finally:runlock.release()
class LocalServer(http.server.ThreadingHTTPServer):
    # SO_REUSEADDR on Windows allows two running versions to share a listener.
    allow_reuse_address=False

def serve(port=8767):
    with LocalServer(('127.0.0.1',port),Handler) as server:
        print('CellTrace 独立分析 %s http://127.0.0.1:%s/'%(VERSION,server.server_port),flush=True)
        server.serve_forever()

