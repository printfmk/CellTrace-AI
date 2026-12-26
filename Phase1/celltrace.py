"""CellTrace command line and loopback-only application. Python 3.10+."""
import argparse, base64, json, sys, webbrowser, threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from pipeline import run, ROOT
from render import render, home
def encode(data):
    return json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False)
def audit_input(d):
    if not isinstance(d,dict): raise ValueError('请求格式无效。')
    kind=d.get('kind','id')
    value=d.get('value','')
    if not isinstance(value,str): raise ValueError('输入格式无效，请使用文本或选择本地文件。')
    if kind=='pdf':
        try: value=base64.b64decode(value,validate=True)
        except ValueError as exc: raise ValueError('PDF 数据不完整，请重新选择文件。') from exc
    return run(value,kind,live=d.get('live') is True)
class Handler(BaseHTTPRequestHandler):
    def log_message(self,*args): pass
    def send(self,status,text,kind='application/json'):
        data=text.encode('utf8')
        self.send_response(status)
        self.send_header('Content-Type',kind+'; charset=utf-8')
        self.send_header('Content-Length',str(len(data)))
        self.send_header('Cache-Control','no-store')
        self.send_header('Referrer-Policy','no-referrer')
        self.send_header('X-Content-Type-Options','nosniff')
        self.send_header('Content-Security-Policy',"default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; connect-src 'self'; img-src data:; frame-ancestors 'none'; base-uri 'none'; form-action 'none'")
        self.end_headers()
        try: self.wfile.write(data)
        except (ConnectionResetError,ConnectionAbortedError,BrokenPipeError): pass
    def host_ok(self):
        host=self.headers.get('Host','')
        return host in (f'127.0.0.1:{self.server.server_port}',f'localhost:{self.server.server_port}') and self.headers.get('Origin','http://'+host)=='http://'+host
    def do_GET(self):
        if not self.host_ok(): return self.send(403,'{}')
        if self.path=='/': return self.send(200,home(),'text/html')
        if self.path=='/health': return self.send(200,encode({'service':'CellTrace AI','version':1}))
        self.send(404,'{}')
    def do_POST(self):
        if not self.host_ok() or self.headers.get_content_type()!='application/json': return self.send(403,'{}')
        if self.path!='/audit': return self.send(404,'{}')
        try:
            size=int(self.headers.get('Content-Length','0'))
            if not 1<=size<=17*1024**2: raise ValueError('请求体为空或超过大小限制。')
            report=audit_input(json.loads(self.rfile.read(size)))
            self.send(200,encode(dict(report=report,html=render(report),fragment=render(report,True))))
        except (ConnectionResetError,ConnectionAbortedError,BrokenPipeError):
            return
        except (ValueError,TypeError) as e:
            self.send(422,encode({'error':str(e)}))
        except Exception as e:
            self.send(500,encode({'error':'本地解析未完成，请检查输入和数据快照。'+type(e).__name__}))
def main():
    p=argparse.ArgumentParser(prog='celltrace')
    sub=p.add_subparsers(dest='action',required=True)
    web=sub.add_parser('serve')
    web.add_argument('--port',type=int,default=8766)
    web.add_argument('--open',action='store_true')
    cli=sub.add_parser('audit')
    cli.add_argument('value',nargs='?')
    cli.add_argument('--file',type=Path)
    cli.add_argument('--kind',choices=['auto','text','id','xml','pdf'],default='auto')
    cli.add_argument('--live',action='store_true',help='Europe PMC lookup, public paper IDs only')
    for fmt in ('json','html'): cli.add_argument('--'+fmt,type=Path)
    a=p.parse_args()
    if a.action=='serve':
        with ThreadingHTTPServer(('127.0.0.1',a.port),Handler) as server:
            url=f'http://127.0.0.1:{server.server_port}/'
            print('CellTrace AI · '+url,flush=True)
            if a.open: threading.Timer(.4,lambda:webbrowser.open(url)).start()
            try: server.serve_forever()
            except KeyboardInterrupt: pass
    else:
        if bool(a.file)==bool(a.value): p.error('请提供一项编号、文本或 --file 文件。')
        try:
            kind=a.kind
            if a.file and kind=='auto': kind={'.pdf':'pdf','.xml':'xml'}.get(a.file.suffix.lower(),'text')
            value=(a.file.read_bytes() if kind=='pdf' else a.file.read_text('utf-8-sig')) if a.file else a.value
            if kind=='pdf' and not a.file: p.error('PDF 请用 --file')
            result=run(value,kind,live=a.live)
            for target,data in ((a.json,encode(result)),(a.html,render(result) if a.html else '')):
                if target:
                    target.parent.mkdir(parents=True,exist_ok=True)
                    target.write_text(data,encoding='utf8')
            if not (a.json or a.html): print(encode(result))
            else: print(f"{result['query']} | {len(result['rows'])} rows | {len(result['results'])} checks")
        except (ValueError,OSError) as exc: p.error(str(exc))
if __name__=='__main__': main()

