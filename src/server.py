"""Loopback only. No directory listing, user paths, uploaded files or executable parameters."""
import gzip,mimetypes,urllib.parse
from http.server import BaseHTTPRequestHandler
from dashboard import *
PORT=8713
FILES=json.loads(Path('cache/allowlist.json').read_text())
ROOT=Path('run').resolve()
def meta():
    checks={k:json.loads((R/k/'checks.json').read_text()) for k in catalogue()}
    return dict(config=C,methods=METHOD,datasets=catalogue(),presets=[preset(i) for i in range(4)],checks=checks)
class Handler(BaseHTTPRequestHandler):
    def send(self,payload,code=200,mime='application/json; charset=utf-8'):
        if not isinstance(payload,bytes):payload=json.dumps(clean(payload),allow_nan=False,ensure_ascii=False,separators=(',',':')).encode()
        compress=len(payload)>4096 and mime.startswith('application/json') and 'gzip' in self.headers.get('Accept-Encoding','')
        if compress:payload=gzip.compress(payload,compresslevel=1)
        self.send_response(code);self.send_header('Content-Type',mime);self.send_header('Content-Length',str(len(payload)))
        self.send_header('Cache-Control','no-store');self.send_header('X-Content-Type-Options','nosniff')
        self.send_header('Cross-Origin-Resource-Policy','same-origin')
        self.send_header('Content-Security-Policy',"default-src 'self'; img-src 'self' data: blob:; script-src 'self'; style-src 'self' 'unsafe-inline'; connect-src 'self'; frame-ancestors 'none'; object-src 'none'; base-uri 'none'; form-action 'none'")
        if compress:self.send_header('Content-Encoding','gzip')
        self.end_headers()
        try:self.wfile.write(payload)
        except (BrokenPipeError,ConnectionResetError):pass
    def allowed(self):
        host=f'127.0.0.1:{PORT}'
        return self.headers.get('Host')==host and self.headers.get('Origin','http://'+host)=='http://'+host
    def do_GET(self):
        if not self.allowed():return self.send({},403)
        p=urllib.parse.urlsplit(self.path).path
        if p=='/meta':return self.send(meta())
        key='index.html' if p=='/' else p[1:]
        if key not in FILES:return self.send({},404)
        path=ROOT/key
        if path.resolve()!=path:return self.send({},404)
        if not path.is_relative_to(ROOT) or not path.is_file():return self.send({},404)
        payload=path.read_bytes()
        if hashlib.sha256(payload).hexdigest()!=FILES[key]:return self.send({},409)
        self.send(payload,mime=mimetypes.guess_type(key)[0] or 'application/octet-stream')
