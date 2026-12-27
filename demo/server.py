"""Loopback only. No directory listing, user paths, uploaded files or executable parameters."""
import gzip,mimetypes,urllib.parse
from http.server import BaseHTTPRequestHandler
from core import *
PORT=8764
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
        self.send({}, 404)
