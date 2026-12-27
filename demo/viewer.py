"""Loopback server for synthetic examples. No local research archive required."""
import mimetypes,threading,traceback,urllib.parse
from http.server import ThreadingHTTPServer
import server
from dashboard import *
import products

UI='index.html atlas.css atlas.js field.js sky.js analysis.js inspector.js guide.js icon.svg analysis.css inspector.css guide.css'.split()
gate=threading.BoundedSemaphore(3)
from synthetic import examples, THRESHOLD, tune
EXAMPLES=examples()
FIRST=next(iter(EXAMPLES))
@lru_cache(maxsize=1)
def metadata():
    setting=checked(dict(name="expansion",b=1,method=1,prior="Flat"))
    E0=apply(setting)[1].selected
    F=apply(setting|tuned())[1].selected
    change=dict(retained=int((E0&F).sum()),lost=int((E0&~F).sum()),added=int((~E0&F).sum()))
    return dict(version=5,config={k:C[k] for k in ('bands','windows','pivot')},methods=METHOD,
                presets=[preset(i) for i in range(4)],examples=EXAMPLES,first=FIRST,
                notes={},tau=tune()[0],tuned=tuned(),change=change,threshold=THRESHOLD,
                learn=LEARN,preferred=1.0,widths=products.WIDTHS)

def events(p):
    s=checked(p)
    d=data(s['name'])
    o,g=apply(s)
    c=g.c
    ix=np.flatnonzero(d.detected)
    return dict(ids=d.id[ix],x=c.x[ix],y=c.y[ix],limit=c.lim[ix].astype(int),
        sn=c.noncolor[ix].astype(int),required=c.required[ix].astype(int),keep=g.keep[ix].astype(int),
        aliases={},peaks=lift(d,o.peak)[ix],q=lift(d,o.q[:,s['b']])[ix])

def request(p,path):
    if path=='/events':return events(p)
    if path=='/detail':return detail(p)
    if path=='/selection':return products.selection(checked(p))
    if path=='/population':return products.population(p)
    raise ValueError('Resource unavailable')

def start(port):
    server.PORT=port
    assets={}
    for key in UI:
        f=Path(__file__).resolve().parent/key
        if f.resolve()!=f or not f.is_file():raise ValueError('Missing UI file '+key)
        assets[key]=f.read_bytes()
    sky = sample('real')
    class Viewer(server.Handler):
        def log_message(self,*args):pass
        def do_GET(self):
            if not self.allowed():return self.send({},403)
            p=urllib.parse.urlsplit(self.path).path
            if p=='/meta':return self.send(metadata())
            if p=='/field':return self.send(dict(ids=sky.id, flux=sky.flux, first=FIRST))
            key='index.html' if p=='/' else p[1:]
            if key in assets:return self.send(assets[key],mime=mimetypes.guess_type(key)[0] or 'application/octet-stream')
            return super().do_GET()
        def do_POST(self):
            if not self.allowed() or self.headers.get_content_type()!='application/json':return self.send({},403)
            if self.path not in ('/events','/detail','/selection','/population'):return self.send({},404)
            try:
                size=int(self.headers.get('Content-Length',0))
                if not 0<size<=8192:raise ValueError('size')
                p=json.loads(self.rfile.read(size))
                if not isinstance(p,dict) or ('id' in p and not isinstance(p['id'],str)):raise ValueError('bad request')
                with gate:self.send(request(p,self.path))
            except (ValueError,KeyError,TypeError,IndexError,OverflowError,RecursionError):
                self.send({'error':'Check the source ID or the settings for this example.'},400)
            except Exception:
                traceback.print_exc()
                self.send({'error':'Data unavailable. Check the local console.'},500)
    return ThreadingHTTPServer(('127.0.0.1',port),Viewer)

def serve(port):
    with start(port) as srv:
        print(f'Synthetic sky · http://127.0.0.1:{port}/', flush=True)
        try:
            srv.serve_forever()
        except KeyboardInterrupt:
            pass
