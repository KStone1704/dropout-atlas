"""V3.2 local atlas. Resolve only allowlisted assets. V3 calculation modules are imported read-only."""
import threading,mimetypes,traceback,urllib.parse
from http.server import ThreadingHTTPServer
from pathlib import Path
HERE=Path(__file__).resolve().parents[1]
BASE=Path.cwd().resolve()
from dashboard import *
from archive import annotations
import server as frozen
ARCHIVE = BASE.parent / 'Dropout_Atlas_v3_2'
OPTIONAL = BASE.parent / 'Dropout_Atlas_v3_1' / 'em/results'
ROOT=HERE/'run'
ASSETS={p:h for p,h in frozen.FILES.items() if p.startswith(('sky/expansion/','sky/pilot/'))}
UI={'index.html','atlas.css','atlas.js','sky.js','analysis.js','inspector.js','guide.js','icon.svg','analysis.css','inspector.css','guide.css','report.css'}
gate=threading.BoundedSemaphore(3)
def events(p):
    s=checked(p);d=data(s['name']);o,g=apply(s);c=g.c
    t=lift(d,o.peak);q=lift(d,o.q[:,s['b']]);ix=np.flatnonzero(d.detected)
    sim=not real(s['name'])
    # Return exact unrounded colors and selection ingredients. Missing != zero.
    out=dict(ids=[ident(d,j) for j in ix],x=c.x[ix],y=c.y[ix],limit=c.lim[ix].astype(int),
        sn=c.noncolor[ix].astype(int),required=c.required[ix].astype(int),keep=g.keep[ix].astype(int),
        peaks=t[ix],q=q[ix],n=len(d.id),total=len(ix),revision=revision(s['name']))
    if sim:
        z=getattr(d,s['ref']);low,high=W[s['b']];target=(z>=low)&(z<high)
        out.update(w=d.w[ix],z=z[ix],target=counts(d,target),detTarget=counts(d,target&d.detected))
    return out
def request(p,path):
    if path=='/events':return events(p)
    if path=='/detail':return detail(p)
    if path=='/snapshot':return population(p,True)
    if path=='/population':return population(p)
    if path=='/path':
        from evolution import evolution
        return evolution(p)
    raise ValueError('unknown')
class Viewer(frozen.Handler):
    def do_GET(self):
        if not self.allowed():return self.send({},403)
        p=urllib.parse.urlsplit(self.path).path
        if p=='/meta':
            return self.send(metadata)
        key='index.html' if p=='/' else p[1:]
        if key=='report.html' and metadata['report']:
            return self.send((ARCHIVE/'run/report.html').read_bytes(),mime='text/html; charset=utf-8')
        if key=='why.png' and metadata['report'] and (OPTIONAL/'why.png').is_file():
            return self.send((OPTIONAL/'why.png').read_bytes(),mime='image/png')
        if key in ASSETS:
            return super().do_GET()
        if key not in UI:return self.send({},404)
        f=ROOT/key
        if not f.is_file() or f.resolve()!=f:return self.send({},404)
        self.send(f.read_bytes(),mime=mimetypes.guess_type(key)[0] or 'application/octet-stream')
    def do_POST(self):
        if not self.allowed() or self.headers.get_content_type()!='application/json':return self.send({},403)
        if self.path not in ('/events','/detail','/snapshot','/population','/path'):return self.send({},404)
        try:
            size=int(self.headers.get('Content-Length',0))
            if not 0<size<=32768:raise ValueError('size')
            p=json.loads(self.rfile.read(size))
            if not isinstance(p,dict) or ('id' in p and not isinstance(p['id'],str)):raise ValueError('bad request')
            with gate:
                self.send(request(p,self.path))
        except (ValueError,KeyError,TypeError,IndexError,OverflowError,RecursionError):
            self.send({'error':'Check the settings, source ID or locked sample version.'},400)
        except Exception:
            traceback.print_exc()
            self.send({'error':'Calculation unavailable. Check the local console.'},500)
def serve(port, demo):
    global metadata
    frozen.PORT = port
    metadata = frozen.meta() | dict(demo=demo, smooth=None, report=False, notes={}, examples={}, first='', pilot='')
    if not demo:
        metadata.update(annotations(ARCHIVE))
        metadata['report'] = (ARCHIVE / 'run/report.html').is_file()
        optional = OPTIONAL / 'optional.json'
        if optional.is_file():
            metadata['smooth'] = json.loads(optional.read_text())['variants']['smooth']
    with ThreadingHTTPServer(('127.0.0.1', port), Viewer) as srv:
        print('Synthetic example' if demo else 'Local V3 products', f'http://127.0.0.1:{port}/', flush=True)
        try:
            srv.serve_forever()
        except KeyboardInterrupt:
            pass
