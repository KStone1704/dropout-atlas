"""Geometry and provenance shared by the expansion. Coordinates are unbinned centers."""
import re,json
import numpy as np
from functools import lru_cache
from scipy.spatial import cKDTree
from phot_base import VISITS,BANDS,CELLS,stem,getpath,cell_shift
from context import hdrstem,get_context

ARCSEC=180/np.pi*3600
PIX=.055
def axes(ra,dec,roll):
    a,d,r=np.deg2rad([ra,dec,roll])
    E=np.array([-np.sin(a),np.cos(a),0])
    N=np.array([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)])
    return np.array([np.cos(r)*E-np.sin(r)*N,np.sin(r)*E+np.cos(r)*N,np.cross(E,N)])
def uv(ra,dec):
    a,d=np.deg2rad([ra,dec])
    return np.column_stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)])
_ORIGIN=axes(57.27272727272727,-49.58258022537069,0)
_XY0=np.array([69599.5,-16800.5])
def xy2sky(xy):
    """All four ASNs share the TAN center, 0.055 arcsec/px and east-left parity."""
    plane=(xy-_XY0)*np.array([-PIX,PIX])/ARCSEC
    v=np.column_stack([plane,np.ones(len(xy))])@_ORIGIN
    return v/np.linalg.norm(v,axis=1)[:,None]
def sky2xy(unit):
    f=unit@_ORIGIN.T
    return _XY0+(f[:,:2]/f[:,2:])*np.array([-1,1])*(ARCSEC/PIX)
def dist(x,y):return 2*ARCSEC*np.arcsin(np.linalg.norm(x-y,axis=-1)*.5)
def central(xy):return ((xy>=-.5)&(xy<9599.5)).all(1)

def header(name):
    h=hdrstem(name)
    if h.exists():return h.read_text()
    path=getpath(name+'_coadd.asdf')
    assert path.exists(),str(path)
    with path.open('rb') as f:
        return f.read(327680).split(b'\n...\n')[0].decode()
@lru_cache(None)
def metadata(name):
    a=json.loads(getpath(name+'_asn.json').read_text())
    assert a['program']=='01062' and a['code_version']=='1.2.0' and a['products'][0]['name']==name
    w=a['skycell_wcs_info']
    assert w['name']==a['target']==name.split('_')[3]
    assert np.array_equal([w['x0_projection'],w['y0_projection']],_XY0-cell_shift(w['name']))
    assert np.allclose([w['ra_projection_center'],w['dec_projection_center'],w['pixel_scale']*3600,w['vparity'],w['orientat_projection_center']],[57.27272727272727,-49.58258022537069,PIX,-1,0],atol=1e-13,rtol=0)
    h=header(name)
    def col(key,cast=float):
        pat=r'data: \[([^\]]+)\]\s+datatype: [^\n]+\s+shape: \[(\d+)\]\s+name: '+key+r'\s'
        m=re.search(pat,h);assert m,(key,name)
        val=np.array([cast(v.strip()) for v in m[1].split(',')])
        assert len(val)==int(m[2])
        return val
    member=col('filename',str)
    assert list(member)==[m['expname'] for m in a['products'][0]['members'] if m['exptype']=='science']
    detectors=np.array([int(v[-2:]) for v in col('detector',str)])
    assert np.array_equal(detectors,[int(v.split('_')[-3][-2:]) for v in member])
    return dict(member=member,detectors=detectors,**{k:col(k) for k in ['ra_ref','dec_ref','roll_ref','v3yangle','v2_ref','v3_ref']})
def all_references(cells=CELLS):
    """Deduplicate dither exposures shared among skycells before averaging their attitude."""
    observations={}
    for v in VISITS:
        for b in BANDS:
            for c in cells:
                m=metadata(stem(c,b,v))
                for i,(d,member) in enumerate(zip(m['detectors'],m['member'],strict=True)):
                    key=(v,b,int(d))
                    obs=np.array([m[k][i] for k in ('ra_ref','dec_ref','roll_ref','v3yangle','v2_ref','v3_ref')])
                    assert np.array_equal(observations.setdefault(key,{}).setdefault(member,obs),obs)
    means={}; logs=[]
    for key,exp in observations.items():
        assert len(exp)==2,(key,len(exp))
        vals=np.array(list(exp.values()))
        mean=vals.mean(0); means[key]=mean
        v,b,d=key
        logs.append(dict(visit=v,band=b,detector=d,ra=mean[0],dec=mean[1],roll=mean[2],v3yangle=mean[3],
          v2_ref=mean[4],v3_ref=mean[5],dra_arcsec=np.ptp(vals[:,0])*3600,ddec_arcsec=np.ptp(vals[:,1])*3600,
          droll_arcsec=np.ptp(vals[:,2])*3600,files=' '.join(sorted(exp))))
    return means,logs
def projected(xyz,sca,v,b,refs,mode='instrument'):
    if mode=='sky':return xyz,np.ones(len(xyz),bool)
    q=np.zeros_like(xyz);known=np.zeros(len(xyz),bool)
    band='f062' if mode=='f062' else b
    for d in np.unique(sca):
        if (v,band,d) not in refs:continue
        u=refs[VISITS[0],band,d];w=refs[v,band,d]
        A=axes(*u[:3]);r=w[2]
        if mode=='v3':r+=w[3]-u[3]
        if mode=='reverse':r=u[2]*2-w[2]
        if mode.startswith('offset'):r+=float(mode.split('_')[-1])
        B=axes(w[0],w[1],r)
        sel=(sca==d);q[sel]=xyz[sel]@A.T@B;known[sel]=True
    return q,known
def source_detector(context,metadata):
    lookup=np.zeros(256,dtype='u1')
    bits=np.arange(256)
    for j,d in enumerate(metadata['detectors']):
        on=(bits&(1<<j))!=0
        lookup[on&((lookup==0)|(lookup==d))]=d
        lookup[on&(lookup!=d)]=255
    return lookup[context]
def mutual(reference,native,valid=None,tree=None):
    """Store infinite distance for non-mutual nearest detections."""
    sel=np.flatnonzero(valid) if valid is not None else np.arange(len(reference))
    if tree is None:tree=cKDTree(native)
    d=np.full(len(reference),np.inf)
    ix=np.full(len(reference),-1,np.int32)
    if len(sel)==0:return d,ix
    dr,j=tree.query(reference[sel])
    ri=cKDTree(reference[sel]).query(native)[1]
    ok=(ri[j]==np.arange(len(sel)))
    d[sel[ok]]=2*ARCSEC*np.arcsin(dr[ok]*.5)
    ix[sel[ok]]=j[ok]
    return d,ix
