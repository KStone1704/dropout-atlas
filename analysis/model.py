"""Independent V3.1 exploratory model. Only local frozen V3 public simulation caches.
Set V3 to an absolute archive directory and work from a separate scratch directory."""
from pathlib import Path
import json,hashlib,os
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.special import logsumexp

ROOT=Path(os.environ['V3'])
CACHE=ROOT/'cache/roman'
OUT=Path('results')
METHODS=['MIN','BAY','FSPS','FSPS + Larson']
SETS={'K4':'virtual','fresh':'validation_k8','alt':'virtual_alt'}
BINS=np.arange(61)/4
Z=np.arange(601)/40
STAGES=[0,1,5,20,50,100]
KERNEL=gaussian_filter1d(np.eye(60),sigma=1.,axis=0,mode='reflect',truncate=4.)
VARIANTS=['plain','smooth','add_half']
def filehash(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def savejson(p,o):
    tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(o,indent=2,ensure_ascii=False,allow_nan=False,default=lambda b:b.tolist() if isinstance(b,np.ndarray) else b.item()))
    tmp.replace(p)
def fields(name):
    return dict(np.load(CACHE/SETS[name]/'inputs.npz'))
def group_fold(key):
    return int.from_bytes(hashlib.sha256(('V31-EM|'+str(key)).encode()).digest()[:8],'big')%5

class Cohort:
    def __init__(self,name):
        self.name=name
        src=SETS[name]
        self.src=src
        self.path=CACHE/src
        d=fields(name)
        self.sub=~np.zeros(len(d['id']),bool) if name!='fresh' else d['draw']>=4
        use=d['good']&self.sub
        assert d['valid'].all() and np.array_equal(d['good'],d['detected'])
        assert np.array_equal(d['good'],d['score']>=6)
        self.which=np.flatnonzero(self.sub[d['good']])
        if name!='K4':
            k=fields('K4')
            for v in ['id','draw','w','z','blank_index','flux','err','noise','good','score']:
                if name=='fresh':
                    old=d[v][~self.sub]
                    assert np.array_equal(old*2 if v=='w' else old,k[v]),v
                elif v in ('id','draw','w','z','blank_index'):assert np.array_equal(d[v],k[v])
            if name=='fresh':assert not np.array_equal(d['noise'][self.sub],k['noise'])
        self.ids=d['id'][use]
        self.events=d['draw'][use]
        self.labels=d['z'][use]
        self.w=d['w'][use]*(2 if name=='fresh' else 1)
        self.mult=d['score'][use]
        self.fold=np.asarray([group_fold(t) for t in self.ids])
        assert len(set(zip(self.ids,self.events,strict=True)))==len(self.ids)
        self.num=len(self.ids)
        self.nid=len(np.unique(self.ids))
        with np.load(ROOT/'results'/src/'membership.npz') as members:
            raw=members['1_Flat_1_clean']
            assert np.array_equal(raw>0,members['fixed_1_clean'])
            assert np.all((raw==0)|d['good'])
            self.code=raw[use]
        f=d['flux'][use];e=d['err'][use]
        color=(f[:,2]>=5*e[:,2])&(f[:,3]>=3*e[:,3])&(f[:,0]<2*e[:,0])
        rf=np.maximum(f[:,1],e[:,1])
        color&=(f[:,2]>10**(.4*.8)*rf)&(f[:,2]>10**(-.4*.45)*f[:,3])
        with np.errstate(invalid='ignore'):
            color&=rf/f[:,2]<10**(-.4*.70)*(f[:,2]/f[:,3])**1.03
        mode=Z[np.argmax(self.pdf(1),axis=1)]
        assert np.array_equal(self.code,color.astype('u1')+2*((mode>=6.15)&(mode<7.69)).astype('u1'))
        self.S=self.code>0
        self.n=int(self.S.sum());self.u=len(np.unique(self.ids[self.S]))
        assert (self.n,self.u)=={'K4':(489,272),'fresh':(483,276),'alt':(444,267)}[name]
        self.z=self.labels[self.S]
        self.sw=self.w[self.S];self.sw=self.sw/self.sw.sum()
        self.R=empirical(self.z,self.sw)
        self.parent_R=empirical(self.labels,self.w)
        assert np.all(self.labels!=2.5)
        assert np.isclose(self.sw@(self.z<=2.5),self.R[:10].sum())
        assert np.isclose(self.w.sum(),d['w'][use].sum()*(2 if name=='fresh' else 1))
    def pdf(self,j):
        arr=np.load(self.path/f'{j}.npy',mmap_mode='r')
        if self.name=='fresh':
            orig=np.load(CACHE/'virtual'/f'{j}.npy',mmap_mode='r')
            assert np.array_equal(arr[np.delete(np.arange(len(arr)),self.which)],orig)
        p=arr[self.which]
        assert p.shape==(self.num,601) and np.isfinite(p).all() and (p>=0).all()
        return p

def empirical(z,w):
    return np.bincount(np.minimum(59,np.floor(z*4).astype(int)),weights=w,minlength=60)/w.sum()
def ess(ids,w):
    weight=np.bincount(np.unique(ids,return_inverse=True)[1],weights=w)
    return weight.sum()**2/(weight@weight)

def integrals(pdf):
    # Direct integration over each 0.025 affine segment. Moment contribution
    # follows from exact integration of z times an affine function on each cell.
    a=pdf[:,:-1];b=pdf[:,1:]
    L=(a+b).reshape(len(a),60,10).sum(2)/80
    M=(a*(Z[:-1]*3+1/40)+b*(Z[:-1]*3+2/40)).reshape(len(a),60,10).sum(2)/240
    assert np.max(abs(L.sum(1)-1))<2e-12
    assert np.all(M+2e-12>=L*BINS[:-1]) and np.all(M<=L*BINS[1:]+2e-12)
    return L,M

def fit(A,w,ids,variant='plain',tol=1e-5,limit=200):
    """No labels passed. A has integrated mass over 60 equal bins."""
    assert variant in VARIANTS and len(w)>0 and len(w)==len(A)==len(ids)
    assert np.isfinite(A).all() and (A>=0).all() and np.all(A.sum(1)>0)
    assert np.all(np.isfinite(w)&(w>0))
    blur=variant=='smooth'
    W=w/w.sum()
    C=np.ascontiguousarray(A@KERNEL if blur else A)
    neff=ess(ids,w)
    pseudo=.5/neff if variant=='add_half' else 0.
    theta=np.ones(60)/60
    lp=np.log(theta)
    trace=[];trajectory=[];logp=[];diff=[];l1=np.nan
    with np.errstate(divide='ignore'):logK=np.log(KERNEL)
    for t in range(limit+1):
        den=C@theta
        assert np.all(den>0),'Training row without profile support.'
        score=W@np.log(den*4)
        obj=score+(pseudo*np.log(theta).sum() if pseudo else 0.)
        trace.append([score,obj])
        diff.append(l1)
        if blur:
            trajectory.append(KERNEL@theta)
            logp.append(logsumexp(logK+lp[None,:],axis=1))
        else:
            trajectory.append(theta)
            logp.append(lp)
        if l1<tol or t==limit:break
        factor=C.T@(W/den)
        new=theta*factor+pseudo
        norm=new.sum()
        new/=norm
        with np.errstate(divide='ignore'):
            lp=np.log(new) if pseudo else lp+np.log(factor)-np.log(norm)
        l1=np.abs(new-theta).sum()
        theta=new
    hist=np.array(trajectory);lps=np.array(logp);tr=np.asarray(trace)
    assert np.allclose(np.exp(lps),hist,rtol=2e-10,atol=1e-300)
    assert np.min(np.diff(tr[:,1]),initial=0)>-1e-11
    assert abs(hist.sum(1)-1).max()<2e-12
    return dict(pi=hist,logpi=lps,score=tr[:,0],obj=tr[:,1],l1=np.asarray(diff),steps=t,
                stop='tolerance' if l1<tol else 'limit',pseudo=pseudo,ess=neff)
def snapshot(fit,t=-1):
    return fit['pi'][t],fit['logpi'][t]

def aggregate(L,M,w,prior):
    """Weighted stack and exact z mean, retaining multiplicative log support."""
    pi,logpi=prior
    den=L@pi
    assert np.all(den>0),'Evaluation row requires log normalization.'
    W=w/w.sum()
    mult=W/den
    h=mult@L
    q=pi*h
    mu=(mult@M)@pi
    with np.errstate(divide='ignore'):logq=logpi+np.log(h)
    assert abs(q.sum()-1)<3e-11
    return q,logq,mu
def log_mass(x):
    with np.errstate(divide='ignore'):return np.log(x)
def evaluate(q,lq,mu,R):
    val=R>0
    if not np.isfinite(lq[val]).all():raise FloatingPointError('Unsupported bin carrying reference mass.')
    ce=-R[val]@lq[val]
    kl=R[val]@(np.log(R[val])-lq[val])
    return dict(mean=mu,fg=q[:10].sum(),kl=kl,ce=ce,first=q[0],raw_underflow=int((val&(q==0)).sum()))
def scores(c,A,M,p):
    q,lq,mu=aggregate(A[c.S],M[c.S],c.sw,p)
    return evaluate(q,lq,mu,c.R)
def read_prior(c,m):
    file=(ROOT/'results/late_prior.npz' if c.name=='fresh' and m==1
          else ROOT/'results'/c.src/f'prior_{m}.npz')
    return dict(np.load(file)) if c.name!='fresh' or m==1 else None
