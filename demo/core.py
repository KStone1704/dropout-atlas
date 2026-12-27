"""Synthetic six-band color, quadrature and fit helpers from the recording application."""
from pathlib import Path
import hashlib,json,time,os
import numpy as np
from types import SimpleNamespace as Bag
from functools import lru_cache
C=json.loads((Path(__file__).resolve().parents[1] / 'config.json').read_text())
APP=Path(__file__).resolve().parents[1]
LEARN=1000
def tuned():
    from synthetic import tune
    return dict(branch='P', rule='q', tau=tune()[0])
Z=np.round(np.linspace(0,15,601),10)
E=np.arange(61)*.25
B=C['bands']
W=np.array(C['windows'])
METHOD=['Best single','Template average','Blue pair','Mixed pair']
def clean(x):
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,np.ndarray):return clean(x.tolist())
    if isinstance(x,np.generic):return clean(x.item())
    if isinstance(x,float) and not np.isfinite(x):return None if np.isnan(x) else ('∞' if x>0 else '−∞')
    return x
def linear(z,lo,hi,moment=False):
    """Weights by integrating affine segment and z times segment on clipped cells."""
    x=z[:-1];h=np.diff(z)
    l=np.clip((lo-x)/h,0,1);r=np.clip((hi-x)/h,0,1)
    a=h*(r-l);b=h*(r*r-l*l)/2
    if moment:a,b=x*a+h*b,x*b+h*h*(r**3-l**3)/3
    return np.r_[a-b,0.]+np.r_[0.,b]
def quad(z=Z,edges=E,moment=False):
    assert edges[0]==z[0] and edges[-1]==z[-1] and min(np.diff(edges))>0 and min(np.diff(z))>0
    return np.array([linear(z,l,r,moment) for l,r in zip(edges,edges[1:])]).T
def preset(b):
    from synthetic import tune
    t=C['thresholds'];x=np.log10(np.array(C['pivot']))
    return dict(b=b,b0=t['b0'][b],b1=t['b1'],a=round((x[b+1]-x[b])/(x[b+2]-x[b+1]),2),
                xmax=round(max(t['minWidth'],2.5*t['continuumPower']*(x[b+2]-x[b+1])),2),
                k=1,primary=5,secondary=3,veto=2,rule='mode',tau=tune()[0],quality='clean',branch='union')
def colors(d,s):
    b=s['b'];i=b+1;j=b+2;f=d.flux;e=d.err;v=d.valid
    with np.errstate(all='ignore'):
        sn=np.where(v,f/e,np.nan)
        def color(a,c):return np.where((a>0)&(c>0),-2.5*np.log10(a/c),np.nan)
        x=color(f[:,i],f[:,j]);y=color(np.maximum(f[:,b],s['k']*e[:,b]),f[:,i])
        lim=(f[:,b]<s['k']*e[:,b])&v[:,b]
        required=v[:,:j+1].all(1)
        noncolor=(sn[:,i]>=s['primary'])&(sn[:,j]>=s['secondary'])&(sn[:,:b]<s['veto']).all(1)
        polygon=(x<s['xmax'])&(y>s['b0'])&(y>s['a']*x+s['b1'])
        D=required&noncolor&polygon
        ambiguous=required&noncolor&lim&(x<s['xmax'])&~polygon
        red=(sn[:,i]>=3)&(sn[:,j]>=3)
        depth=color(2*e[:,b],f[:,i]);deep=v[:,b]&v[:,i]&(depth>=C['thresholds']['b0'][b])
        blue=v[:,:b].any(1) if b else np.ones(len(x),bool)
        conflict=(sn[:,:b]>=3).any(1)
    return Bag(**{k:val for k,val in locals().items() if k in 'sn x y lim required noncolor polygon D ambiguous red depth deep blue conflict'.split()},evidence=red&deep&blue)
def bins(pdf):
    # Aligned primary edges: include both one-sided values at every jump.
    return pdf[:,np.arange(60)[:,None]*10+np.arange(11)]
def components(pdf):
    mass=pdf@quad()
    assert np.allclose(mass.sum(1),1,rtol=0,atol=3e-12)
    # Store per-bin maxima to update mode without downsampling.
    m=np.empty_like(mass);zbin=np.empty(mass.shape,np.int16)
    for j in range(60):
        u=pdf[:,j*10:j*10+11];m[:,j]=u.max(1);zbin[:,j]=j*10+u.argmax(1)
    return mass,m,zbin
def post(pdf,pi,comp=None):
    if comp is None:comp=components(pdf)
    mass,high,which=comp
    scale=pi*60
    total=mass@scale;ok=total>0
    idx=(high*scale).argmax(1)
    peak=Z[which[np.arange(len(total)),idx]].copy();peak[~ok]=np.nan
    mat=np.column_stack([linear(Z,0,2.5),linear(Z,0,15,True),*[linear(Z,*w) for w in W]])
    for j in range(mat.shape[1]):
        lo,hi=[(0,2.5),(0,15),*W][j]
        mat[:,j]=sum((a*linear(Z,max(lo,l),min(hi,r),j==1) for a,l,r in zip(scale,E,E[1:]) if r>lo and l<hi),start=np.zeros(601))
    with np.errstate(invalid='ignore',divide='ignore'):
        vals=(pdf@mat)/total[:,None]; probs=mass*scale/total[:,None]
    return Bag(peak=peak,q=np.clip(vals[:,2:],0,1),mean=vals[:,1],tail=np.clip(vals[:,0],0,1),prob=probs,ok=ok)
def choose(d,s,peak,q,c=None):
    b=s['b'];c=colors(d,s) if c is None else c
    P=((peak>=W[b,0])&(peak<W[b,1])) if s['rule']=='mode' else (q>s['tau'])
    raw=d.detected;clean_mask=raw&~getattr(d,'instrument',np.zeros(len(P),bool))
    masks=dict(raw=raw,clean=clean_mask,evidence=clean_mask&c.evidence)
    keep=masks[s['quality']]
    D=c.D
    sets=dict(D=D,P=P,both=D&P,union=D|P,Donly=D&~P,Ponly=P&~D,matched=P&c.noncolor)
    return Bag(**{k:keep&v for k,v in sets.items()},sets=sets,masks=masks,keep=keep,c=c,Praw=P,selected=keep&sets[s['branch']])
def lift(d,v):
    a=np.full((len(d.id),*v.shape[1:]),np.nan);a[d.good]=v;return a
