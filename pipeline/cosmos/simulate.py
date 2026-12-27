"""Catalog-level repeats. Every eligible ID gets K paired draws before detection."""
from pathlib import Path
import json, argparse
import numpy as np
from scipy.stats import median_abs_deviation
from cosmos_aperture import fraction
import hashlib
C=json.load(open('config.json'))
def digest(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def clean(a):
    if isinstance(a,np.ndarray): return clean(a.tolist())
    if isinstance(a,np.generic): return clean(a.item())
    if isinstance(a,dict):return {k:clean(v) for k,v in a.items()}
    if isinstance(a,(tuple,list)):return [clean(v) for v in a]
    if isinstance(a,float) and not np.isfinite(a):return None
    return a


def simulate(source='cosmos',out='virtual',nmc=None):
    data=dict(np.load('cache/'+source+'.npz'))
    real=dict(np.load('cache/real.npz'))
    phot=json.load(open('cache/phot/summary.json'))
    seed=C['mc']['seed']
    k=nmc or C['mc']['k']
    ids=data['id']
    n=len(ids)
    assert len(set(ids))==n and data['flux'].shape==(n,6) and np.isfinite(data['flux']).all()
    r=fraction(data['radius'],data['n_sersic'],data['axis_ratio'])
    fill=~np.isfinite(r)
    r[fill]=.30
    assert (r>0).all() and (r<=1).all()
    syn=data['flux']*r[:,None]
    weights=1/np.asarray(phot['rnoise'])
    weights/=weights.sum()
    bg=[];floor=[]
    for t in range(phot['tiles']):
        d=np.load('cache/phot/tile%d/blanks.npz'%t)
        bg.append(d['matched'])
        local=json.load(open('cache/phot/tile%d/summary.json'%t))['local']
        floor.append(np.array(local)[d['quadrant']])
    bg=np.vstack(bg);floor=np.vstack(floor)
    sigma=median_abs_deviation(bg@weights,scale='normal')
    # Background covariance follows actual blank pairs. Remove pooled median per band.
    residuals=bg-np.median(bg,axis=0)
    gain=[]
    for j,noise in enumerate(phot['mad']):
        f,e=real['flux'][:,j],real['err'][:,j]
        bright=(f>100)&(f<5000)&(real['nn']>1.2)
        gain.append(np.median((e[bright]**2-noise**2)/f[bright]))
    gain=np.array(gain)
    assert np.all(gain>0)
    # One stream per ID makes paired draws invariant to sorting, subsetting and K.
    base=np.array([np.random.default_rng([seed,int(i)]).standard_normal((k,7)) for i in ids])
    from scipy.special import ndtr
    ix=(ndtr(base[:,:,0])*len(bg)).astype(int).ravel()
    sig2=np.repeat(np.maximum(0,syn)*gain,k,axis=0)
    noise=residuals[ix]+np.sqrt(sig2)*base[:,:,1:].reshape(-1,6)
    f=np.repeat(syn,k,axis=0)+noise
    e=np.sqrt(floor[ix]**2+sig2)
    score=f@weights/sigma
    detected=score>=6.
    assert np.isfinite(f).all() and np.isfinite(e).all() and (e>0).all()
    d={x:np.repeat(data[x],k) for x in ('id','z','zfinal','zchi2','specz','weight','stratum','z_sed','blend')}
    d.update(flux=f,err=e,valid=np.ones_like(f,bool),detected=detected,score=score,
             w=d['weight']/k,draw=np.tile(np.arange(k),n),seed=seed,k=k,noise=noise,
             blank_index=ix,aperture_fraction=np.repeat(r,k),sed=data['sed'],source_hash=digest('cache/'+source+'.npz'))
    assert np.isclose(d['w'].sum(),data['weight'].sum())
    dst=Path('cache/'+out+'.npz')
    tmp=dst.with_suffix('.tmp')
    with tmp.open('wb') as file:np.savez(file,**d)
    tmp.replace(dst)
    summary=dict(source=source,sed=str(d['sed']),seed=seed,k=k,n=n,rows=len(f),detected=detected.sum(),detected_ids=detected.reshape(n,k).any(1).sum(),weights=weights,sigma=sigma,gain=gain,threshold=6,
                 negative=(f[detected]<0).sum(0),nblank=len(bg),q16_50_84=np.quantile(r,[.16,.5,.84]),fallback=fill.sum(),
                 zref_missing=(~np.isfinite(data['z'])).sum(),spec=np.isfinite(data['specz']).sum(),effective_frame=d['w'].sum(),
                 corr=np.corrcoef(np.clip(residuals/phot['mad'],-4,4).T),hash=digest(dst))
    print(json.dumps(clean(summary),indent=2,ensure_ascii=False))
    dst.with_suffix('.json').write_text(json.dumps(clean(summary),indent=2,ensure_ascii=False))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',default='cosmos')
    parser.add_argument('--out',default='virtual')
    parser.add_argument('--nmc',type=int)
    simulate(**vars(parser.parse_args()))
