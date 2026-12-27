"""Dropout Atlas · common quadrature, fitting inputs and selection. Run at V3 root."""
from pathlib import Path
import hashlib,json,time,os
import numpy as np
from types import SimpleNamespace as Bag
from functools import lru_cache
C=json.loads((Path(__file__).resolve().parents[1] / 'config.json').read_text())
V=Path('../Dropout_Atlas_v2/cache')
R=Path('results')
H=Path('cache/roman')
Z=np.round(np.linspace(0,15,601),10)
E=np.arange(61)*.25
B=C['bands']
W=np.array(C['windows'])
METHOD=['MIN','BAY','FSPS','FSPS + Larson']
def digest(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def clean(x):
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,np.ndarray):return clean(x.tolist())
    if isinstance(x,np.generic):return clean(x.item())
    if isinstance(x,float) and not np.isfinite(x):return None if np.isnan(x) else ('∞' if x>0 else '−∞')
    return x
def dump(path,x):
    path=Path(path);tmp=path.with_suffix(path.suffix+'.part')
    tmp.write_text(json.dumps(clean(x),ensure_ascii=False,allow_nan=False,separators=(',',':')))
    tmp.replace(path)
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
def prior_fit(L,w,widths,limit=200,tol=1e-5,init=None):
    """L contains integrated bin masses, never posterior updates. No target labels."""
    if (L.ndim!=2 or L.shape!=(len(w),len(widths)) or not all(np.isfinite(v).all() for v in [L,w,widths])
        or np.any(w<=0) or len(w)==0 or np.any(widths<=0) or np.any(L<0)):raise ValueError('invalid support/weights')
    pi=widths/widths.sum() if init is None else init/init.sum()
    if not np.all(np.isfinite(pi)&(pi>=0)):raise ValueError('invalid prior')
    # Row scaling preserves responsibilities even for extremely small inputs.
    scale=L.max(1)
    if np.any(scale<=0):raise ValueError('empty likelihood')
    ell=np.ascontiguousarray(L/scale[:,None]/widths)
    ww=w/w.sum(); history=[]; loss=[]; dif=[]; zeros=[];change=np.nan;logpath=[np.log(pi,where=pi>0,out=np.full_like(pi,-np.inf))]
    for t in range(limit+1):
        den=ell@pi
        zeros.append(int((den<=0).sum()))
        if zeros[-1]:raise ValueError('zero mixture support')
        loss.append((np.log(den)+np.log(scale))@w)
        history.append(pi);dif.append(change)
        if t==limit or change<tol:break
        mult=ell.T@(ww/den)
        new=pi*mult
        norm=new.sum()
        with np.errstate(divide="ignore"):logpath.append(logpath[-1]+np.log(mult)-np.log(norm))
        new/=norm
        change=np.abs(new-pi).sum();pi=new
    assert np.min(np.diff(loss),initial=0)>-1e-7*max(1,w.sum()/1e5)
    return dict(pi=np.array(history),logpi=np.array(logpath),objective=np.array(loss),l1=np.array(dif),zero=np.array(zeros),
                stop='tolerance' if change<tol else 'limit',steps=t)
def empirical(z,w):
    a=np.histogram(z,E,weights=w)[0]
    assert np.isclose(a.sum(),w.sum())
    return a/a.sum()
def load_pair(name):
    interior=name=="interior"
    if interior:name="expansion"
    legacy=name=="legacy"
    if legacy:name="real"
    inp=Path('expansion/real.npz') if name=='expansion' else V/(name+'.npz')
    pth=Path('cache/pz_expansion.npz') if name=='expansion' else V/('pz_'+name+'.npz')
    d=dict(np.load(inp));p=dict(np.load(pth)); n=len(d['id'])
    assert str(p['input_hash'])==digest(inp) and np.array_equal(d['id'].astype(str),p['id'])
    assert str(p['grid_key'])==str(np.load(V/'pz_grid_600.npz')['fingerprint'])
    assert np.allclose(p['z'],Z,atol=1e-13,rtol=0) and np.array_equal(p['windows'],W)
    assert p['names'].tolist()==['MIN · COSMOS','BAY · COSMOS','NNLS · FSPS','NNLS · +Larson']
    use=d['valid'].astype(bool)&np.isfinite(d['flux'])&np.isfinite(d['err'])&(d['err']>0)
    A=d.get('detected',np.ones(n,bool));good=A&use[:,5]&(use.sum(1)>=3)
    assert np.array_equal(use,p['used']) and np.array_equal(A,p['detected'])
    assert np.all(p['status']==np.where(~A,1,np.where(good,0,2))[:,None])
    assert p['pdf'].shape==(n,4,len(Z)) and p['pdf'].dtype==np.float64
    for m in range(4):
        l=p['pdf'][good,m]
        assert np.isfinite(l).all() and l.min()>=0 and np.allclose(l@linear(Z,0,15),1,rtol=0,atol=2e-12)
        assert np.allclose(l@np.stack([linear(Z,*w) for w in W]).T,p['q'][good,m],rtol=0,atol=2e-12)
        assert np.array_equal(p['z'][np.argmax(l,1)],p['peaks'][good,m,0])
    if 'draw' in d:
        k=int(d['k']);ids=d['id'].reshape(-1,k)
        assert len(np.unique(ids))==len(ids) and (ids==ids[:,0,None]).all()
        assert (d['draw'].reshape(-1,k)==np.arange(k)).all() and (d['w']==d['weight']/k).all()
        assert use.all() and np.array_equal(A,d['score']>=6) and np.isclose(d['w'].sum(),56333)
        if name=='validation_k8':
            r=np.load(V/'virtual.npz');old=d['draw']<4
            for col in ('id','draw','z','detected','flux','err','noise','blank_index'):assert np.array_equal(d[col][old],r[col]),col
            assert not np.array_equal(d['noise'][~old],r['noise'])
        if name=='virtual_alt':
            r=np.load(V/'virtual.npz')
            for col in ('id','draw','z','w','blank_index'):assert np.array_equal(d[col],r[col])
    else:
        assert len(np.unique(d['id']))==n
        if name=='real':
            flags=dict(np.load('sky/flags.npz'));assert np.array_equal(flags['id'],d['id']);d.update(flags)
            assert d['instrument'].sum()==165 and (good&d['instrument']).sum()==156
            d["instrument165"]=d["instrument"].copy();d["qc_hash"]=digest("sky/flags.npz")
            if not legacy:
                new=dict(np.load("expansion/results/pilot_repeat.npz"))
                assert np.array_equal(new["id"],d["id"]) and np.all(new["instrument"][d["instrument165"]])
                for k in ("instrument","skyrepeat","tested","ninst","nsky","skytested"):
                    if k in new:d[k]=new[k]
                d['qc_hash']=digest("expansion/results/pilot_repeat.npz")
        if name=="expansion":
            d["instrument841"]=d["instrument"].copy()
            if not interior:
                path=Path("expansion/results/perimeter/tracks.npz");new=dict(np.load(path))
                assert np.array_equal(d['id'],new['id']) and np.array_equal(new['baseline'],d['instrument'])
                assert np.all(new['instrument'][d['instrument']]) and np.allclose(new['ra'],d['ra']) and np.allclose(new['dec'],d['dec'])
                for k in ("instrument","skyrepeat","tested","ninst","nsky","skytested"):d[k]=new[k]
                d['qc_hash']=digest(path)
        d.update(w=np.ones(n),draw=np.zeros(n,int),detected=A)
    d.update(id=d['id'].astype(str),valid=use,good=good,ihash=str(p['input_hash']),phash=digest(pth))
    return d,p
def preset(b):
    t=C['thresholds'];x=np.log10(np.array(C['pivot']))
    return dict(b=b,b0=t['b0'][b],b1=t['b1'],a=round((x[b+1]-x[b])/(x[b+2]-x[b+1]),2),
                xmax=round(max(t['minWidth'],2.5*t['continuumPower']*(x[b+2]-x[b+1])),2),
                k=1,primary=5,secondary=3,veto=2,rule='mode',tau=.5,quality='clean',branch='union')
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
def ratio(x,y):return x/y if y else np.nan
def counts(d,mask):
    a,w=np.unique(d.id[mask],return_inverse=True);w=np.bincount(w,d.w[mask])
    return dict(n=int(mask.sum()),ids=len(a),weight=w.sum(),ess=ratio(w.sum()**2,w@w))
def rates(d,sel,b,ref='z'):
    result=counts(d,sel)
    if not hasattr(d,ref):return result
    z=getattr(d,ref);good=np.isfinite(z)&(z>=0);T=(z>=W[b,0])&(z<W[b,1]);A=d.detected
    wt=lambda a:d.w[a].sum()
    r=wt(sel&T);n=wt(sel&good)
    return dict(**result,hits=(sel&T).sum(),hitIDs=len(np.unique(d.id[sel&T])),hitW=r,referenceN=(sel&good).sum(),
                precision=ratio(r,n),outside=ratio(n-r,n),low=ratio(wt(sel&good&(z<=2.5)),n),
                detection=ratio(wt(T&A),wt(T)),recall=ratio(r,wt(T&A)),recovery=ratio(r,wt(T)))
def compare(d,mask,out):
    a=mask[d.good]&out.ok;ix=np.flatnonzero(d.good)[a];w=d.w[ix]
    res=dict(**counts(d,mask),paired=len(ix),missing=mask.sum()-len(ix),missingW=d.w[mask].sum()-w.sum())
    if not len(ix):return res
    w=w/w.sum();p=w@out.prob[a];mean=w@out.mean[a];tail=w@out.tail[a]
    res.update(mean=mean,tail=tail,model=p)
    if hasattr(d,'z'):
        z=d.z[ix];r=empirical(z,w);keep=r>0
        with np.errstate(divide='ignore'):ce=-r[keep]@np.log(p[keep])
        res.update(reference=r,refMean=w@z,refTail=w@(z<=2.5),meanBias=mean-w@z,tailBias=100*(tail-w@(z<=2.5)),
                   ce=ce,kl=ce+r[keep]@np.log(r[keep]))
    return res
def newprior(d,L,m,raw=False):
    keep=np.ones(len(L),bool) if raw or not hasattr(d,'instrument') else ~d.instrument[d.good]
    fit=prior_fit(L[keep],d.w[d.good][keep],np.diff(E),C['em']['limit'],C['em']['tolerance'])
    fit.update(n=keep.sum(),weight=d.w[d.good][keep].sum(),method=m)
    if hasattr(d,'z'):fit.update(label=empirical(d.z[d.good][keep],d.w[d.good][keep]))
    return fit
def par(s):
    return {k:v for k,v in s.items() if k not in ('branch','quality')}
def tabs(d,sel,b):
    return {k:rates(d,getattr(sel,k),b) for k in ('D','P','both','union','Donly','Ponly','matched')}
def members(d,mask):
    return np.flatnonzero(mask)
def change(d,before,after):
    f=lambda a:counts(d,a)
    a,b=[np.unique(d.id[q]) for q in (before,after)]
    return dict(entered=f(after&~before),left=f(before&~after),retained=f(after&before),
        idEntered=len(np.setdiff1d(b,a)),idLeft=len(np.setdiff1d(a,b)),idRetained=len(np.intersect1d(a,b)))
@lru_cache(maxsize=3)
def multipliers(name):
    d=np.load(H/name/'inputs.npz');k=int(d['k']);h=d['stratum'][::k];rng=np.random.default_rng(C['boot']['seed'])
    a=np.zeros((C['boot']['n'],len(h)),np.int16)
    for s in np.unique(h):
        ix=np.flatnonzero(h==s);a[:,ix]=rng.multinomial(len(ix),np.full(len(ix),1/len(ix)),len(a))
    return a
def intervals(name,d,arr):
    # Reduce all draws of a given ID before resampling.
    k=int(d.k);t=np.asarray(arr).reshape(len(arr),-1,k).sum(-1)
    return multipliers(name)@t.T
def ci(x):
    x=x[np.isfinite(x)]
    return np.percentile(x,[2.5,97.5]) if len(x) else [None,None]
def boot(name,d,mask,flat,out):
    i=d.good;S=np.zeros(len(i),bool);S[i]=mask[i]&flat.ok&out.ok
    if not S.any():return {}
    a=d.w*S
    v=intervals(name,d,[a,a*(d.z<=2.5),a*d.z]+[np.nan_to_num(a*lift(d,x)) for o in [flat,out] for x in [o.tail,o.mean]])
    v=v[v[:,0]>0];r,m,f,x,e,y=(v[:,1:]/v[:,0,None]).T
    return {k:ci(u) for k,u in dict(refTail=r,refMean=m,flat=f,active=e,delta=e-f,flatBias=f-r,bias=e-r,
          flatMean=x,mean=y,meanBias=y-m,deltaAbs=np.abs(e-r)-np.abs(f-r)).items()}|dict(reps=len(r))
def boot_rates(name,d,mask,b):
    T=(d.z>=W[b,0])&(d.z<W[b,1]);a=d.detected
    v=intervals(name,d,[d.w*x for x in (T,T&a,T&mask,mask,mask&(d.z<=2.5))])
    with np.errstate(all='ignore'):
        t,u,h,s,f=v.T
        return {k:ci(val) for k,val in dict(detection=u/t,precision=h/s,recall=h/u,recovery=h/t,low=f/s).items()}
