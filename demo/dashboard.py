"""Read-only data model for the local dashboard. Fixed datasets only."""
from core import *
from scipy.optimize import nnls
from scipy.special import softmax, logsumexp
from products import priors
from synthetic import fits, flat, sample, indices, library

def real(name):return name == 'expansion'
def checked(p):
    name=p['name'];b=int(p['b']);m=int(p['method']);prior=str(p['prior'])
    if b!=p['b'] or m!=p['method']: raise ValueError('Integer settings required')
    if not (name in ('expansion','census') and 0<=b<4 and 0<=m<len(METHOD)):raise ValueError('Unknown data or method')
    s=preset(b)
    for k in ['a','xmax','b0','b1','k','primary','secondary','veto','tau']:
        if k in p:s[k]=float(p[k])
        lo,hi=dict(a=(0,3),xmax=(-1.5,2),b0=(-1,5),b1=(-1,4),k=(.5,3),primary=(0,50),secondary=(0,50),veto=(0,50),tau=(0,1))[k]
        if not lo<=s[k]<=hi:raise ValueError('Invalid threshold')
    for k,allowed in [('branch',('D','P','both','Donly','Ponly','union')),('quality',('raw','clean','evidence')),('rule',('mode','q'))]:
        s[k]=p.get(k,s[k])
        if s[k] not in allowed:raise ValueError('Unsupported rule')
    ref=p.get('ref','model')
    if ref!='model' or prior not in ('Flat','EM'):raise ValueError('Invalid reference/prior')
    if prior=='EM' and (m!=1 or name!='expansion' or b!=1 or s['quality']=='raw'):raise ValueError('Unavailable EM prior')
    if name=='census' and (b!=1 or s['quality']=='raw'):raise ValueError('Unsupported simulation')
    return s|dict(name=name,method=m,prior=prior,ref=ref)

@lru_cache(maxsize=6)
def data(name):
    if not real(name):raise ValueError('Observed data required')
    return sample('real')
def curve(name, m):
    return fits('real')[m]
def prior_mass(prior):
    if prior=='Flat':return np.full(60,1/60.)
    # Subdivide aligned prior bins to preserve both one-sided limits.
    # This preserves both limits at a jump, including in the mode search.
    assert LEARN%250==0
    n=LEARN//250
    return np.repeat(priors('real',1,LEARN)['pi'][-1]/n,n)

@lru_cache(maxsize=10)
def forecast(name,m,prior):
    if prior == 'Flat': return flat('real', m)
    return post(curve(name, m), prior_mass(prior))
def apply(s):
    d=data(s['name']);o=forecast(s['name'],s['method'],s['prior'])
    return o,choose(d,s,lift(d,o.peak),lift(d,o.q[:,s['b']]))
def ident(d,i):
    return str(d.id[i])
def keyindex(d,key):
    name,_,num=key.partition('/')
    if _ or num:raise ValueError('Invalid source ID')
    i=np.flatnonzero(d.id==name)
    if not i.size:raise ValueError('No such ID or draw in this dataset')
    return int(i[0])
def explain(d,i,m,k):
    # Recompute conditional models at the *current* peak, including jumps.
    lib=library();v=d.valid[i];f=d.flux[i];e=d.err[i]
    iv=np.divide(1,e,where=v,out=np.zeros(6));y=np.where(v,f,0)*iv
    sl=indices(m)
    grid=lib['grid'][k,sl];x=grid*iv
    if m<2:
        a=np.maximum(0,x@y)/(x*x).sum(1)
        log=-.5*((a[:,None]*x-y)**2).sum(1)
        weight=np.eye(len(x))[log.argmax()] if m==0 else softmax(log)
        coeff=a*weight;names=lib['names'][sl]
    else:
        vnorm=np.linalg.norm(x,axis=1)
        coeff=nnls(np.ascontiguousarray((x/vnorm[:,None]).T),y,maxiter=600)[0]/vnorm
        weight=coeff;names=lib['names'][sl]
    contrib=coeff[:,None]*grid;prediction=contrib.sum(0);resid=np.where(v,(f-prediction)*iv,np.nan)
    spectrum=coeff@lib['sed'][k,sl];j=np.nanargmax(abs(resid))
    return dict(profile=(-2*log.max() if m<2 else np.nansum(resid**2)),z=Z[k],model=prediction,chi=np.nansum(resid**2),residuals=resid,worst=j,sed=spectrum,wave=lib['wave'],
           basis=[dict(name=names[u],value=weight[u],coefficient=coeff[u],flux=contrib[u]) for u in np.argsort(-weight) if weight[u]>0])
@lru_cache(maxsize=64)
def log_support(name,i,m):
    """Display-only recovery of relative heights that vanish in the stored density."""
    d=data(name);v=d.valid[i]
    iv=np.divide(1,d.err[i],where=v,out=np.zeros(6))
    y=np.where(v,d.flux[i],0)*iv
    sl=indices(m)
    x=library()['grid'][:,sl]*iv
    if m<2:
        amp=np.maximum(x@y,0)/np.sum(x*x,axis=2)
        log=-.5*np.sum((amp[:,:,None]*x-y)**2,axis=2)
        return log.max(1) if m==0 else logsumexp(log,axis=1)-np.log(x.shape[1])
    a=x/np.linalg.norm(x,axis=2,keepdims=True)
    return np.asarray([-.5*nnls(np.ascontiguousarray(u.T),y,maxiter=600)[1]**2 for u in a])

def detail(p):
    s=checked(p);d=data(s['name']);b=s['b'];m=s['method'];o,g=apply(s);i=keyindex(d,p['id']);c=g.c
    val=lambda name:getattr(d,name)[i] if hasattr(d,name) else None
    r={k:val(k) for k in 'flux err valid detected good w draw z specz zchi2 score noise ra dec nn compact instrument instrument165 instrument841 tested skytested skyrepeat common flags guarded coverage native native_err raw_matched raw_err ninst nsky cell detector v4_id v4_sep full pilot_id bright_dist n_child aperture_mask det off_center'.split()}
    r.update(id=ident(d,i),D=c.D[i],P=g.Praw[i],group=int(g.D[i])+2*int(g.P[i]),eligible=g.keep[i],selected=g.selected[i],index=i)
    for k in vars(c):r[k]=getattr(c,k)[i]
    r.update(warning={}, bright_dist=100, native=d.clean[i], native_err=d.err[i],
             raw_matched=d.flux[i], raw_err=d.err[i], full=True)
    if not d.good[i]:return r
    j=d.good[:i].sum();L=curve(s['name'],m)[j]
    pi=prior_mass(s['prior']);ring=bins(L[None])[0]*pi[:,None]
    y=ring/((L@quad())@pi)
    # z knots occur twice at each bin edge. Keep both values, collapse only for mode search.
    pdf=np.zeros(601);np.maximum.at(pdf,np.arange(60)[:,None]*10+np.arange(11),y)
    main=int(pdf.argmax());assert Z[main]==o.peak[j]
    h=pdf[np.r_[True,np.diff(pdf)!=0]];loc=np.flatnonzero(np.r_[True,np.diff(pdf)!=0])
    peaks=loc[(h>np.r_[-1,h[:-1]])&(h>np.r_[h[1:],-1])]
    peaks=peaks[abs(Z[peaks]-Z[main])>=.5-1e-10]
    peaks=sorted(peaks,key=lambda k:-pdf[k])
    def rival(mask,recover=False):
        x=np.where(mask,pdf,-1);k=x.argmax()
        if x[k]>0:
            return dict(z=Z[k],relative=x[k]/pdf[main],model=explain(d,i,m,k)['model'])
        if not recover:return None
        # A density below floating-point range is not a tie at z=0.
        # Recover only the constrained best fit, leaving all archived weights intact.
        cells=np.arange(60)[:,None]*10+np.arange(11)
        factor=np.zeros_like(pdf)
        np.maximum.at(factor,cells,pi[:,None])
        if not (factor[mask]>0).any():return None
        with np.errstate(divide='ignore'):
            score=log_support(s['name'],int(i),m)+np.log(factor)
        k=int(np.argmax(np.where(mask,score,-np.inf)))
        if not np.isfinite(score[k]) or score[k]>score[main]:return None
        return dict(z=Z[k],relative=None,logRatio=score[k]-score[main],model=explain(d,i,m,k)['model'])
    r.update(peak=Z[main],q=o.q[j,b],allQ=o.q[j],tail=o.tail[j],mean=o.mean[j],distribution=y,flat=L,fit=explain(d,i,m,main),
        secondary=rival(np.isin(np.arange(len(Z)),peaks)),outside=rival((Z<W[b,0])|(Z>=W[b,1]),True),low=rival(Z<=2.5,True),
        tied=(pdf==pdf[main]).sum()>1,edge=bool(pdf[0]==pdf[main] or pdf[-1]==pdf[main]),
        step=bool(0<main<600 and main%10==0 and pi[main//10-1]!=pi[main//10]))
    other=[]
    for k in range(len(METHOD)):
        temp=forecast(s['name'],k,'Flat')
        other.append(dict(peak=temp.peak[j],q=temp.q[j,b]))
    r.update(others=other)
    return r
