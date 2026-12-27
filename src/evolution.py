"""Precompute full slider tracks from V3 archived priors. No refitting, no label feedback."""
from dashboard import *
from scipy.special import logsumexp
@lru_cache(maxsize=5)
def matrices(name,m):
    L=curve(name,m)
    mass,high,loc=components(L)
    return mass,L@quad(moment=True),high,loc

def trace(s,lock):
    name=s['name'];m=s['method'];b=s['b'];d=data(name);sim=not real(name)
    if s['ref']=='zchi2':d=Bag(**(vars(d)|dict(z=d.zchi2)))
    raw=s['quality']=='raw'
    h=history(name,m,raw);n=int(h['steps'])
    A,J,hi,loc=matrices(name,m)
    g=apply(s|dict(prior='Flat'))[1]
    parents=np.flatnonzero(d.good)
    # q computed by the same split affine integration. No plotting bins used.
    L=curve(name,m)
    if not lock and s['rule']=='q':
        lo,up=W[b]
        M=np.array([linear(Z,max(l,lo),min(r,up)) if r>lo and l<up else np.zeros_like(Z) for l,r in zip(E,E[1:])]).T
        Q=L@M
    selector=apply(lock)[1].selected if lock else g.selected
    proof=packed(s,d,selector)
    def summarize(mask):
        jj=np.flatnonzero(mask[parents]);ix=parents[jj]
        w=d.w[ix];norm=w.sum()
        if norm:w=w/norm
        result=dict(n=int(mask.sum()),ids=len(np.unique(d.id[mask])),paired=len(ix),weight=norm)
        if sim and norm:
            z=d.z[ix]
            result.update(reference=empirical(z,w),refMean=w@z,refTail=w@(z<=2.5))
        return jj,w,result
    def score(summary,model,mean,lg):
        out=dict(model=model,mean=mean,tail=model[:10].sum())
        if sim:
            r=summary['reference'];u=r>0
            with np.errstate(divide='ignore'):
                kl=r[u]@(np.log(r[u])-np.log(model[u]))
            out.update(kl=kl,meanBias=mean-summary['refMean'],tailBias=100*(out['tail']-summary['refTail']))
            if not np.isfinite(kl):
                out['logKL']=r[u]@(np.log(r[u])-lg[u])
        return out
    def stacked(j,w,summary,t):
        if not len(j):return {}
        pi=h['pi'][t];a=A[j];den=a@pi
        if np.any(den<=0):raise ValueError('unsupported probability')
        c=w/den
        weight=c@a
        with np.errstate(divide='ignore'):lg=h['logpi'][t]+np.log(weight)
        return score(summary,weight*pi,c@(J[j]@pi),lg)
    rows=[]
    fixed=summarize(selector)
    f=stacked(*fixed,0)
    if lock:base=selector
    else:base=g.selected
    for t,pi in enumerate(h['pi']):
        if lock or t==0:
            mask=base;j,w,stats=fixed;flat=f
        else:
            if s['rule']=='mode':
                win=(hi*(pi*60)).argmax(1)
                z=Z[loc[np.arange(len(win)),win]]
                q=np.zeros(len(win))
            else:
                z=np.zeros(len(A));q=np.clip((Q@(pi*60))/(A@(pi*60)),0,1)
            mask=choose(d,s,lift(d,z),lift(d,q),g.c).selected
            j,w,stats=summarize(mask)
            flat=stacked(j,w,stats,0)
        val=stacked(j,w,stats,t)
        rec=dict(**stats,t=t,flat=flat,active=val,entered=int((mask&~base).sum()),left=int((base&~mask).sum()),mask=hashlib.sha256(np.packbits(mask).tobytes()).hexdigest())
        rows.append(rec)
    return dict(rows=rows,proof=proof,steps=n,stop=str(h['stop']),l1=h['l1'],objective=h['objective'],learn=h['n'],weight=h['weight'])
@lru_cache(maxsize=12)
def cached(value):
    s,lock=json.loads(value)
    return clean(trace(s,lock))
def evolution(p):
    s=checked(p);lock=checked(p['lock']) if p.get('lock') else None
    s['prior']='Flat'
    if lock:
        if any(s[k]!=lock[k] for k in ['name','b','quality','ref']):raise ValueError('different sample')
        for k in s:
            if k not in ('method','prior'):s[k]=lock[k]
    out=cached(json.dumps([s,lock],sort_keys=True))
    if lock and p.get('proof') and p['proof']!=out['proof']:raise ValueError('stale lock')
    return out
