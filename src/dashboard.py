"""Read-only data model for the local dashboard. Fixed datasets only."""
from core import *
import csv
from scipy.optimize import nnls
from scipy.special import softmax
NAMES=('virtual','real','legacy','expansion','interior','virtual_alt','validation_k8')
def real(name):return name in ('real','legacy','expansion','interior')
def catalogue():
    return [v for v in NAMES if (R/v/'checks.json').is_file() and (H/v/'inputs.npz').is_file()]
def checked(p):
    name=p['name'];b=int(p['b']);m=int(p['method']);prior=str(p['prior'])
    if not (name in catalogue() and 0<=b<4 and 0<=m<len(METHOD)):raise ValueError('Unknown data or method')
    s=preset(b)
    for k in ['a','xmax','b0','b1','k','primary','secondary','veto','tau']:
        if k in p:s[k]=float(p[k])
        lo,hi=dict(a=(0,3),xmax=(-1.5,2),b0=(-1,5),b1=(-1,4),k=(1,3),primary=(0,50),secondary=(0,50),veto=(0,50),tau=(0,1))[k]
        if not lo<=s[k]<=hi:raise ValueError('Invalid threshold')
    for k,allowed in [('branch',('D','P','both','Donly','Ponly','union','matched')),('quality',('raw','clean','evidence')),('rule',('mode','q'))]:
        s[k]=p.get(k,s[k])
        if s[k] not in allowed:raise ValueError('Unsupported rule')
    ref=p.get("ref","z")
    if ref not in ["z","zchi2"] or ((real(name) or len(METHOD)==2) and ref!="z"):raise ValueError("Invalid reference")
    if prior not in ("EM","Flat","Label") and (not prior.isdigit() or len(prior)>3):raise ValueError("Invalid prior")
    return s|dict(name=name,method=m,prior=prior,ref=ref)
@lru_cache(maxsize=6)
def data(name):return Bag(**dict(np.load(H/name/'inputs.npz')))
@lru_cache(maxsize=16)
def curve(name,m):return np.load(H/name/f'{m}.npy',mmap_mode='r')
@lru_cache(maxsize=40)
def history(name,m,raw):
    k=str(m)+('_raw' if real(name) and raw else '')
    return dict(np.load(R/name/f'prior_{k}.npz'))
def get_pi(h,prior):
    if prior=='Label':return h['label']
    t={'Flat':0,'EM':int(h['steps'])}.get(prior)
    if t is None:t=int(prior)
    if not 0<=t<=int(h['steps']):raise ValueError('Iteration unavailable')
    return h['pi'][t]
@lru_cache(maxsize=10)
def forecast(name,m,raw,prior):
    u=get_pi(history(name,m,raw),prior)
    return post(curve(name,m),u)
def apply(s):
    d=data(s['name']);o=forecast(s['name'],s['method'],s['quality']=='raw',s['prior'])
    return o,choose(d,s,lift(d,o.peak),lift(d,o.q[:,s['b']]))
def ident(d,i):
    return str(d.id[i])+(f'/{int(d.draw[i])+1}' if hasattr(d,'z') else '')
def keyindex(d,key):
    name,_,num=key.partition('/')
    i=np.flatnonzero((d.id==name)&(d.draw==int(num or 1)-1))
    if not i.size:raise ValueError('No such ID or draw in this dataset')
    return int(i[0])
def cases(d,mask,n=12):
    return [ident(d,i) for i in np.flatnonzero(mask)[:n]]
def scan(s,d,g,o):
    b=s['b'];q=lift(d,o.q[:,b]);cur=g.selected;out=[]
    def add(k,a,override):
        out.append(dict(series=k,apply=override,**rates(d,a,b)))
    for h in C['scan']['breaks']:
        dd=colors(d,s|dict(b0=h)).D&g.keep
        add('Color',dd,dict(b0=h,branch='D'));add('Either · vary break',dd|g.P,dict(b0=h,branch='union'))
    for a in sorted(set([round(preset(b)['a']*i,2) for i in [.8,1,1.2]])):
        dd=colors(d,s|dict(a=a)).D&g.keep
        add('Either · slope',dd|g.P,dict(a=a,branch='union'))
    for tau in C['scan']['taus']:
        p=(q>tau)&g.keep
        add('Fit',p,dict(rule='q',tau=tau,branch='P'));add('Either · vary q',p|g.D,dict(rule='q',tau=tau,branch='union'))
    p=(lift(d,o.peak)>=W[b,0])&(lift(d,o.peak)<W[b,1])&g.keep
    add('Fit · mode',p,dict(rule='mode',branch='P'))
    add('Either · mode',p|g.D,dict(rule='mode',branch='union'))
    add('Current',cur,dict())
    return out
def grouped(d,sel):
    result={}
    for label,x,edges in [('Reference z',d.z,[0,2.5,4.12,6.15,7.69,9.51,11.94,15.01]),('F444W AB',getattr(d,'mag444',None),[-np.inf,24,26,27,28,29,np.inf]),
                          ('F158 σ (nJy)',d.err[:,4],np.unique(np.r_[-np.inf,np.quantile(d.err[:,4],[.25,.5,.75]),np.inf]))]:
        if x is None:continue
        rows=[]
        for a,b in zip(edges,edges[1:]):
            j=(x>=a)&(x<b)
            rows.append(dict(lo=a,hi=b,**counts(d,j),selected=int((j&sel).sum()),detection=ratio(d.w[j&d.detected].sum(),d.w[j].sum()),
                fraction=ratio(d.w[j&sel].sum(),d.w[j].sum())))
        result[label]=rows
    return result
@lru_cache(maxsize=7)
def revision(name):
    # Includes every estimator so the proof can remain fixed when changing method.
    files=[H/name/'inputs.npz',H/'library.npz',Path('cache/allowlist.json'),Path('cache/warnings.json'),Path(__file__).with_name('core.py'),Path(__file__),*sorted((R/name).glob('prior_*.npz'))]
    return hashlib.sha256(''.join(digest(p) for p in files).encode()).hexdigest()
def packed(s,d,sel):
    ids=members(d,sel)
    return dict(revision=revision(s['name']),dataset=s['name'],source=str(d.ihash),scores=str(d.phash),qc=str(getattr(d,'qc_hash','')),
        reference=s['ref'] if hasattr(d,'z') else None,mask=hashlib.sha256(np.packbits(sel).tobytes()).hexdigest(),n=len(ids),version=C['version'],window=W[s['b']],config=digest('config.json'))
def population(p,export=False):
    s=checked(p);name=s['name'];b=s['b'];m=s['method'];d=data(name)
    raw=s['quality']=='raw';hist=history(name,m,raw)
    lock=checked(p['lock']) if p.get('lock') else None
    if s["ref"]=="zchi2":d=Bag(**(vars(d)|dict(z=d.zchi2)))
    if lock and any(lock[k]!=s[k] for k in ('name','b','quality','ref')):raise ValueError('Release the sample before changing context.')
    o,g=apply(s);flat,g0=apply(s|dict(prior='Flat'));sim=not real(name)
    pick=apply(lock)[1].selected if lock else g.selected
    proof=packed(s,d,pick)
    if lock and p.get('proof') and p['proof']!=clean(proof):raise ValueError('Input or locked membership changed. Reset to reload.')
    u=compare(d,pick,o);f=compare(d,pick,flat)
    h=clean(dict(steps=hist['steps'],stop=str(hist['stop']),last=hist['l1'][-1],n=hist['n'],weight=hist['weight'],
           available=[i for i in C['em']['checkpoints'] if i<=hist['steps']],prior=get_pi(hist,s['prior']),objective=hist['objective'],l1=hist['l1']))
    if np.isinf(u.get("kl",0)) and s["prior"]!="Label":
        L=curve(name,m)[pick[d.good]]@quad()
        coeff=d.w[pick&d.good];coeff=coeff/coeff.sum()
        t=int(hist["steps"]) if s["prior"]=="EM" else (0 if s["prior"]=="Flat" else int(s["prior"]))
        ref=u['reference'];v=ref>0
        with np.errstate(divide="ignore"):
            logs=hist['logpi'][t]+np.log((coeff/(L@hist["pi"][t]))@L)
        u['logKL']=ref[v]@(np.log(ref[v])-logs[v])
    before=g0.selected;now=g.selected
    moved={k:cases(d,x) for k,x in dict(entered=now&~before,left=before&~now,retained=before&now).items()}
    rawmask=g.masks['raw'];active=g.sets['union']
    status=dict(parent=len(d.id),detected=d.detected.sum(),nFit=d.good.sum(),invalidD=(rawmask&~g.c.required).sum(),uncertainD=(rawmask&g.c.ambiguous).sum(),
        noFit=(rawmask&~d.good).sum(),neither=(g.keep&~active).sum(),instrument=(rawmask&~g.masks['clean']).sum(),
        conflict=(g.union&g.c.conflict).sum(),insufficient=(g.union&~g.c.evidence).sum(),noFitUnion=(g.union&~d.good).sum(),
        steps=int(((o.peak%0.25==0)&(o.peak>0)&(o.peak<15)&pick[d.good]).sum()),
        union={k:int((a&active).sum()) for k,a in g.masks.items()})
    if sim:
        target=(d.z>=W[b,0])&(d.z<W[b,1])
        status.update(target=counts(d,target),detTarget=counts(d,d.detected&target))
    r=dict(sim=sim,settings=s,lock=lock,proof=proof,hist=h,counts=status,active=u,flat=f,example=cases(d,pick),
          ci=boot(name,d,pick,flat,o) if sim else None,flow=change(d,before,now),moved=moved,
          baseline=rates(d,before,b),live=rates(d,now,b),liveBase=compare(d,before,flat),
          liveComposition=compare(d,now,flat),liveActive=compare(d,now,o),rows=tabs(d,g,b),selection=rates(d,pick,b),
          lowExamples=cases(d,pick&~d.good))
    if sim:
        r.update(bootRates=boot_rates(name,d,now,b),pr=scan(s,d,g,o),groups=grouped(d,now))
    if export:
        winCodes=[]
        for j in range(4):
            other=s if j==b else preset(j)|{k:s[k] for k in ('method','prior','name','quality','branch','rule','tau','primary','secondary','k','veto')}
            gs=apply(other)[1]
            winCodes.append(gs.D.astype(int)+2*gs.P.astype(int))
        mat=np.stack(winCodes)
        r.update(crossWindow=dict(note='Current active rule with per-band default lines on other windows. Bits 1 color and 2 fit. Counts by same event.',
             events=[dict(index=i,id=d.id[i],draw0=d.draw[i],codes=mat[:,i]) for i in np.flatnonzero(mat.any(0))]))
        r.update(config=C,full=[dict(index=i,id=d.id[i],draw0=d.draw[i],w=d.w[i],z=d.z[i] if sim else None,solved=d.good[i]) for i in members(d,pick)],
          diff={k:cases(d,x,len(d.id)) for k,x in dict(left=before&~now,entered=now&~before,retained=before&now).items()})
    if not sim:
        code=g.D.astype(int)+2*g.P.astype(int)
        r.update(map={str(d.id[i]):int(code[i]) for i in np.flatnonzero(code)})
    if p.get('page') in ('selection','sky'):
        valid=rawmask&np.isfinite(g.c.x)&np.isfinite(g.c.y)&g.c.required
        i=np.flatnonzero(valid)
        r.update(colors=[[ident(d,j),round(float(g.c.x[j]),5),round(float(g.c.y[j]),5),int(g.c.lim[j]),int(g.D[j])+2*int(g.P[j]),int(g.c.noncolor[j])] for j in i])
    return r
@lru_cache(maxsize=1)
def library():return dict(np.load(H/'library.npz'))
@lru_cache(maxsize=1)
def measured():return dict(np.load(H/'measurements.npz'))
def explain(d,i,m,k):
    # Recompute conditional models at the *current* peak, including jumps.
    lib=library();v=d.valid[i];f=d.flux[i];e=d.err[i]
    iv=np.divide(1,e,where=v,out=np.zeros(6));y=np.where(v,f,0)*iv
    sl=slice(0,31) if m<2 else slice(31,43 if m==2 else 49)
    grid=lib['grid'][k,sl];x=grid*iv
    if m<2:
        a=np.maximum(0,x@y)/(x*x).sum(1)
        log=-.5*((a[:,None]*x-y)**2).sum(1)
        weight=np.eye(len(x))[log.argmax()] if m==0 else softmax(log)
        coeff=a*weight;names=lib['discrete_names']
    else:
        vnorm=np.linalg.norm(x,axis=1)
        coeff=nnls(np.ascontiguousarray((x/vnorm[:,None]).T),y,maxiter=600)[0]/vnorm
        weight=coeff;names=lib['basis_names'][:len(coeff)]
    contrib=coeff[:,None]*grid;prediction=contrib.sum(0);resid=np.where(v,(f-prediction)*iv,np.nan)
    spectrum=coeff@lib['sed'][k,sl];j=np.nanargmax(abs(resid))
    return dict(z=Z[k],model=prediction,chi=np.nansum(resid**2),residuals=resid,worst=j,sed=spectrum,wave=lib['wave'],
           basis=[dict(name=names[u],value=weight[u],coefficient=coeff[u],flux=contrib[u]) for u in np.argsort(-weight) if weight[u]>0])
@lru_cache(maxsize=1)
def warning_table():
    return json.load(open('cache/warnings.json'))
def detail(p):
    s=checked(p);d=data(s['name']);b=s['b'];m=s['method'];o,g=apply(s);i=keyindex(d,p['id']);c=g.c;sim=not real(s['name'])
    val=lambda name:getattr(d,name)[i] if hasattr(d,name) else None
    r={k:val(k) for k in 'flux err valid detected good w draw z specz zchi2 score noise ra dec nn compact instrument instrument165 instrument841 tested skytested skyrepeat common flags guarded coverage native native_err raw_matched raw_err ninst nsky cell detector pilot_id bright_dist n_child aperture_mask det off_center'.split()}
    r.update(id=ident(d,i),D=c.D[i],P=g.Praw[i],group=int(g.D[i])+2*int(g.P[i]),eligible=g.keep[i],selected=g.selected[i],index=i)
    for k in vars(c):r[k]=getattr(c,k)[i]
    if sim:
        j=i//int(d.k);u=measured();assert u['id'][j]==d.id[i]
        r.update(input=dict(bands=u['bands'],flux=u['f'][j],err=u['e'][j]),cleanFlux=d.flux[i]-d.noise[i],fraction=val('aperture_fraction'))
    else:
        region='expansion' if s['name'] in ('interior','expansion') else 'pilot'
        r.update(warning=warning_table()[region].get(ident(d,i),{}))
    if not d.good[i]:return r
    j=d.good[:i].sum();L=curve(s['name'],m)[j];raw=s['quality']=='raw'
    pi=get_pi(history(s['name'],m,raw),s['prior']);ring=bins(L[None])[0]*pi[:,None]
    y=ring/((L@quad())@pi)
    # z knots occur twice at each bin edge. Keep both values, collapse only for mode search.
    pdf=np.zeros(601);np.maximum.at(pdf,np.arange(60)[:,None]*10+np.arange(11),y)
    main=int(pdf.argmax());assert Z[main]==o.peak[j]
    h=pdf[np.r_[True,np.diff(pdf)!=0]];loc=np.flatnonzero(np.r_[True,np.diff(pdf)!=0])
    peaks=loc[(h>np.r_[-1,h[:-1]])&(h>np.r_[h[1:],-1])]
    peaks=peaks[abs(Z[peaks]-Z[main])>=.5-1e-10]
    peaks=sorted(peaks,key=lambda k:-pdf[k])
    def rival(mask):
        x=np.where(mask,pdf,-1);k=x.argmax()
        return dict(z=Z[k],relative=x[k]/pdf[main],model=explain(d,i,m,k)['model']) if x[k]>0 else None
    r.update(peak=Z[main],q=o.q[j,b],allQ=o.q[j],tail=o.tail[j],mean=o.mean[j],distribution=y,flat=L,fit=explain(d,i,m,main),
        secondary=rival(np.isin(np.arange(len(Z)),peaks)),outside=rival((Z<W[b,0])|(Z>=W[b,1])),low=rival(Z<=2.5),
        tied=(pdf==pdf[main]).sum()>1,edge=bool(pdf[0]==pdf[main] or pdf[-1]==pdf[main]),
        step=bool(0<main<600 and main%10==0 and pi[main//10-1]!=pi[main//10]))
    other=[]
    for k in range(len(METHOD)):
        his=history(s['name'],k,raw)
        if s['prior'].isdigit() and int(s['prior'])>int(his['steps']):other.append(None);continue
        temp=post(curve(s['name'],k)[j:j+1],get_pi(his,s['prior']))
        other.append(dict(peak=temp.peak[0],q=temp.q[0,b]))
    r.update(others=other)
    return r
