"""Reconstruct the K4 handoff without any production or exploratory module imports.
Also verify BAY on fresh and alternative data, and the K4 grouped profile-score test."""
from pathlib import Path
import os,json,hashlib,math
import numpy as np
import pandas as pd
from scipy.special import rel_entr

V=Path(os.environ['V3'])
OUT=Path('results')
offer=json.loads((OUT/'optional.json').read_text())
trained=np.load(OUT/'trajectories.npz')
traces=pd.read_csv(OUT/'chain.csv')
folds=pd.read_csv(OUT/'fold_scores.csv')
cohorts=pd.read_csv(OUT/'cohorts.csv')
rows=[];checks=[];regional=[]
methods=['MIN','BAY','FSPS','FSPS + Larson']
g=np.arange(601)/40
# Reflect the source index manually for each of nine Gaussian offsets.
K=np.zeros((60,60))
for j in range(60):
    for off in range(-4,5):
        i=j+off
        if i<0:i=-i-1
        if i>59:i=119-i
        K[i,j]+=math.exp(-(off*off)/2)
K/=K.sum(axis=0,keepdims=True)
assert np.max(abs(K-K.T))<1e-15
def rebuild(probs,weight,ids,kind,expected=None):
    coeffs=np.ones(60)/60
    window=K if kind=='smooth' else np.eye(60)
    ww=weight/weight.sum()
    # Reconstruct group ESS via dictionary sums, independent of row order.
    grouped={}
    for key,w in zip(ids,ww,strict=True):grouped[key]=grouped.get(key,0)+w
    c=.5*sum(w*w for w in grouped.values()) if kind=='add_half' else 0
    # Explicit dense responsibilities, normalized per object.
    effective=probs@window
    output=[window@coeffs]
    for step in range(1,201):
        raw=effective*coeffs
        raw/=raw.sum(1,keepdims=True)
        update=np.einsum('i,ib->b',ww,raw)+c
        update/=update.sum()
        output.append(window@update)
        if np.linalg.norm(update-coeffs,1)<1e-5:break
        coeffs=update
    out=np.array(output)
    if expected is not None:
        assert out.shape==expected.shape
        assert np.max(abs(out-expected))<2e-11
    return out
def integrate(seg,prior,w):
    # Direct midpoint (Simpson) quadrature per linear likelihood segment for
    # posterior mass and its exact first moment, independently of production.
    z=g[np.arange(60)[:,None]*10+np.arange(11)]
    F=seg*prior[None,:,None]
    L,R=F[:,:,:-1],F[:,:,1:]
    a,b=z[:,:-1],z[:,1:]
    prob=(L+2*(L+R)+R).sum(axis=2)/240
    mean=(L*a+(L+R)*(a+b)+R*b).sum(axis=(1,2))/240
    norm=prob.sum(1)
    total=(w/w.sum())@(prob/norm[:,None])
    return total,(w/w.sum())@(mean/norm)
def true_kl(ref,mass):
    return float(rel_entr(ref,mass).sum())
def verify(test,actual,key):
    if not np.allclose(test,actual,rtol=0,atol=3e-10):raise ValueError((key,test,actual))
for name,folder in [('K4','virtual'),('fresh','validation_k8'),('alt','virtual_alt')]:
    data=V/'cache/roman'/folder
    u=dict(np.load(data/'inputs.npz'))
    archive=V/'results'/folder
    use=u['detected']&(u['draw']>=4 if name=='fresh' else True)
    ids=u['id'][use];w=u['w'][use]*(2 if name=='fresh' else 1)
    location=use[u['detected']]
    bay=np.load(data/'1.npy',mmap_mode='r')[location]
    y=u['flux'][use];e=u['err'][use]
    with np.errstate(divide='ignore',invalid='ignore'):
        x=-2.5*np.log10(y[:,2]/y[:,3]);d=-2.5*np.log10(np.maximum(e[:,1],y[:,1])/y[:,2])
    C=(y[:,0]/e[:,0]<2)&(y[:,2]/e[:,2]>=5)&(y[:,3]/e[:,3]>=3)&(x<.45)&(d>.8)&(d>1.03*x+.7)
    z=g[bay.argmax(1)]
    P=(z>=6.15)&(z<7.69)
    choose=P|C
    lock=pd.read_csv(archive/'locked.csv',dtype={'id':str})
    if name=='fresh':lock=lock[lock.draw>=4]
    idx=np.flatnonzero(use)[choose]
    assert np.array_equal(idx,lock['index'])
    assert np.array_equal(ids[choose],lock.id) and np.array_equal(u['draw'][idx],lock.draw)
    assert np.array_equal(C[choose],lock.color) and np.array_equal(P[choose],lock.fit)
    yref=u['z'][idx];ws=w[choose]
    r=np.histogram(yref,bins=np.arange(61)/4,weights=ws)[0]/ws.sum()
    answer=cohorts[cohorts['sample']==name].iloc[0]
    assert int(answer.n)==len(idx) and int(answer.ids)==len(set(ids[choose]))
    verify(answer.fg,ws@(yref<=2.5)/ws.sum(),'foreground ref')
    if name=='K4':verify(r,offer['reference']['mass'],'histogram')
    for j in (range(4) if name=='K4' else [1]):
        knots=np.load(data/f'{j}.npy',mmap_mode='r')[location]
        cells=np.lib.stride_tricks.sliding_window_view(knots,11,axis=1)[:,::10]
        A=np.trapezoid(cells,dx=.025,axis=2)
        assert np.max(abs(A.sum(1)-1))<2e-12
        for kind in ['plain','smooth','add_half']:
            target=trained[f'{name}_{j}_{kind}_pi']
            h=rebuild(A,w,ids,kind,target)
            mass,mean=integrate(cells[choose],h[-1],ws)
            fg=mass[:10].sum()
            kl=true_kl(r,mass)
            table=traces[(traces['sample']==name)&(traces.method==methods[j])&(traces.variant==kind)]
            comp=table.iloc[-1]
            verify(kl,comp.kl,'KL')
            verify(fg,comp.fg,'tail')
            assert np.isfinite(kl)
            if name=='K4' and kind!='plain':
                e=offer['variants'][kind][str(j)]
                verify(e['prior'],h[-1],'prior')
                verify(e['mass'],mass,'mass')
                for k,v in dict(mean=mean,fg=fg,kl=kl,ce=kl-rel_entr(r,np.ones(60)).sum(),steps=len(h)-1).items():verify(e[k],v,k)
            if name=='K4' and j==1 and kind=='plain':
                # At every published checkpoint check chain rule, even where
                # individual bin contributions have either sign.
                for _,row in table.iterrows():
                    v,mu=integrate(cells[choose],h[int(row.step)],ws)
                    low=r[:10].sum();q=v[:10].sum()
                    terms=[true_kl([low,1-low],[q,1-q]),
                       low*true_kl(r[:10]/low,v[:10]/q),(1-low)*true_kl(r[10:]/(1-low),v[10:]/(1-q))]
                    verify(terms,[row.foreground_split,row.within_fg,row.within_rest],'chain')
                    verify(sum(terms),row.kl,'all bins')
                    regional.append(dict(step=int(row.step),chain_max_error=np.max(abs(np.array(terms)-[row.foreground_split,row.within_fg,row.within_rest]))))
            rows.append(dict(sample=name,method=methods[j],variant=kind,steps=len(h)-1,peak_path_error=np.max(abs(h-target)),
                        KL_error=abs(kl-comp.kl),fg_error=abs(fg-comp.fg)))
            print(rows[-1],flush=True)
        if name=='K4' and j==1:
            alloc=np.array([int(hashlib.sha256(('V31-EM|'+v).encode()).hexdigest()[:16],16)%5 for v in ids])
            v=folds[(folds['sample']=='K4')&(folds.method=='BAY')&(folds.variant=='plain')]
            for k in range(5):
                test=alloc==k
                assert not (set(ids[test])&set(ids[~test]))
                h=rebuild(A[~test],w[~test],ids[~test],'plain')
                for rec in v[v['fold']==k].itertuples():
                    valid=test.copy()
                    if rec.scope=='selected':valid&=choose
                    if rec.scope=='other':valid&=~choose
                    s=A[valid]*h[rec.actual]
                    new=np.average(np.log(s.sum(1)*60),weights=w[valid])
                    verify(new,rec.held,'held score')
                    checks.append(abs(new-rec.held))
report=dict(verified_paths=len(rows),n_optional=8,fold_scores=len(checks),max_fold_score_error=max(checks),
 max_path_difference=max(x['peak_path_error'] for x in rows),max_KL_error=max(x['KL_error'] for x in rows),
 max_decomposition_error=max(x['chain_max_error'] for x in regional),optional_hash=hashlib.sha256((OUT/'optional.json').read_bytes()).hexdigest())
pd.DataFrame(rows).to_csv(OUT/'audit_paths.csv',index=False)
(OUT/'audit.json').write_text(json.dumps(report,indent=2,allow_nan=False))
print(report)
