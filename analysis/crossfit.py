"""Five-way ID-blocked holdout. Test profile scores and pooled locked distributions."""
from model import *
from collections import defaultdict
folded=[];pooled=[];changes=[]
STAGE=STAGES+['final']
def combine(labels,w):
    return float(w@labels/w.sum())
def row_score(L,p):
    pi,lp=p
    ratio=(L@pi)*60
    z=log_mass(ratio)
    tiny=ratio<1e-270
    if tiny.any():z[tiny]=logsumexp(log_mass(L[tiny])+lp[None,:],axis=1)+np.log(60)
    if not np.isfinite(z).all():raise ValueError('Held-out mixture support unresolved')
    return z,int(tiny.sum())
def diagnostic(c,a,m):
    mask=c.S
    groups={'parent':np.ones(len(mask),bool),'selected':mask,'other':~mask}
    byvariant={}
    for variant in VARIANTS:
        keys=STAGE if variant=='plain' else ['final']
        event_scores={t:np.full(c.num,np.nan) for t in keys}
        phases=defaultdict(list)
        for k in range(5):
            held=c.fold==k
            tr=~held
            assert not np.intersect1d(c.ids[tr],c.ids[held]).size
            h=fit(a[tr],c.w[tr],c.ids[tr],variant)
            for t in keys:
                it=h['steps'] if t=='final' else min(t,h['steps'])
                p=snapshot(h,it)
                vals,z=row_score(a,p)
                event_scores[t][held]=vals[held]
                cand=held&mask
                q,lq,mu=aggregate(a[cand],m[cand],c.w[cand],p)
                phases[t].append((q,lq,mu,c.w[cand].sum()))
                for spec,code in groups.items():
                    r=tr&code;f=held&code
                    folded.append(dict(sample=c.name,method=label,variant=variant,fold=k,scope=spec,at=t,
                         actual=it,run_steps=h['steps'],run_stop=h['stop'],n_train=r.sum(),n_eval=f.sum(),w_eval=c.w[f].sum(),
                         train=combine(vals[r],c.w[r]),held=combine(vals[f],c.w[f]),tiny=z))
        for t,v in event_scores.items():
            assert np.isfinite(v).all()
            q,lq,means,w=map(np.asarray,zip(*phases[t]))
            assert abs(w.sum()-c.w[mask].sum())<1e-9
            w/=w.sum()
            overall=w@q
            logq=logsumexp(lq+np.log(w[:,None]),axis=0)
            value=evaluate(overall,logq,w@means,c.R)
            pooled.append(dict(sample=c.name,method=label,variant=variant,at=t,
                    **{key:combine(v[sl],c.w[sl]) for key,sl in groups.items()},**value))
        byvariant[variant]=event_scores
    plain=byvariant['plain']
    differences=[(f'end_minus_{t}',plain['final']-plain[t]) for t in [1,5,20,50,100]]
    differences+=[('smooth_minus_end',byvariant['smooth']['final']-plain['final']),
       ('add_half_minus_end',byvariant['add_half']['final']-plain['final'])]
    for name,diff in differences:
        for spec,code in groups.items():
            weight=c.w[code];weight/=weight.sum()
            x=diff[code];avg=weight@x
            unit=np.unique(c.ids[code],return_inverse=True)[1]
            contr=np.bincount(unit,weights=weight*(x-avg))
            local=np.asarray([combine(diff[code&(c.fold==k)],c.w[code&(c.fold==k)]) for k in range(5)])
            changes.append(dict(sample=c.name,method=label,contrast=name,scope=spec,
                avg_score_change=avg,conditional_id_scale=np.linalg.norm(contr),positive_folds=(local>0).sum(),
                smallest=local.min(),largest=local.max(),max_abs_centered_id=np.abs(contr).max()))
    print(c.name,label,[(r['at'],round(float(r['parent']),7),round(float(r['kl']),5)) for r in pooled[-9:]],flush=True)

if __name__=='__main__':
    for scenario in SETS:
        c=Cohort(scenario)
        for method,label in enumerate(METHODS):
            diagnostic(c,*integrals(c.pdf(method)))
        for title,rows in [('fold_scores',folded),('crossfit',pooled),('score_change',changes)]:
            pd.DataFrame(rows).to_csv(OUT/f'{title}.csv',index=False)
