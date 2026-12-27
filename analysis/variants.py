"""Frozen trajectory replay and exploratory comparisons. Outputs remain in em/results."""
from model import *

def run(cohorts=None):
    replay=[];rows=[];locked=[];transfer=[];k4={};bank={}
    if cohorts is None:cohorts=list(SETS)
    for name in cohorts:
        c=Cohort(name)
        if name=='K4':
            handoff=dict(dataset='virtual',band='F087',n=c.n,ids=c.u,
                    definition='Fixed Flat BAY mode or color F087 union. Foreground is z <= 2.5. Masses in 60 bins across 0-15. KL(reference || stack) in nats.',
                    reference=dict(mass=c.R,mean=c.sw@c.z,fg=c.sw@(c.z<=2.5)),variants={k:{} for k in VARIANTS[1:]})
        locked.append(dict(sample=name,parent=c.num,parent_ids=c.nid,parent_ess=ess(c.ids,c.w),parent_w=c.w.sum(),
             n=c.n,ids=c.u,ess=ess(c.ids[c.S],c.sw),weight=c.w[c.S].sum(),fg=c.R[:10].sum(),mean=c.sw@c.z,first=c.R[0],positive=int((c.R>0).sum())))
        print('Cohort',locked[-1],flush=True)
        for m,label in enumerate(METHODS):
            A,M=integrals(c.pdf(m))
            for variant in VARIANTS:
                h=fit(A,c.w,c.ids,variant)
                pred=snapshot(h)
                if variant=='plain':
                    ref=read_prior(c,m)
                    if ref is not None:
                        err=abs(h['pi']-ref['pi']).max()
                        # V3 saved the fresh-only raw trajectory with w=weight/8.
                        # Compare it at the four-draw convention, w=weight/4.
                        scale_ref=2 if name=='fresh' else 1
                        err_obj=abs(h['score']*c.w.sum()-scale_ref*ref['objective']).max()
                        assert err<2e-11 and err_obj<2e-7
                        replay.append(dict(sample=name,method=label,steps=h['steps'],max_pi_error=err,max_objective_error=err_obj))
                for field in ['pi','logpi','score','obj','l1']:bank[f'{name}_{m}_{variant}_{field}']=h[field]
                for t in sorted(set([0,1,5,20,50,100,h['steps']])):
                    if t>h['steps']:continue
                    p=snapshot(h,t)
                    info=scores(c,A,M,p)
                    rows.append(dict(sample=name,method=label,variant=variant,step=t,final=t==h['steps'],stop=h['stop'],
                       delta=h['l1'][t],mean_score=h['score'][t],penalized=h['obj'][t],penalty_per_bin=h['pseudo'],
                       prior_first=p[0][0],prior_fg=p[0][:10].sum(),**info))
                print(name,label,variant,h['steps'],h['stop'],info,flush=True)
                if name=='K4':
                    k4[(m,variant)]=pred
                    if variant!='plain':
                        prob=aggregate(A[c.S],M[c.S],c.sw,pred)[0]
                        handoff['variants'][variant][str(m)]=dict(method=label,prior=pred[0],mass=prob,steps=h['steps'],stop=h['stop'],**info)
                else:
                    base=scores(c,A,M,k4[m,variant])
                    transfer.append(dict(sample=name,method=label,variant=variant,**base))
        if name=='K4':
            savejson(OUT/'optional.json',handoff)
    for file,records in [('cohorts',locked),('replay',replay),('variants',rows),('transfer',transfer)]:
        pd.DataFrame(records).to_csv(OUT/f'{file}.csv',index=False)
    np.savez_compressed(OUT/'trajectories.npz',**bank)
if __name__=='__main__':run()
