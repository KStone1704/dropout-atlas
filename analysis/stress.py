"""Check calibration contrasts, exact population controls, and finite stopping sensitivity."""
from model import *

def population():
    # Known synthetic population with a one-to-one dominant mode and weaker
    # alias across low and high redshift. Only six observed categories selected.
    z=(BINS[:-1]+BINS[1:])/2
    truth=.97*np.exp(-.5*((z-1.25)/.65)**2)+.10*np.exp(-.5*((z-7)/.65)**2)+.001
    truth/=truth.sum()
    j=np.arange(60);alias=np.where(j<32,31-j,j)
    measurement=.84*KERNEL+.16*KERNEL[:,alias]
    assert np.allclose(measurement.sum(0),1)
    train=measurement@truth
    lock=(z>=6.15)&(z<7.69)
    R=truth*measurement[lock].sum(0);R/=R.sum()
    matched,_lp,_=aggregate(measurement[lock],measurement[lock]*z,train[lock],(truth,np.log(truth)))
    assert np.allclose(matched,R,atol=1e-14,rtol=0)
    rows=[]
    # Fixed alternating factor is a deliberately constructed mismatch.
    for condition,tilt in [('matched',np.ones(60)),('tilted',np.exp(.65*(-1.)**j))]:
        A=measurement*tilt
        A/=A.sum(1)[:,None]
        assert lock.sum()==6
        h=fit(A,train,np.arange(60))
        for t in sorted(set([0,1,5,20,h['steps']])):
            if t>h['steps']:continue
            p=snapshot(h,t)
            q,lq,mu=aggregate(A[lock],A[lock]*z,train[lock],p)
            val=evaluate(q,lq,mu,R)
            rows.append(dict(condition=condition,t=t,final=t==h['steps'],stop=h['stop'],score=h['score'][t]-h['score'][0],
                fg_reference=R[:10].sum(),**val))
    tab=pd.DataFrame(rows)
    print('Counterexample with exact population weights',tab.to_string(index=False),flush=True)
    tab.to_csv(OUT/'population.csv',index=False)

def grouped(c,A,p,variant,t):
    pi=p[0]
    resp=(A*pi)/(A@pi)[:,None]
    assert np.max(abs(resp.sum(1)-1))<2e-10
    first=resp[:,0];fg=resp[:,:10].sum(1)
    rowcat=(resp**2).sum(1)+1-2*resp[np.arange(len(c.ids)),np.floor(c.labels*4).astype(int)]
    cohorts=[('all',np.ones(len(c.ids),bool)),('selected',c.S)]
    groups=[('all',np.ones(len(c.ids),bool)),('below_025',c.labels<.25),('025_250',(c.labels>=.25)&(c.labels<2.5)),
       ('above_250',c.labels>=2.5),('det_6_10',c.mult<10),('det_10_20',(c.mult>=10)&(c.mult<20)),('det_20up',c.mult>=20)]
    for name,base in cohorts:
        frac=np.sum(c.w[base]*first[base])
        for flag,q in groups:
            sel=q&base
            w=c.w[sel]/c.w[sel].sum()
            agg=lambda x:float(w@x[sel])
            gr.append(dict(sample=c.name,method=label,variant=variant,step=t,scope=name,subgroup=flag,
              n=sel.sum(),ids=len(np.unique(c.ids[sel])),weight_share=c.w[sel].sum()/c.w[base].sum(),
              first_ref=agg(c.labels<.25),first_model=agg(first),first_contrib=np.sum(c.w[sel]*first[sel])/frac,
              fg_ref=agg(c.labels<=2.5),fg_model=agg(fg),Brier_first=agg((first-(c.labels<.25))**2),
              Brier_fg=agg((fg-(c.labels<=2.5))**2),Brier_60=agg(rowcat)))

def extended(c,A,M,m,label,store):
    for variant in ['plain','smooth','add_half']:
        d={k:store[f'{c.name}_{m}_{variant}_{k}'] for k in ['pi','logpi','l1','score']}
        if variant=='plain':
            for step in [0,1,5,20]:grouped(c,A,snapshot(d,step),variant,step)
        grouped(c,A,snapshot(d),variant,len(d['pi'])-1)
        if variant!='add_half':
            # Post-result numerical sensitivity only, never select a step by KL.
            limit=2000 if variant=='smooth' else 500
            h=fit(A,c.w,c.ids,variant,tol=1e-5 if variant=='smooth' else 0,limit=limit)
            end=len(d['pi'])-1
            assert np.max(abs(h['pi'][end]-d['pi'][-1]))<2e-12
            q0,_,_=aggregate(A[c.S],M[c.S],c.sw,snapshot(d))
            for j in sorted(set([end,500,1000,len(h['pi'])-1])):
                if j>h['steps']:continue
                q,lq,mu=aggregate(A[c.S],M[c.S],c.sw,snapshot(h,j))
                val=evaluate(q,lq,mu,c.R)
                tests.append(dict(sample=c.name,method=label,variant=variant,step=j,baseline_end=end,
                    last=j==h['steps'],stop=h['stop'],step_change=h['l1'][j],score_gain=h['score'][j]-d['score'][-1],
                    stack_L1=abs(q-q0).sum(),prior_L1=abs(h['pi'][j]-d['pi'][-1]).sum(),**val))
            print(c.name,label,variant,h['steps'],h['stop'],tests[-1]['fg'],tests[-1]['kl'],flush=True)
if __name__=='__main__':
    population()
    gr=[];tests=[]
    store=np.load(OUT/'trajectories.npz')
    for name in SETS:
        c=Cohort(name)
        for m,label in enumerate(METHODS):
            a,moment=integrals(c.pdf(m))
            extended(c,a,moment,m,label,store)
        pd.DataFrame(tests).to_csv(OUT/'beyond_stop.csv',index=False)
        pd.DataFrame(gr).to_csv(OUT/'calibration.csv',index=False)
