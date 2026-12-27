"""Exploratory numerical sensitivity after inspecting the 200-step outputs."""
from model import *
T=[];Q=[]
study=pd.read_csv(OUT/'beyond_stop.csv')
for name in SETS:
    c=Cohort(name)
    A,M=integrals(c.pdf(1))
    for radius in [4,60]:
        kernel=gaussian_filter1d(np.eye(60),1.,axis=0,mode='reflect',radius=radius)
        assert abs(kernel.sum(1)-1).max()<2e-15
        h=fit(A@kernel,c.w,c.ids,'plain',limit=2000)
        snapshots=[]
        for step in [200,h['steps']]:
            pi,logpi=snapshot(h,step)
            m=kernel@pi
            lp=logsumexp(log_mass(kernel)+logpi[None,:],axis=1)
            q,lq,mu=aggregate(A[c.S],M[c.S],c.sw,(m,lp))
            info=evaluate(q,lq,mu,c.R)
            if radius==4:
                row=study[(study.method=='BAY')&(study.variant=='smooth')&(study['sample']==name)&(study.step==step)]
                assert len(row)==1 and abs(row.iloc[0].kl-info['kl'])<1.e-10
            T.append(dict(sample=name,radius=radius,method='BAY',step=step,
                stop=h['stop'] if step==h['steps'] else '200-step limit',relative_score=h['score'][step]-h['score'][0],**info))
            snapshots.append((m,q,lq))
        (a,u,lu),(b,v,lv)=snapshots
        for i in np.flatnonzero(c.R>0):
            rows=(c.z>=BINS[i])&(c.z<BINS[i+1])
            Q.append(dict(sample=name,radius=radius,lo=BINS[i],hi=BINS[i+1],events=rows.sum(),n_ids=len(np.unique(c.ids[c.S][rows])),
               ref=c.R[i],q200=u[i],q_end=v[i],logq200=lu[i],logq_end=lv[i],prior200=a[i],prior_end=b[i],delta_KL=c.R[i]*(lu[i]-lv[i])))
    print(name,'complete',flush=True)
pd.DataFrame(T).to_csv(OUT/'kernel.csv',index=False)
pd.DataFrame(Q).to_csv(OUT/'kernel_bins.csv',index=False)
print(pd.DataFrame(T).to_string(index=False))
