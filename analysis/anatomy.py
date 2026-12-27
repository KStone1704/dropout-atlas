"""Information decomposition, late-path effects, binning and numerical curvature."""
from model import *
from scipy.linalg import helmert
from scipy.special import entr

traces=[]; attribution=[]; modes=[]; curvature=[]; conditional=[];late=[]
def dkl(r,lq):
    k=r>0
    return float(r[k]@(np.log(r[k])-lq[k]))
def grouped(r,lq,lists):
    prob=np.asarray([r[h].sum() for h in lists]);ll=np.array([logsumexp(lq[h]) for h in lists])
    return dkl(prob,ll)
def within(r,lq):
    P=r.sum()
    return P*dkl(r/P,lq-logsumexp(lq))
def score_group(c,A,M,p,sub):
    q,lq,mu=aggregate(A[sub],M[sub],c.w[sub],p)
    r=empirical(c.labels[sub],c.w[sub])
    return evaluate(q,lq,mu,r)
def grid_checks(c,label,A,M,pdf,prior,h,name,t):
    k=c.S
    q,lq,mu=aggregate(A[k],M[k],c.sw,prior)
    r=c.R
    binary=grouped(r,lq,[slice(0,10),slice(10,None)])
    lower=within(r[:10],lq[:10]);upper=within(r[10:],lq[10:])
    wide=grouped(r,lq,[slice(j,j+2) for j in range(0,60,2)])
    # Half-bin integrals in both directions preserve exact within-bin shapes.
    pi,lp=prior
    den=A[k]@pi
    comp=((c.sw/den)@pdf[k])[np.arange(60)[:,None]*10+np.arange(11)]
    left=np.trapezoid(comp[:,:6],dx=.025,axis=1)
    right=np.trapezoid(comp[:,5:],dx=.025,axis=1)
    loghalves=(np.column_stack([log_mass(left),log_mass(right)])+lp[:,None]).ravel()
    np.testing.assert_allclose(logsumexp(loghalves.reshape(60,2),axis=1),lq,atol=1e-10)
    halves=np.bincount(np.minimum(119,np.floor(c.z*8).astype(int)),weights=c.sw,minlength=120)
    shift=grouped(halves,loghalves,[slice(0,1),*[slice(j,j+2) for j in range(1,119,2)],slice(119,120)])
    tight=dkl(halves,loghalves)
    kld=dkl(r,lq)
    assert abs(kld-binary-lower-upper)<1e-11 and kld>=wide-1e-10 and kld<=tight+1e-10
    # Exact K4 profile changes by row subset. Values relative to Flat.
    scores=np.log((A@pi)*60)
    parent_logq=lp+log_mass((c.w/c.w.sum()/(A@pi))@A)
    row=dict(sample=c.name,method=label,variant=name,step=t,fg=q[:10].sum(),kl=kld,foreground_split=binary,
        within_fg=lower,within_rest=upper,kl_050=wide,residual_pairs=kld-wide,kl_offset_0125=shift,kl_0125=tight,
        first=q[0],first_prior=pi[0],exp_prior_entropy=np.exp(entr(pi).sum()),min_positive_ref_est_log=float(lq[r>0].min()),
        parent_score=float(np.average(scores,weights=c.w)),selected_score=float(c.sw@scores[k]),
        other_score=float(np.average(scores[~k],weights=c.w[~k])),parent_prior_kl=dkl(c.parent_R,lp),
        parent_stack_kl=dkl(c.parent_R,parent_logq),
        L1prior_to_final=np.abs(pi-h['pi'][-1]).sum())
    traces.append(row)
    return q,lq
def qualify(c,A,M,pdf,m,label,store):
    base=f'{c.name}_{m}_plain_'
    h={f:store[base+f] for f in ['pi','logpi','score','l1']}
    known=sorted(set([*STAGES,len(h['pi'])-1]))
    choices=[t for t in known if t<len(h['pi'])]
    stacks={}
    for t in choices:
        stacks[t]=grid_checks(c,label,A,M,pdf,snapshot(h,t),h,'plain',t)
    for variant in ['smooth','add_half']:
        path={k:store[f'{c.name}_{m}_{variant}_{k}'] for k in ['pi','logpi']}
        grid_checks(c,label,A,M,pdf,snapshot(path),path,variant,len(path['pi'])-1)
    end=len(h['pi'])-1
    for u,v in [(0,1),(1,5),(5,20),(1,end),(5,end),(20,end),(50,end),(0,end)]:
        q0,l0=stacks[u];q1,l1=stacks[v]
        p0=h['pi'][u];p1=h['pi'][v]
        idx=np.flatnonzero(c.R>0)
        delta=c.R[idx]*(l0[idx]-l1[idx])
        dprior=c.R[idx]*(h['logpi'][u,idx]-h['logpi'][v,idx])
        assert abs(delta.sum()-dkl(c.R,l1)+dkl(c.R,l0))<2e-11
        for j,b in enumerate(idx):
            positive=(c.z>=BINS[b])&(c.z<BINS[b+1])
            attribution.append(dict(sample=c.name,method=label,from_step=u,to_step=v,
                  lo=BINS[b],hi=BINS[b+1],reference=c.R[b],observations=positive.sum(),
                  ids=len(np.unique(c.ids[c.S][positive])),old=q0[b],new=q1[b],log_new=l1[b],
                  old_prior=p0[b],new_prior=p1[b],log_new_prior=h['logpi'][v,b],change=delta[j],
                  direct_prior=dprior[j],normalization=delta[j]-dprior[j]))
        L1=np.abs(h['pi'][u]-h['pi'][v]).sum()
        late.append(dict(sample=c.name,method=label,start=u,end=v,prior_l1=L1,stack_l1=abs(q1-q0).sum(),
            score_gain=h['score'][v]-h['score'][u],delta_kl=delta.sum(),delta_fg=q1[:10].sum()-q0[:10].sum(),
            delta_kl_prior=dprior.sum(),delta_kl_normalize=(delta-dprior).sum(),
            change_rare_single_id=sum(r['change'] for r in attribution[-len(idx):] if r['ids']==1)))
    # Interior vs endpoints. Keep the cohort fixed. Conditioning on end modes is descriptive.
    pool=np.flatnonzero(c.S)
    tiles=pdf[pool][:,np.arange(60)[:,None]*10+np.arange(11)]
    peaks=np.argmax((tiles*h['pi'][-1][None,:,None]).reshape(len(pool),-1),axis=1)
    cells=(peaks//11)*10+peaks%11
    boundary=cells%10==0
    for flag in [True,False]:
        idx=pool[boundary==flag]
        if not len(idx):continue
        for step in [0,1,end]:
            item=score_group(c,A,M,snapshot(h,step),idx)
            modes.append(dict(sample=c.name,method=label,last_mode_boundary=flag,step=step,
                  n=len(idx),n_ids=len(np.unique(c.ids[idx])),w=c.w[idx].sum(),fg_ref=np.average(c.labels[idx]<=2.5,weights=c.w[idx]),
                  **item))
    # Numerical rank of the standardized parent log-score curvature. Coordinates
    # are orthonormal contrasts in prior mass, not log prior or a parametric z fit.
    contrasts=helmert(60,full=False).T
    X=A@contrasts
    for step in [0,20,end]:
        den=A@h['pi'][step]
        D=X*(np.sqrt(c.w/c.w.sum())/den)[:,None]
        def stats(mat):
            vals=np.linalg.svd(mat,compute_uv=False)
            return dict(rank=int(np.sum(vals>max(mat.shape)*np.finfo(float).eps*vals[0])),
              smax=vals[0],smin=vals[-1],cond=vals[0]/vals[-1],s05=np.quantile(vals,.05),s50=np.median(vals))
        # Inspect identifiable lower-z directions separately from the nearly
        # indistinguishable high-z block, keeping the full denominator fixed.
        limited=(A[:,:55]@helmert(55,full=False).T)*(np.sqrt(c.w/c.w.sum())/den)[:,None]
        tail=A[:,56:]
        spread=np.ptp(tail,axis=1).max()
        curvature.append(dict(sample=c.name,method=label,step=step,**stats(D),
           **{'lower_'+k:v for k,v in stats(limited).items()},high_spread=spread,
           ref_over14=c.R[56:].sum(),prior_over14=h['pi'][step,56:].sum()))
    # Exact leave-one-ID score sensitivity, priors fixed. K4 is fully representable.
    if c.name=='K4' and m==1:
        locked_ids,group=np.unique(c.ids[c.S],return_inverse=True)
        for variant,t,p in [('plain',j,snapshot(h,j)) for j in [0,1,5,20,end]]+[
                ('smooth',200,(store['K4_1_smooth_pi'][-1],store['K4_1_smooth_logpi'][-1]))]:
            for ix,key in enumerate(locked_ids):
                keep=group!=ix
                r=empirical(c.z[keep],c.sw[keep])
                q,lq,mu=aggregate(A[pool[keep]],M[pool[keep]],c.sw[keep],p)
                conditional.append(dict(excluded=key,weight=c.sw[~keep].sum(),ref=c.z[~keep][0],draws=(~keep).sum(),
                    variant=variant,step=t,kl=dkl(r,lq),fg=q[:10].sum(),reference_fg=r[:10].sum()))
    print(c.name,label,'end',end,flush=True)
if __name__=='__main__':
    store=np.load(OUT/'trajectories.npz')
    for name in SETS:
        cohort=Cohort(name)
        for m,label in enumerate(METHODS):
            pdf=cohort.pdf(m);A,M=integrals(pdf)
            qualify(cohort,A,M,pdf,m,label,store)
    for file,records in [('chain',traces),('bins',attribution),('boundaries',modes),('curvature',curvature),
                          ('drop_id',conditional),('late_path',late)]:
        pd.DataFrame(records).to_csv(OUT/f'{file}.csv',index=False)
