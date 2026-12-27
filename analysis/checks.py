"""Behavioral controls and summary consistency checks."""
from model import *
rng=np.random.default_rng(12970)
control={}
c=Cohort('K4')
A,M=integrals(c.pdf(1))
bank=np.load(OUT/'trajectories.npz')
f=KERNEL.copy()
assert np.allclose(f, f.T,atol=1e-14,rtol=0)
assert np.allclose(f.sum(1),1,atol=1e-14,rtol=0)
assert np.max(abs(f-np.eye(60)))>.1
for v in VARIANTS:
    for a in [np.ones((19,60))/60,np.eye(60)]:
        h=fit(a,np.ones(len(a)),np.arange(len(a)),v)
        assert h['steps']==1 and np.max(abs(h['pi']-1/60))<1e-14
    # Inspect blindness conditional on weights, IDs and pre-generated profiles.
    # Redshift was already used upstream in the simulator and sampling design.
    c.labels=rng.permutation(c.labels)
    h=fit(A,c.w,c.ids,v)
    assert np.array_equal(h['pi'],bank[f'K4_1_{v}_pi'])
    order=rng.permutation(len(A))
    alt=fit(A[order],c.w[order]*7,c.ids[order],v)
    diff=abs(h['pi']-alt['pi']).max()
    assert diff<2e-12
    control[v]=dict(label_permutation_unchanged=True,permutation_weight_error=diff)
assert abs(integrals((Z[None,:]/112.5))[1].sum()-10)<1e-12
truth=np.arange(1,61,dtype=float)
known=fit(np.eye(60),truth,np.arange(60))
assert np.max(abs(known['pi'][-1]-truth/truth.sum()))<2e-14
for bad in [np.zeros((2,60)),np.full((2,60),np.nan),np.full((2,60),-1.)]:
    failed=False
    try:fit(bad,np.ones(2),np.arange(2))
    except (AssertionError,ValueError):failed=True
    assert failed
chain=pd.read_csv(OUT/'chain.csv')
assert np.max(abs(chain.kl-chain.foreground_split-chain.within_fg-chain.within_rest))<2e-11
assert np.isfinite(chain.select_dtypes(include=['number'])).all().all()
for folder,scenario in [('virtual','K4'),('virtual_alt','alt')]:
    old=pd.read_csv(ROOT/'results'/folder/'trajectory.csv')
    for r in old.itertuples():
        if r.raw:continue
        row=chain[(chain['sample']==scenario)&(chain.method==r.method)&(chain.variant=='plain')&(chain.step==r.t)]
        assert len(row)==1
        assert abs(r.tail-row.fg.iloc[0])<2e-12
        if np.isfinite(r.kl):assert abs(r.kl-row.kl.iloc[0])<2e-10
b=pd.read_csv(OUT/'bins.csv');d=pd.read_csv(OUT/'late_path.csv')
for r in d.itertuples():
    bs=b[(b['sample']==r.sample)&(b.method==r.method)&(b.from_step==r.start)&(b.to_step==r.end)]
    assert abs(bs.change.sum()-r.delta_kl)<2e-11
    assert abs((bs.direct_prior+bs.normalization).sum()-r.delta_kl)<2e-11
assert not (d.score_gain < -1e-12).any()
fold=pd.read_csv(OUT/'fold_scores.csv')
assert not fold.tiny.any()
oof=pd.read_csv(OUT/'crossfit.csv')
for r in oof.itertuples():
    rows=fold[(fold['sample']==r.sample)&(fold.method==r.method)&(fold.variant==r.variant)&(fold['at']==r.at)]
    for kind in ['parent','selected','other']:
        u=rows[rows.scope==kind]
        assert len(u)==5
        assert abs(np.average(u.held,weights=u.w_eval)-getattr(r,kind))<2e-11
g=np.load(CACHE/'library.npz')['grid']
control.update(v3_inputs=46,locked_curves=int(len(chain)),paths_checked=int(len(d)),fold_records=int(len(fold)),
        max_below_F184_at_z14up=np.abs(g[560:,:,:-1]).max(),min_F184_at_z14up=g[560:,:,-1].min(),
        exact_moment_positive=True,invalid_support_rejected=True,zero_information_flat=True)
savejson(OUT/'controls.json',control)
print(control)
