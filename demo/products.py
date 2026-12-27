"""Compute sample membership and evaluation metrics from the generated trials."""
from core import *
from synthetic import sample, fits, masks, flat, tune, THRESHOLD

WIDTHS = (250, 500, 1000)
SAMPLES = ('E', 'F', 'E_intersection', 'F_intersection')

def require(ok, why):
    if not ok:
        raise ValueError(why)


@lru_cache(maxsize=1)
def census():
    d = sample('sim')
    index = np.flatnonzero(d.good)
    forecasts = [flat('sim', i) for i in range(4)]
    a = Bag(index=index, id=d.id[index], clean=np.ones(len(index), bool),
            mode_z=[o.peak for o in forecasts], q=[o.q[:, 1] for o in forecasts])
    obs = Bag(**{k: getattr(d, k)[index] for k in ('valid', 'flux', 'err', 'id', 'z', 'detected')})
    return d, a, (masks('sim') | dict(CV=tune()[1])), obs


def mask_for(a,s,D,keep):
    m=s['method']
    p=a.mode_z[m]
    P=((p>=W[1,0])&(p<W[1,1])) if s['rule']=='mode' else (a.q[m]>s['tau'])
    return {k:keep&v for k,v in dict(D=D,P=P,both=D&P,union=D|P,Donly=D&~P,Ponly=P&~D).items()}

@lru_cache(maxsize=2)
def targets(ref):
    d,a,_,obs=census()
    z=d.z
    mask=(z>=W[1,0])&(z<W[1,1])
    return mask[a.index],int(mask.sum()),int(np.sum(mask&d.detected)),z[a.index]<=2.5

def stats(mask,ref='model',full=True):
    T,n,k,low=targets(ref)
    j=int(np.count_nonzero(mask))
    h=int(np.count_nonzero(mask&T))
    row=dict(n=j,hits=h,precision=h/j if j else None,recall=h/k,recovery=h/n,f2=5*h/(4*k+j))
    if full:
        ids=census()[3].id
        row.update(ids=len(np.unique(ids[mask])),hitIDs=len(np.unique(ids[mask&T])),
                   low=int(np.sum(mask&low)),outside=j-h)
    return row

@lru_cache(maxsize=2)
def benchmark(ref):
    d,a,masks,obs=census()
    T,n,k,_=targets(ref)
    return dict(total=len(d.id),galaxies=len(np.unique(d.id)),draws=4,
                detected=len(a.id),target=n,detTarget=k,weight=float(d.w[0]),
                points={l:stats(mask,ref) for l,mask in masks.items() if l!='CV' or ref=='model'})

@lru_cache(maxsize=12)
def sweep(method,ref,quality,b0,xmax,a,b1,primary,secondary,k,veto):
    d,sc,masks,obs=census()
    c=colors(obs,dict(b=1,b0=b0,xmax=xmax,a=a,b1=b1,primary=primary,secondary=secondary,k=k,veto=veto))
    keep=c.evidence if quality=='evidence' else sc.clean
    D=c.D&keep
    points=[]
    for i in range(20):
        cfg=dict(rule='q' if i else 'mode',tau=i/20,method=method)
        for code,mask in mask_for(sc,cfg,D,keep).items():
            if code not in ('union','P','both'):continue
            points.append(dict(branch=code,rule=cfg['rule'],tau=i/20 if i else tune()[0],**stats(mask,ref,False)))
    return D,keep,points

def magnitudes(ref,mask):
    """Intrinsic total F106. Rates per observation, equal weight for each draw."""
    d,a,*_=census()
    z=d.z
    target=(z>=W[1,0])&(z<W[1,1])
    groups=np.searchsorted([26,26.5,27,27.5,28,28.5,29],d.mag,side='right')
    groups[~np.isfinite(d.mag)]=8
    sel=np.zeros(len(z),bool)
    sel[a.index]=mask
    labels=['<26','26–26.5','26.5–27','27–27.5','27.5–28','28–28.5','28.5–29','≥29','No flux']
    def counts(q):return np.bincount(groups[q],minlength=9).tolist()
    ratios=lambda x,n:x/n if n else None
    out=[]
    for label,t,d0,h,n in zip(labels,counts(target),counts(target&d.detected),counts(target&sel),counts(sel)):
        out.append(dict(label=label,targets=t,detected=d0,hits=h,selected=n,
            detection=ratios(d0,t),recall=ratios(h,d0),recovery=ratios(h,t),precision=ratios(h,n)))
    return out

@lru_cache(maxsize=2)
def windows(ref):
    d, a, _, obs = census()
    forecast = flat('sim', 1)
    out = []
    for b, (lo, hi) in enumerate(W):
        target = (d.z >= lo) & (d.z < hi)
        detected = target[d.good]
        selected = choose(obs, preset(b), forecast.peak, forecast.q[:, b]).union
        hits = (detected & selected).sum()
        out.append(dict(window=B[b], targets=target.sum(), det=detected.sum(), hits=hits,
                        precision=hits / max(1, selected.sum()), recall=hits / max(1, detected.sum()),
                        recovery=hits / max(1, target.sum())))
    return out


def selection(s):
    require(s['name']=='census' and s['branch']!='matched','Simulation required')
    args=[s[k] for k in 'method ref quality b0 xmax a b1 primary secondary k veto'.split()]
    D,keep,points=sweep(*args)
    _,a,archive,_=census()
    masks=mask_for(a,s,D,keep)
    key=next((k for k in SAMPLES if np.array_equal(masks[s['branch']],archive[k])),None)
    return dict(**benchmark(s['ref']),curves=points,mag=magnitudes(s['ref'],masks[s['branch']]),windows=windows(s['ref']),rows={k:stats(m,s['ref']) for k,m in masks.items()},sample=key)


@lru_cache(maxsize=18)
def priors(domain, method, width):
    """Fit bin probabilities on all detections, before any dropout selection."""
    require(domain in ('sim', 'real') and method in range(4) and width in WIDTHS, 'Invalid fit')
    bins_per_group = width // 250
    likelihood = flat(domain, method).prob
    # Equivalent to bin-averaged likelihoods up to a shared constant.
    A = likelihood.reshape(len(likelihood), -1, bins_per_group).sum(2)
    edges = E[::bins_per_group]
    pi = [np.full(A.shape[1], 1 / A.shape[1])]
    objective, change = [], [0.]
    for iteration in range(301):
        norm = A @ pi[-1]
        objective.append(np.log(norm * A.shape[1]).sum())
        if iteration == 300 or (iteration >= 5 and change[-1] < 1.e-5):
            break
        updated = pi[-1] * (A.T @ (1 / norm)) / len(A)
        change.append(np.abs(updated - pi[-1]).sum())
        pi.append(updated)
    return dict(pi=np.array(pi), edges=edges, objective=np.array(objective),
                l1=change, steps=iteration, converged=change[-1] < 1.e-5)


@lru_cache(maxsize=1)
def moments():
    # Integrate z and the F087 interval exactly, including partial edge bins.
    matrix = np.zeros((len(Z), 60))
    for j, (lo, hi) in enumerate(zip(E, E[1:])):
        a, b = max(lo, W[1, 0]), min(hi, W[1, 1])
        if b > a:
            matrix[:, j] = linear(Z, a, b)
    return quad(moment=True), matrix


@lru_cache(maxsize=20)
def track(domain, method, width, key):
    """Stack a fixed sample. Only the redshift prior varies along each path."""
    d = sample(domain)
    fit = priors(domain, method, width)
    selected = masks(domain)[key]
    L = fits(domain)[method][selected]
    A = flat(domain, method).prob[selected]
    prior = np.repeat(fit['pi'], width // 250, axis=1)
    # Avoid materializing one 3D PDF cube per EM step.
    inv = 1 / (prior @ A.T)
    mass = (inv @ A) * prior / len(A)
    mean, target = [(inv @ (L @ mat) * prior).sum(1) / len(A) for mat in moments()]
    metrics = dict(tail=mass[:, :10].sum(1), first=mass[:, 0], mean=mean, target=target)
    reference = None
    if domain == 'sim':
        z = d.z[d.good][selected]
        ref = np.histogram(z, E)[0] / len(z)
        reference = dict(mass=ref, mean=z.mean(), tail=(z <= 2.5).mean(), first=(z < .25).mean(),
                         target=((z >= W[1, 0]) & (z < W[1, 1])).mean())
        ce = -(np.log(np.maximum(mass, 1.e-15)) @ ref)
        metrics.update(ce=ce, kl=ce + np.log(np.maximum(ref, 1.e-15)) @ ref)
    return dict(mass=mass, metrics=metrics, ref=reference, **fit)


def population(p):
    domain, key, method, width = p['domain'], p['sample'], p['method'], p['width']
    require(domain in ('real', 'sim') and key in SAMPLES and p.get('b', 1) == 1, 'Invalid domain')
    require(type(method) is int and method in range(4) and type(width) is int and width in WIDTHS, 'Settings')
    require(method == 1 or (domain == 'sim' and key == 'E'), 'Template average required')
    require(p.get('ref', 'model') == 'model', 'Invalid redshift label')
    d = sample(domain)
    ids = d.id[d.good]
    chosen = masks(domain)[key]
    paths = {}
    for w in WIDTHS:
        result = track(domain, method, w, key)
        metrics = result['metrics']
        paths[w] = dict(tail=metrics['tail'][-1], steps=result['steps'], converged=result['converged'],
                        kl=metrics['kl'][-1] if domain == 'sim' else None)
    return dict(parent=len(ids), parentIDs=len(np.unique(ids)), parentWeight=len(ids),
                n=chosen.sum(), ids=len(np.unique(ids[chosen])), missing=0, changes=[],
                paths=paths, **track(domain, method, width, key))
