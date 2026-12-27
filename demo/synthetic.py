"""Deterministic forward models for a synthetic sky and an independent trial sample."""
from functools import lru_cache
from types import SimpleNamespace as Bag
import numpy as np
from scipy.special import expit, logsumexp

from core import B, C, W, Z, choose, linear, post, preset

PIVOT = np.array(C['pivot']) / 1000
THRESHOLD = 6.4
# A deliberately small family of analytic shapes. Wavelengths in microns.
SHAPES = [(0.1216, slope, 0.004) for slope in (-0.65, -0.2, 0.25, 0.7)]
SHAPES += [(0.4, slope, floor) for slope, floor in
           [(-0.35, 0.22), (0.25, 0.36), (0.65, 0.48), (1.1, 0.58)]]
# Two independent, restricted two-spectrum fits. Each shape is positive.
PAIRS = [(0, 3), (1, 5)]


def sed(redshift, wave, edge, slope, floor):
    rest = wave / (1 + redshift)
    transition = expit((rest / edge - 1) / np.where(edge < .2, .012, .04))
    return (floor + (1 - floor) * transition) * (wave / 1.4)**slope


def filters(redshift, edge, slope, floor):
    # Equal-weight samples in six approximate top hats. No survey files.
    wave = PIVOT[:, None] * np.linspace(.89, 1.11, 13)
    values = [np.asarray(a)[..., None, None] for a in (redshift, edge, slope, floor)]
    return sed(values[0], wave, *values[1:]).mean(axis=-1)


@lru_cache(maxsize=1)
def library():
    wave = np.linspace(.45, 2.03, 260)
    edge, slope, floor = np.array(SHAPES).T
    grid = filters(Z[:, None], edge, slope, floor)
    spec = sed(Z[:, None, None], wave, edge[:, None], slope[:, None], floor[:, None])
    names = np.array([f'{edge*1000:g} nm break, slope {slope:+.2f}' for edge, slope, _ in SHAPES])
    return dict(wave=wave, grid=grid, sed=spec, names=names)


def indices(method):
    return list(range(len(SHAPES))) if method < 2 else list(PAIRS[method-2])


def draw(seed, n, trials):
    rng = np.random.default_rng(seed)
    high = rng.random(n) < .19
    z = np.where(high, rng.uniform(4.1, 11.95, n), rng.uniform(.01, 2.7, n))
    edge = np.where(high, .1216, .4)
    slope = rng.normal(np.where(high, .0, .45), .44)
    floor = np.where(high, .003, rng.uniform(.08, .68, n))
    base = filters(z, edge, slope, floor)
    # Mild departures from the exact fitting shapes, shared across noise draws.
    amp = 10**((31.4 - rng.uniform(24.4, 29.4, n)) / 2.5)
    clean = base * amp[:, None] * rng.lognormal(0, .075, base.shape)
    sigma = rng.uniform(4.2, 8.6, (n, 1)) * np.array([.8, .92, 1., 1., 1.09, 1.22])
    repeat = lambda x: np.repeat(x, trials, axis=0)
    noise = rng.normal(size=(n * trials, 6)) * repeat(sigma)
    flux = repeat(clean) + noise
    score = np.linalg.norm(np.maximum(0., flux / repeat(sigma)), axis=1)
    keep = score >= THRESHOLD
    # One field realization is shown, including detections only. Keep the full
    # validation denominator so missed detections remain visible by magnitude.
    rows = keep if trials == 1 else np.ones_like(keep)
    prefix = 'SIM' if trials == 1 else 'VAL'
    ids = repeat(np.array([f'{prefix}-{i+1:04}' for i in range(n)]))
    return Bag(id=ids[rows], draw=np.tile(np.arange(trials), n)[rows], z=repeat(z)[rows],
               flux=flux[rows], err=repeat(sigma)[rows], noise=noise[rows],
               score=score[rows], good=keep[rows], detected=keep[rows],
               valid=np.ones_like(flux[rows], dtype=bool), w=np.full(rows.sum(), 1/trials),
               clean=repeat(clean)[rows], mag=31.4-2.5*np.log10(repeat(clean[:, 2])[rows]),
               instrument=np.zeros(rows.sum(), bool))


@lru_cache(maxsize=2)
def sample(domain):
    if domain == 'real':  # Field route inherited from the viewer, also synthetic.
        return draw(2711, 1150, 1)
    if domain == 'sim':
        return draw(9021, 640, 4)
    raise ValueError('Unknown dataset')


@lru_cache(maxsize=2)
def fits(domain):
    d = sample(domain)
    valid = d.good
    # The error vector has a fixed shape and one scale per object. Whiten once.
    unit = d.err[0] / d.err[0, 2]
    x = library()['grid'] / unit
    x = x / np.linalg.norm(x, axis=2, keepdims=True)
    y = d.flux[valid] / d.err[valid]
    out = np.empty((4, len(y), len(Z)))
    for start in range(0, len(y), 96):
        sl = slice(start, start + 96)
        dot = np.einsum('bf,ztf->bzt', y[sl], x, optimize=True)
        # Drop the constant -y.y / 2 from all log likelihoods for this source.
        gain = .5 * np.maximum(dot, 0)**2
        out[0, sl] = gain.max(axis=2)
        out[1, sl] = logsumexp(gain, axis=2) - np.log(len(SHAPES))
        for method, (i, j) in enumerate(PAIRS, 2):
            # Exact two-variable NNLS. The optimum is interior or on a ray.
            r = np.sum(x[:, i] * x[:, j], axis=1)
            a, b = dot[:, :, i], dot[:, :, j]
            den = 1 - r*r
            inside = (a > r*b) & (b > r*a) & (den > 1e-12)
            interior = .5*(a*a + (b-r*a)**2 / np.maximum(den, 1e-12))
            out[method, sl] = np.where(inside, interior, np.maximum(gain[:, :, i], gain[:, :, j]))
    out -= out.max(axis=2, keepdims=True)
    np.exp(out, out=out)
    out /= (out @ linear(Z, 0, 15))[:, :, None]
    return out


@lru_cache(maxsize=8)
def flat(domain, method):
    return post(fits(domain)[method], np.full(60, 1/60))


def threshold(q, truth):
    grid = np.arange(1, 20)/20
    keep = q[:, None] > grid
    hits = (keep & truth[:, None]).sum(axis=0)
    f2 = 5 * hits / np.maximum(4 * truth.sum() + keep.sum(axis=0), 1)
    return float(grid[f2.argmax()])


@lru_cache(maxsize=1)
def tune():
    d = sample('sim')
    z = d.z[d.good]
    truth = (z >= W[1, 0]) & (z < W[1, 1])
    q = flat('sim', 1).q[:, 1]
    groups = np.unique(d.id, return_inverse=True)[1][d.good] % 5
    cv = np.zeros(len(q), bool)
    for k in range(5):
        test = groups == k
        cv[test] = q[test] > threshold(q[~test], truth[~test])
    return threshold(q, truth), cv


@lru_cache(maxsize=2)
def masks(domain):
    d = sample(domain)
    obs = Bag(**{k: getattr(d, k)[d.good] for k in ('flux', 'err', 'valid', 'detected')})
    base = flat(domain, 1)
    g = choose(obs, preset(1), base.peak, base.q[:, 1])
    fit = base.q[:, 1] > tune()[0]
    return dict(E=g.union, F=fit, E_intersection=g.both, F_intersection=fit & g.D)


@lru_cache(maxsize=1)
def examples():
    d = sample('real')
    o = flat('real', 1)
    items = {}
    for b in (1, 0, 2, 3):
        g = choose(d, preset(b), o.peak, o.q[:, b])
        if g.both.any():
            i = np.argmax(np.where(g.both, o.q[:, b] - abs(d.score - 27)*.002, -np.inf))
            items[d.id[i]] = [b, B[b] + ' candidate', 'Both methods select this source. Inspect the break and the model fit.']
        if b == 1:
            for mask, name, text in [
                (g.P & (o.q[:, b] < .65), 'Ambiguous solution', 'Compare the peak with the integrated probability.'),
                (g.Donly, 'Color only', 'Check the strongest competing solution in the photo-z PDF.'),
                (g.Ponly, 'Fit only', 'See which color or signal-to-noise criterion fails.')]:
                unused = mask & ~np.isin(d.id, list(items))
                if unused.any():
                    i = np.argmin(np.where(unused, abs(o.q[:, b]-.4), np.inf))
                    items[d.id[i]] = [b, name, text]
    return items
