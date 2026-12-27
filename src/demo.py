"""Generate a small, artificial selection problem. No survey inputs or network calls."""
from pathlib import Path
import numpy as np
from scipy.special import expit, logsumexp
from core import METHOD, Bag, B, C, H, R, Z, digest, linear, newprior, quad
from pz import discrete


def toy_grid(z):
    """Two families of smooth steps sampled at band pivots, in arbitrary flux units."""
    wave = np.array(C['pivot'])
    rest = wave / (1 + np.asarray(z)[:, None, None])
    slope = np.tile([-0.4, 0., 0.45, 0.9], 2)[:, None]
    edge = np.repeat([121.6, 400.], 4)[:, None]
    floor = np.repeat([0.01, 0.19], 4)[:, None]
    transmission = floor + (1 - floor) * expit((rest / edge - 1) / 0.04)
    return transmission * (wave / 1400) ** slope


def generate():
    METHOD[:] = ['Best single', 'Template average']
    rng = np.random.default_rng(1704)
    n, k = 128, 4
    path, out = H / 'virtual', R / 'virtual'
    path.mkdir(parents=True)
    out.mkdir(parents=True)
    for file in [Path('cache/allowlist.json'), Path('cache/warnings.json'), out / 'checks.json']:
        file.write_text('{}')
    ids = np.array([f'TOY-{i:03}' for i in range(n)])
    group = np.repeat(np.arange(2), [80, 48])
    z = np.r_[rng.uniform(.2, 2.4, 80), rng.uniform(4.2, 11.8, 48)]
    template = rng.integers(4, size=n) + 4 * (1 - group)
    shape = toy_grid(z)[np.arange(n), template]
    clean = shape * rng.uniform(8, 85, (n, 1))
    sigma = rng.uniform(4, 8, clean.shape)
    err = sigma.repeat(k, axis=0)
    noise = rng.normal(size=err.shape) * err
    flux = clean.repeat(k, axis=0) + noise
    score = np.linalg.norm(np.maximum(flux / err, 0), axis=1)
    detected = score >= 6
    grid = toy_grid(Z)
    np.savez(H / 'measurements.npz', id=ids, bands=B, f=clean, e=sigma)
    np.savez(H / 'library.npz', grid=grid, wave=C['pivot'], sed=grid,
             discrete_names=[f'Step {i+1}' for i in range(grid.shape[1])])
    scores = [[], []]
    for f, e in zip(flux[detected], err[detected]):
        log_like, _ = discrete(grid, f / e, 1 / e)
        for arr, ll in zip(scores, [log_like.max(1), logsumexp(log_like, axis=1)]):
            density = np.exp(ll - ll.max())
            arr.append(density / (density @ linear(Z, 0, 15)))
    for m, values in enumerate(scores):
        np.save(path / f'{m}.npy', values)
    d = Bag(id=ids.repeat(k), draw=np.tile(np.arange(k), n), k=k,
            flux=flux, err=err, noise=noise, score=score, stratum=group.repeat(k),
            detected=detected, good=detected, valid=np.ones_like(flux, bool),
            z=z.repeat(k), w=np.where(group == 0, 8., 1.).repeat(k) / k,
            ihash=digest(H / 'measurements.npz'), phash=''.join(digest(path / f'{i}.npy') for i in range(2)))
    np.savez(path / 'inputs.npz', **vars(d))
    for m, values in enumerate(scores):
        np.savez(out / f'prior_{m}.npz', **newprior(d, np.array(values) @ quad(), m))
