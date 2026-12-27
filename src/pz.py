"""Independent, cached implementation of two discrete LePHARE aggregations
and two EAZY-style profile fits. The optional grid builder requires external templates and response curves.
Only signed fluxes, errors and validity enter the four likelihoods.
"""
import argparse
from hashlib import sha256
from pathlib import Path
import json
import os
import time
import numpy as np
import scipy
from scipy.optimize import nnls
from scipy.special import logsumexp
from pz_grid import GRIDSTEP, WINDOWS, library, digest, atomic_npz

NAMES = np.array(['MIN · COSMOS', 'BAY · COSMOS', 'NNLS · FSPS', 'NNLS · +Larson'])


def interval_weights(z, lo, hi):
    """Coefficients for integral of a piecewise-linear density on [lo,hi]."""
    dz = np.diff(z)
    assert lo < hi and (dz > 0).all()
    left, right = [np.clip((bound-z[:-1])/dz, 0., 1.) for bound in (lo, hi)]
    width = dz * (right-left)
    out = np.zeros(len(z))
    out[1:] = (left+right)*width/2
    out[:-1] += width - out[1:]
    return out


def discrete(grid, y, iv):
    """Vectorized profile in amplitude over all z and all single spectra."""
    x = grid * iv
    norm2 = np.einsum('ztb,ztb->zt', x, x)
    cross = np.einsum('ztb,b->zt', x, y)
    amp = np.maximum(0., cross) / norm2
    # Explicit residuals avoid catastrophic cancellation for bright sources.
    r = x * amp[..., None] - y
    ll = -.5*np.einsum('ztb,ztb->zt', r, r)
    return ll, amp


def combinations(grid, y, iv):
    """Weighted, column-conditioned nonnegative LS on all z. No pruning."""
    mat = grid * iv
    norms = np.sqrt(np.einsum('ztb,ztb->zt', mat, mat))
    design = np.ascontiguousarray((mat / norms[...,None]).transpose(0,2,1))
    if not np.isfinite(design).all():
        raise FloatingPointError('Invalid NNLS design')
    coeff = np.empty_like(norms)
    ll = np.empty(len(grid))
    for j, A in enumerate(design):
        c, r = nnls(A, y, maxiter=600)
        coeff[j] = c
        ll[j] = -.5*r*r
    return ll, coeff/norms


def modes(z, ll):
    """Secondary local maximum, counting each plateau once; endpoints allowed."""
    j = int(ll.argmax())
    # Equal-adjacent plateaus use the first grid point, as does np.argmax.
    distinct = np.flatnonzero(np.r_[True, np.diff(ll) != 0])
    h = ll[distinct]
    peak = distinct[(h > np.r_[-np.inf,h[:-1]]) & (h > np.r_[h[1:],-np.inf])]
    other = peak[np.abs(z[peak]-z[j]) >= .5-1.e-12]
    s = int(other[np.argmax(ll[other])]) if len(other) else -1
    return j, s


def summarize(table, i, m, ll, lib, quad, explain=None):
    """Normalize in z, preserving the whole support. Report ambiguous cases."""
    z = lib['z']
    if not np.isfinite(ll).all():
        table['status'][i,m] = 4
        return
    if np.ptp(ll) < 1.e-10:
        table['status'][i,m] = 3
        return
    # Exact NNLS interpolation can produce a broad zero-residual plateau.
    # Collapse machine-level log likelihood differences; keep the first knot,
    # issue a tie flag and use precisely this density for argmax everywhere.
    shifted = ll-ll.max()
    shifted[shifted >= -1.e-10] = 0.
    j, s = modes(z, shifted)
    p = np.exp(shifted)
    p /= p @ quad[0]
    table['pdf'][i,m] = p
    table['q'][i,m] = quad[1:] @ p
    table['edge'][i,m] = bool(max(shifted[0],shifted[-1]) >= -1.e-10)
    table['tied'][i,m] = np.count_nonzero(shifted >= -1.e-10) > 1
    table['peaks'][i,m,0] = z[j]
    if s >= 0:
        table['peaks'][i,m,1] = z[s]
        table['logratio'][i,m] = shifted[s]
    if explain is not None:
        for side,k in enumerate((j,s)):
            if k < 0:
                continue
            model, spectrum = explain(m, k, side)
            table['model'][i,m,side] = model
            table['sed'][i,m,side] = spectrum
        opposite = np.flatnonzero((z < WINDOWS[0,0]) != (z[j] < WINDOWS[0,0]))
        r = opposite[shifted[opposite].argmax()]
        table['rival_z'][i,m] = z[r]
        table['rival_model'][i,m] = explain(m,r,None)[0]
        table['rival_logratio'][i,m] = shifted[r]
    table['status'][i,m] = 0


def fit_one(i, f, e, use, table, lib, quad, detail):
    # Zero inverse-variance weight removes invalid bands; no flux sentinels.
    iv = np.divide(1., e, where=use, out=np.zeros(6))
    y = np.where(use, f, 0.) * iv
    if not np.isfinite(y).all():
        table['status'][i] = 4
        return
    grid = lib['grid']
    single, amp = discrete(grid[:,:31], y, iv)

    def explain(m, k, side):
        if m < 2:
            if m == 0:
                b = int(single[k].argmax())
                a = np.zeros(31)
                a[b] = amp[k,b]
                if side is not None:
                    table['best'][i,side] = b
            else:
                weights = np.exp(single[k]-single[k].max())
                weights /= weights.sum()
                a = weights * amp[k]
                if side is not None:
                    table['bay'][i,side] = weights
            return a @ grid[k,:31], a @ lib['sed'][k,:31]
        a = np.zeros(18)
        a[:coeff.shape[1]] = coeff[k]
        parts = a[:,None] * grid[k,31:]
        pred = parts.sum(0)
        if side is not None:
            table['coeff'][i,m-2,side] = a
            out = table['contrib'][i,m-2,side]
            np.divide(parts, pred, out=out, where=pred > 0)
        return pred, a @ lib['sed'][k,31:]

    for m in range(len(table['names'])):
        if m == 0:
            ll = single.max(axis=1)
        elif m == 1:
            ll = logsumexp(single, axis=1) - np.log(single.shape[1])
        else:
            try:
                ll, coeff = combinations(grid[:,31:43 if m == 2 else 49], y, iv)
            except (RuntimeError, FloatingPointError) as ex:
                print('NNLS failed', i, m, str(ex), flush=True)
                table['status'][i,m] = 4
                continue
        summarize(table, i, m, ll, lib, quad, explain if detail else None)


def prepare(data):
    """Use an explicit allowlist so no redshift, SED or dropout tags can leak."""
    ids = data['id'].astype(str)
    n = len(ids)
    f, e = data['flux'].astype(float), data['err'].astype(float)
    valid = data['valid'].astype(bool)
    detected = data['detected'].astype(bool) if 'detected' in data else np.ones(n,bool)
    assert detected.shape == ids.shape == (n,)
    assert valid.shape == f.shape == e.shape == (n,6)
    used = valid & np.isfinite(f) & np.isfinite(e) & (e>0)
    return ids,f,e,used,detected


def fit(data, lib, detail=True, fast=False, report=0):
    ids, f, e, used, detected = prepare(data)
    z = lib['z']
    n, m = len(ids), (2 if fast else 4)
    def empty(*tail):
        return np.full((n, *tail), np.nan)
    results = dict(id=ids, used=used, detected=detected, names=NAMES[:m], z=z,
                   status=np.full((n,m),2,np.uint8), pdf=empty(m,len(z)),
                   edge=np.zeros((n,m),bool), tied=np.zeros((n,m),bool),
                   q=empty(m,len(WINDOWS)), windows=WINDOWS, peaks=empty(m,2),
                   logratio=empty(m), bands=lib['bands'], pivot=lib['pivot'])
    if detail:
        results.update(best=np.full((n,2),-1,np.int16), bay=empty(2,31),
                       coeff=empty(m-2,2,18), contrib=empty(m-2,2,18,6),
                       model=empty(m,2,6), sed=empty(m,2,96), wave=lib['wave'],
                       discrete_names=lib['discrete_names'], basis_names=lib['basis_names'],
                       rival_z=empty(m), rival_logratio=empty(m), rival_model=empty(m,6))
    quad = np.array([interval_weights(z,a,b) for a,b in [(0.,15.),*WINDOWS]])
    # Every template is nearly extinguished in F158 and bluer by z=15.
    # Require at least one physically supported band at *every* grid point.
    assert (lib['grid'][-1,:,:5].max() < 1e-70 and np.all(lib['grid'][-1,:,5] == 1.))
    results['status'][~detected] = 1
    active = np.flatnonzero(detected & used[:,5] & (used.sum(1)>=3))
    start = time.perf_counter()
    for j,i in enumerate(active,1):
        fit_one(i,f[i],e[i],used[i],results,lib,quad,detail)
        if report and (j == 10 or j % report == 0 or j == len(active)):
            print(f'{j}/{len(active)} fits | {time.perf_counter()-start:.2f} s', flush=True)
    return results


def run(args):
    t0 = time.perf_counter()
    lib = library(args.step)
    path = args.input
    detail = args.detail or path.stem.startswith('real')
    key = sha256((digest(path)+digest(Path(__file__))+str(lib['fingerprint'])+
                  scipy.__version__+repr((args.step, args.fast, detail))).encode()).hexdigest()
    out = args.out or Path('cache')/('pz_'+path.name)
    if out.exists() and not args.force:
        with np.load(out) as saved:
            if 'key' in saved and str(saved['key']) == key:
                print('Cache match', out, key)
                return
    with np.load(path) as data:
        t = time.perf_counter()
        results = fit(data,lib,detail,args.fast,report=500)
        elapsed = time.perf_counter()-t
        ids,f,e,used,detected = prepare(data)
    assert len(results['id']) == len(ids)
    assert np.array_equal(ids,results['id'])
    results['key'] = np.array(key)
    results['grid_key'] = lib['fingerprint']
    results['input_hash'] = np.array(digest(path))
    # Detect a changed input before replacing the previous working checkpoint.
    assert sha256((str(results['input_hash'])+digest(Path(__file__))+str(lib['fingerprint'])+
                   scipy.__version__+repr((args.step, args.fast, detail))).encode()).hexdigest() == key
    for i in range(0,len(ids),512):
        pdf = results['pdf'][i:i+512]
        ok = results['status'][i:i+512] == 0
        assert np.isnan(pdf[~ok]).all()
        assert np.allclose(np.trapezoid(pdf[ok],lib['z']),1.,rtol=1.e-12)
        assert np.array_equal(lib['z'][pdf[ok].argmax(-1)], results['peaks'][i:i+512,:,0][ok])
    atomic_npz(out,**results)
    info = dict(input=str(path), output=str(out), input_hash=str(results['input_hash']),
                key=key, grid_key=str(results['grid_key']), names=list(results['names']),
                n=len(ids), detected=int(detected.sum()), usable_per_band=used.sum(0).tolist(),
                negative_per_band=((f<0)&used).sum(0).tolist(),
                negative_below_eazy_cut_per_band=((f<=-90)&used).sum(0).tolist(),
                sigma_median=np.nanmedian(np.where(used,e,np.nan),axis=0).tolist(),
                band_counts=np.bincount(used.sum(1),minlength=7).tolist(),
                status=[np.bincount(s,minlength=5).tolist() for s in results['status'].T],
                tied=results['tied'].sum(0).tolist(),edge=results['edge'].sum(0).tolist(),
                z_min=float(lib['z'][0]),z_max=float(lib['z'][-1]),points=len(lib['z']),
                fit_seconds=round(elapsed,3),total_seconds=round(time.perf_counter()-t0,3),
                output_bytes=out.stat().st_size)
    print(json.dumps(info, indent=2,ensure_ascii=False))
    Path('logs',out.stem+'.json').write_text(json.dumps(info,indent=2,ensure_ascii=False)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--out',type=Path)
    parser.add_argument('--step',type=float,default=GRIDSTEP)
    parser.add_argument('--fast',action='store_true',help='Discrete models only')
    parser.add_argument('--detail',action='store_true',help='Include model explanations (default on for real*)')
    parser.add_argument('--force',action='store_true',help='Recompute even on a fingerprint match')
    run(parser.parse_args())
