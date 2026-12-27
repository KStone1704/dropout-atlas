"""Generate the shared, zero-prior Roman photo-z model grid.

Each SED is rest-frame f_lambda (arbitrary scale). The free nonnegative
normalization absorbs luminosity distance, c and all (1+z)-only factors.
A coefficient of 1 means that template's brightest predicted Roman band is 1 nJy.
"""
from pathlib import Path
import csv
from hashlib import sha256
import io
import tarfile
from importlib import metadata
from functools import lru_cache
import os
import numpy as np

RAW = Path('raw/pz')
RESP = Path('raw/filters/Roman_effarea_v8_SCA03_20240301.ecsv')
BANDS = np.array('F062 F087 F106 F129 F158 F184'.split())
WINDOWS = np.array([[4.12, 6.15], [6.15, 7.69], [7.69, 9.51], [9.51, 11.94]])
GRIDSTEP = 0.025


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def atomic_npz(path, **data):
    tmp = path.with_suffix(f'.{os.getpid()}.part.npz')
    np.savez_compressed(tmp, **data)
    tmp.replace(path)


def verify_inputs():
    """Fail on any byte drift before allowing a precomputed model cache."""
    manifest = RAW / 'manifest.csv'
    files = list(csv.DictReader(manifest.open()))
    assert len(files) == 46
    for row in files:
        p = RAW / row['file']
        assert p.stat().st_size == int(row['bytes']) and digest(p) == row['sha256'], p
    spec = next(r for r in csv.DictReader(RESP.with_name('sources.csv').open()) if r['filename'] == RESP.name)
    assert spec['sha256'] == digest(RESP)
    settings = [digest(manifest), digest(RESP), digest(Path(__file__)),
                metadata.version('eazy'), metadata.version('numpy')]
    return sha256('|'.join(settings).encode()).hexdigest()


def curves():
    """SCA03 effective areas in m² on an observed-frame Angstrom grid."""
    lines = [s for s in RESP.read_text().splitlines() if not s.startswith('#')]
    header = [s.strip() for s in lines[0].split(',')]
    assert header[:7] == ['Wave', *BANDS] and 'm^2' in RESP.read_text()[:250]
    table = np.loadtxt(lines[1:], delimiter=',')
    wave, area = table[:, 0] * 10000, table[:, 1:7]
    assert np.all(np.diff(wave) > 0) and (area >= 0).all() and (area.max(axis=0) > 0).all()
    pivot = np.sqrt(np.trapezoid(area * wave[:, None], wave, axis=0) /
                    np.trapezoid(area / wave[:, None], wave, axis=0))
    assert np.allclose(pivot, [6268, 8724, 10621, 12846, 15808, 18390], atol=1.)
    return wave, area, pivot


def spectra():
    """Return ordered EAZY-compatible rest SEDs. Reject conflicting duplicates."""
    paths = (RAW / 'COSMOS_MOD.list').read_text().split()
    fsps = [Path(s.split()[1]).name for s in (RAW / 'fsps.param').read_text().splitlines()]
    assert len(set(paths)) == 31 and len(set(fsps)) == 12
    raw = [np.loadtxt(RAW / p) for p in paths] + [np.loadtxt(RAW / 'sed' / p) for p in fsps]
    names = [Path(p).stem for p in paths] + [f'FSPS {i:02}' for i in range(1, 13)]
    with tarfile.open(RAW / 'LarsonSEDTemplates.tar.xz') as t:
        param = t.extractfile('tweak_fsps_QSF_12_v3_newtemplates.param').read().decode().splitlines()
        entries = [Path(s.split()[1]).name for s in param]
        assert entries[:12] == fsps and all(float(s.split()[2]) == 1 for s in param)
        assert entries[12:] == [f'binc100z001age{age}{suffix}.dat' for suffix in ('_cloudy', '') for age in ('6','65','7')]
        for p in entries[12:]:
            raw.append(np.loadtxt(io.BytesIO(t.extractfile(p).read())))
            names.append('BPASS' + ('+Cloudy' if 'cloudy' in p else '') + ' ' +
                         ('6.5' if 'age65' in p else '7' if 'age7' in p else '6'))
    assert len(set(names)) == len(raw) == 49
    vectors = []
    for i, a in enumerate(raw):
        assert np.isfinite(a).all() and a.shape[1] == 2 and a.min() >= 0
        w, fl = a.T
        if i < 31:
            dup, = np.flatnonzero(np.diff(w) == 0)
            assert w[dup] == 10000 and fl[dup] == fl[dup+1]
            assert w.min() == 316.23 and np.all(fl[w < 900] == 0)
            w, fl = np.delete(w, dup), np.delete(fl, dup)
        assert np.all(np.diff(w) > 0) and w.max() >= 20300 and w.min() <= (316.23 if i < 31 else 295)
        # Absolute units cancel. Preserve tabulated features and avoid overflow.
        fnu = fl * w**2
        fnu /= fnu[(w > 1000) & (w < 20500)].max()
        vectors.append((w, fnu))
    return np.array(names), vectors


@lru_cache(maxsize=1)
def igm():
    # This imports only the opacity routine. No PhotoZ defaults are read.
    from eazy.igm import Inoue14
    return Inoue14(scale_tau=1.0)


def transmission(z, obs):
    trans = np.ones_like(obs, dtype=float)
    short = obs < 1216 * (1+z)
    if z > 0 and short.any():
        trans[short] = igm().full_IGM(z, obs[short])
    assert np.all((trans >= 0) & (trans <= 1))
    return trans


def build(z):
    w, area, pivot = curves()
    names, vectors = spectra()
    # Union of every native sample and guard points around IGM discontinuities.
    # Add fine spacing also where low-resolution spectra straddle filter edges.
    lines = np.r_[igm().lam.ravel(), 911.8]
    rest = np.unique(np.concatenate([np.arange(290., 20501., 3.), np.arange(290., 1901., .5),
                     lines-.0001, lines+.0001] + [v[(v > 290) & (v < 20500)] for v, _ in vectors]))
    fnu = np.array([np.interp(rest, v, f) for v, f in vectors])
    weights = np.gradient(rest) / rest
    edges = np.linspace(4680., 20280., 97)  # SED display only, averaged in observed wavelength
    grid = np.empty((len(z), len(names), 6))
    sed = np.empty((len(z), len(names), 96), dtype=np.float32)
    for iz, red in enumerate(z):
        i0, i1 = np.searchsorted(rest, [edges[0]/(1+red), edges[-1]/(1+red)])
        obs = rest[i0:i1] * (1+red)
        trans = transmission(red, obs)
        # COSMOS_SED is tabulated down to 316.23 A and identically zero
        # below 900 A. Only continue that boundary value where IGM extinction
        # alone guarantees negligible response; never silently pad a live band.
        if np.any(rest[i0:i1] < 316.23):
            assert trans[rest[i0:i1] < 316.23].max() < 1e-80
        response = np.array([np.interp(obs, w, a) for a in area.T])
        kernel = response * weights[i0:i1]
        kernel /= kernel.sum(1)[:, None]
        projected = fnu[:,i0:i1] @ (kernel*trans).T
        scale = projected.max(1)[:, None]
        assert np.all(np.isfinite(projected)) and np.all(projected >= 0) and np.all(scale > 0)
        grid[iz] = projected / scale
        starts = np.searchsorted(obs, edges[:-1])
        step = weights[i0:i1] * obs
        # Downsampled SED is a plot aid. Never fit these display bins.
        sed[iz] = (np.add.reduceat(fnu[:,i0:i1]*(trans*step), starts, axis=1) /
                   np.add.reduceat(step, starts) / scale)
    return dict(z=z, grid=grid, sed=sed, wave=(edges[1:]+edges[:-1])/20000,
                bands=BANDS, pivot=pivot/10000, discrete_names=names[:31], basis_names=names[31:])


def library(step=GRIDSTEP):
    n = round(15 / step)
    assert np.isclose(n*step, 15)
    z = np.round(np.linspace(0, 15, n+1), 10)
    fp = verify_inputs()
    p = Path(f'cache/pz_grid_{n}.npz')
    if p.exists():
        with np.load(p) as cache:
            if str(cache['fingerprint']) == fp and np.array_equal(cache['z'], z):
                return dict(cache)
    data = build(z)
    data['fingerprint'] = np.array(fp)
    atomic_npz(p, **data)
    return data


if __name__ == '__main__':
    from time import perf_counter
    t = perf_counter()
    lib = library()
    print('grid', lib['grid'].shape, 'seconds', round(perf_counter()-t,2), 'pivot_um', lib['pivot'])
