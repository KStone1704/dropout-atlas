"""Noiseless Virtual Roman from individual COSMOS2025 galaxies.
Fits a nonnegative, piecewise-linear observed-frame continuum in f_nu
vs log(wavelength), forward-integrated with one IGM transmission at the
catalog PDF median. This is a new empirical fit, not an official SED.
"""

import importlib.util
import json
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.sparse import csr_matrix

from cosmos_aperture import BANDS
bands = ['CFHT-u', 'HSC-g', 'HSC-r', 'HSC-i', 'HST-F814W', 'HSC-z', 'HSC-y', 'UVISTA-Y', 'F115W', 'UVISTA-J', 'F150W', 'UVISTA-H', 'UVISTA-Ks', 'F277W', 'F444W']

SEED = 12172026
EDGES = [0, 2.5, 4.12, 6.15, 7.69, 9.51, 11.94, 15.00001]
LIMIT = [4200, 900, 1300, 10000, 10000, 10000, 10000]
SEDPY = "cfht_megacam_us_9301 hsc_g hsc_r hsc_i acs_wfc_f814w hsc_z hsc_y vista_vircam_Y jwst_f115w vista_vircam_J jwst_f150w vista_vircam_H vista_vircam_Ks jwst_f277w jwst_f444w".split()
KNOTS = (
    np.array([0.38, 0.48, 0.62, 0.76, 0.90, 1.03, 1.15, 1.30, 1.49, 1.68, 1.93, 2.2, 2.78, 4.42]) * 1e4
)
CACHE = Path("cache")


def frame():
    t = pd.read_parquet(CACHE / "cosmos_field.parquet").sort_index()
    seq = {"photometric_rows": len(t)}
    tests = {
        "warn0": t["warn-flag"] == 0,
        "clean_HSC": t["flag-star-HSC"] == 0,
        "clean_JWST": t["flag-star"] == 0,
        "Type0": t.Type == 0,
        "abs_magF444W_lt30": t["mag-mod-F444W"].abs() < 30,
        "positive_final": t.zfinal > 0,
        "positive_median": t["zPDF-med"] > 0,
    }
    ok = pd.Series(True, index=t.index)
    for k, v in tests.items():
        ok &= v
        seq[k] = int(ok.sum())
    t = t.loc[ok].copy()
    assert np.all(t.zfinal == t["zPDF-med"])
    t["stratum"] = pd.cut(t["zPDF-med"], EDGES, right=False, labels=False)
    assert t.stratum.notna().all()
    return t, seq


def sample(t, seq):
    rng = np.random.default_rng(SEED)
    keep = []
    out = []
    for j, n in enumerate(LIMIT):
        a = t[t.stratum == j]
        m = min(n, len(a))
        selected = (
            a.loc[np.sort(rng.choice(a.index, size=m, replace=False))].copy()
            if m < len(a)
            else a.copy()
        )
        selected["weight"] = len(a) / m
        keep.append(selected)
        out.append(
            dict(
                stratum=j,
                zlo=EDGES[j],
                zhi=EDGES[j + 1],
                N=len(a),
                n=m,
                p=m / len(a),
                weight=len(a) / m,
                blend_N=int(a["flag-blend"].sum()),
                blend_n=int(selected["flag-blend"].sum()),
                spec_N=int(a.specz.count()),
                spec_n=int(selected.specz.count()),
            )
        )
    x = pd.concat(keep).sort_index()
    assert x.index.is_unique and np.isclose(x.weight.sum(), len(t))
    info = dict(
        flow=seq,
        seed=SEED,
        strata=out,
        n=len(x),
        n_spec=int(x.specz.count()),
        n_blend=int(x["flag-blend"].sum()),
    )
    print("frame", seq)
    print(pd.DataFrame(out).to_string(index=False))
    (CACHE / "cosmos_frame.json").write_text(json.dumps(info, indent=2) + "\n")
    x.to_parquet(CACHE / "cosmos_sample.parquet")
    return x


@lru_cache(None)
def filters():
    d = Path(importlib.util.find_spec("sedpy").origin).parent / "data" / "filters"
    curves = []
    for name in SEDPY:
        w, a = np.loadtxt(d / (name + ".par"), usecols=(0, 1)).T
        assert np.all(np.diff(w) > 0) and np.isfinite(a + w).all()
        if name.startswith("vista_"):
            # Clip tiny off-filter noise excursions with both signs.
            a = np.where(a >= 0.005 * a.max(), a, 0)
        curves.append((w, np.maximum(0, a)))
    # v8 WFI03 effective area (m²), wavelength in microns. Convert to Angstrom.
    tab = pd.read_csv(
        "raw/filters/Roman_effarea_v8_SCA03_20240301.ecsv", comment="#", skipinitialspace=True
    )
    assert tab.columns[1:7].tolist() == list(BANDS)
    curves.extend((tab.Wave.values * 1e4, tab[b].values) for b in BANDS)
    return curves


def weights(wave):
    assert np.all(np.diff(wave) > 0)
    dx = np.gradient(wave)
    dx[[0, -1]] *= 0.5
    W = []
    for lam, curve in filters():
        assert wave.min() <= lam[curve > 0].min() and wave.max() >= lam[curve > 0].max()
        raw = np.interp(wave, lam, curve, left=0, right=0) * dx / wave
        W.append(raw / raw.sum())
    return np.array(W)


@lru_cache(None)
def design(step=10):
    # Uniform grid includes all nonzero filter segments and all WFI effective-area nodes.
    w = np.arange(2600.0, 53000.0 + step, step)
    W = weights(w)
    phi = np.array([np.interp(np.log(w), np.log(KNOTS), u) for u in np.eye(len(KNOTS))]).T
    assert np.allclose(phi.sum(1), 1)
    from eazy.igm import Inoue14

    return w, csr_matrix(W), phi, Inoue14()


def matrix(z, step=10):
    w, W, phi, igm = design(step)
    if z < 2600 / 1216.0 - 1:
        return W @ phi
    t = np.ones_like(w)
    t[w < 912 * (1 + z)] = 0
    blue = (w >= 912 * (1 + z)) & (w < 1216 * (1 + z))
    if blue.any():
        t[blue] = igm.full_IGM(z, w[blue])
    return W @ (phi * t[:, None])


def measurements(t):
    # Use calibrated model uncertainty. Missing values have zero statistical
    # weight. Signed fluxes including negatives remain inputs.
    f = t[["Flux-mod-" + b for b in bands]].values * 1e3
    e = t[["e_Flux-c-mod-" + b for b in bands]].values * 1e3
    valid = (e > 0) & np.isfinite(e + f)
    return f, e, valid


def fit_model(f, e, valid, z, step=10):
    # Relative floor limits leverage of high S/N photometry. Dispersion per
    # knot second difference scales with available flux and measurement noise.
    # Smoothness regularizes unconstrained spectral structure.
    X = matrix(z, step)
    err = np.hypot(e, 0.05 * f)
    amp = np.maximum(10.0, np.median(np.maximum(0, f[[4, 8, 10, 13, 14]])))
    rough = max(0.30 * amp, 10.0)
    L = np.diff(np.eye(len(KNOTS)), 2, axis=0) / rough
    A = np.vstack([X[: len(f)][valid] / err[valid, None], L])
    y = np.r_[f[valid] / err[valid], np.zeros(len(L))]
    c = nnls(A, y, maxiter=500)[0]
    yhat = X @ c
    return yhat[-6:], c, yhat[:-6]


def project(t, step=10):
    f, e, valid = measurements(t)
    z = t["zPDF-med"].values
    print(
        "n valid distribution",
        np.unique(valid.sum(1), return_counts=True),
        "negative retained",
        ((f < 0) & valid).sum(0),
    )
    assert np.all(valid.sum(1) >= 10) and np.all(valid[:, [4, 8, 10]])
    t0 = time.perf_counter()
    pred = []
    knots = []
    back = []
    for i in range(len(f)):
        p, c, u = fit_model(f[i], e[i], valid[i], z[i], step)
        pred.append(p)
        knots.append(c)
        back.append(u)
        if i in [0, 99, 999] or (i + 1) % 2000 == 0:
            print("projected", i + 1, round(time.perf_counter() - t0, 3), "s", flush=True)
    p = np.array(pred)
    assert p.shape == (len(f), 6) and np.isfinite(p).all() and np.all(p >= 0)
    print("all-zero rows", np.sum(p.max(1) == 0), "projection time", time.perf_counter() - t0)
    return dict(
        flux=p, knots=np.array(knots), back=np.array(back), input_flux=f, input_err=e, input_mask=valid
    )


def columns(t):
    return dict(
        id=np.array(t.index.astype(str).tolist()),
        z=t["zPDF-med"].values,
        zfinal=t.zfinal.values,
        zchi2=t.zchi2.values,
        specz=t.specz.values,
        weight=t.weight.values,
        stratum=t.stratum.values,
        radius=t["Radius-Sersic"].values * 3600,
        radius_err=t["e_Radius-Sersic"].values * 3600,
        axis_ratio=t["axratio-Sersic"].values,
        n_sersic=t.Sersic.values,
        zlo=t["zPDF-l68"].values,
        zhi=t["zPDF-u68"].values,
        blend=t["flag-blend"].values,
        ra=t.RAJ2000.values,
        dec=t.DEJ2000.values,
        model_ra=t.RAMdeg.values,
        model_dec=t.DEMdeg.values,
        mag444=t["mag-mod-F444W"].values,
        seed=SEED,
        sed="15-band continuum · fixed zPDF",
        z_sed=t["zPDF-med"].values,
    )


def main():
    x = sample(*frame())
    data = columns(x)
    model = project(x)
    # Atomic promotion after checking ID and units. No truncation or fit-based selection.
    np.savez(
        CACHE / "cosmos_continuum.npz",
        **data,
        **model,
        obs_bands=bands,
        roman_bands=BANDS,
        knots_A=KNOTS,
    )
    np.savez(CACHE / "cosmos_pending.npz", **data, flux=model["flux"])
    with np.load(CACHE / "cosmos_pending.npz") as v:
        assert np.array_equal(v["id"].astype(np.int64), x.index) and np.all(v["z"] == v["zfinal"])
        print(v["id"][:4], v["z"][:4], v["flux"][:4])
    (CACHE / "cosmos_pending.npz").replace(CACHE / "cosmos.npz")


if __name__ == "__main__":
    main()
