"""Catalog proxy for PSF-matched aperture fluxes. All scales in arcseconds.
Apply a single achromatic elliptical Sérsic profile to an azimuthally averaged
encircled energy reference. This does not correct a catalog for deblending.
"""

from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.special import gammaincinv

BASE = Path.cwd()
BANDS = ("F062", "F087", "F106", "F129", "F158", "F184")


@lru_cache(None)
def ee():
    dst = BASE / "cache/cosmos_ee.npz"
    if not dst.exists():
        import asdf

        with asdf.open(BASE / "raw/phot_refs/roman_wfi_apcorr_0019.asdf") as f:
            doc = f.tree["roman"]["data"]
            assert all(np.allclose(doc[b]["ee_radii"], doc["F184"]["ee_radii"]) for b in BANDS)
            np.savez(
                dst,
                r=np.asarray(doc["F184"]["ee_radii"]),
                **{b: np.asarray(doc[b]["ee_fractions"]) for b in BANDS},
            )
    with np.load(dst) as f:
        return dict(f)


@lru_cache(None)
def response(aperture, band):
    # For each source offset s, integrate the azimuthal fraction inside a
    # circular aperture at every radial PSF quantile. The unmeasured PSF
    # wing beyond r=5" makes no contribution in the approximation.
    ref = ee()
    r, e = np.r_[0, ref["r"]], np.r_[0, ref[band]]
    assert np.all(np.diff(e) > 0) and e[-1] <= 1
    quant = (np.arange(2048) + 0.5) * e[-1] / 2048
    psf_r = np.interp(quant, e, r)
    grid = np.r_[0.0, np.geomspace(0.0001, 5 + aperture, 1535)]
    y = np.zeros_like(grid)
    y[0] = np.interp(aperture, r, e)
    for i in range(1, len(grid), 128):
        s = grid[i : i + 128, None]
        c = (s * s + psf_r**2 - aperture**2) / (2 * s * psf_r)
        y[i : i + 128] = (np.arccos(np.clip(c, -1, 1)) / np.pi).mean(axis=1) * e[-1]
    return grid, y


def fraction(radius, n_sersic, axis_ratio, aperture=0.2, band="F184", nr=96, na=12):
    """Total-to-aperture factor for a concentric elliptical Sérsic model.
    radius is R_e in arcsec, treated as semi-major. Nonphysical shape -> NaN.
    Pass the matched target band, or a native filter for per-band checks.
    """
    r, n, q = np.broadcast_arrays(*[np.asarray(a, dtype=float) for a in (radius, n_sersic, axis_ratio)])
    out = np.full(r.shape, np.nan)
    ok = np.isfinite(r + n + q) & (r > 0) & (q > 0) & (q <= 1) & (n > 0) & (n < 20)
    offset_grid, f = response(aperture, band)
    theta = (np.arange(na) + 0.5) * np.pi / 2 / na
    p = (np.arange(nr) + 0.5) / nr
    flat = np.where(ok.ravel())[0]
    for start in range(0, len(flat), 256):
        idx = flat[start : start + 256]
        a, b, c = [v.ravel()[idx, None] for v in [r, n, q]]
        # Normalized Sérsic luminosity per ellipse is Gamma-distributed
        # in t=b_n (r/R_e)^(1/n) with shape 2n.
        radial = a * (gammaincinv(2 * b, p) / gammaincinv(2 * b, 0.5)) ** b
        angular = (np.cos(theta) ** 2 + (c * np.sin(theta)) ** 2) ** 0.5
        off = radial[:, :, None] * angular[:, None, :]
        out.ravel()[idx] = np.interp(off, offset_grid, f, right=0).mean(axis=(1, 2))
    return out


if __name__ == "__main__":
    import pandas as pd

    a = pd.read_parquet("cache/cosmos_field.parquet")
    a = a[
        (a.Type == 0)
        & a.zfinal.gt(0)
        & (a["warn-flag"] == 0)
        & (a["flag-star-HSC"] == 0)
        & (a["flag-star"] == 0)
        & (a["mag-mod-F444W"].abs() < 30)
    ]
    a = a.sample(5000, random_state=230).sort_index()
    x = (a["Radius-Sersic"].values * 3600, a.Sersic.values, a["axratio-Sersic"].values)
    print("point source EE at 0.2 and 0.8", np.interp([0.2, 0.8], ee()["r"], ee()["F184"]))
    for ap in (0.2, 0.8):
        f = fraction(*x, aperture=ap)
        check = fraction(*(u[:100] for u in x), aperture=ap, nr=384, na=48)
        print(
            "aperture",
            ap,
            "N",
            len(a),
            "invalid",
            np.isnan(f).sum(),
            "p16/50/84",
            np.nanquantile(f, [0.16, 0.5, 0.84]),
            "max |delta| dense",
            np.nanmax(abs(f[:100] - check)),
        )
        if ap == 0.2:
            f02 = f
    print("median .2/.8 all", np.nanmedian(f02 / f))
    for sn in [10, 30]:
        bright = a["Flux-mod-F150W"].values * 1000 * f02 > sn * 10
        print(
            "F150W proxy SNR >",
            sn,
            "N",
            bright.sum(),
            "median .2/.8",
            np.nanmedian(f02[bright] / f[bright]),
        )
