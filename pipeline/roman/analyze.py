"""V3 masks & errors. Adapted from Dropout_Atlas_v2/src/phot_analyze.py."""

import numpy as np
from astropy.stats import mad_std
from photutils.aperture import AperturePhotometry, CircularAperture
from scipy.ndimage import maximum, maximum_filter

from phot_base import BANDS, PAD, PARAMS, SUFFIX, log, save,tileinfo,cell_shift,IMAGES
from romancal.source_catalog._detection import make_segmentation_image
from PIL import Image


def measure(img, xy, rad):
    ap = CircularAperture(xy, r=rad)
    return np.asarray(
        AperturePhotometry(np.asarray(img), ap, method="exact").flux
    ).reshape(-1)


def quadrants(xy, nx, ny):
    return (xy[:, 0] >= nx / 2).astype(int) + 2 * (xy[:, 1] >= ny / 2).astype(int)


def analyze(
    out,
    tile,
    x0,
    y0,
    a,
    arcsec,
    pa,
    models,
    masks,
    infos,
    matched,
    inspection,
    seg,
    cat,
):
    ny, nx = seg.shape
    core = np.s_[PAD:-PAD, PAD:-PAD]
    labels = np.asarray(cat["label"])
    xy = np.stack([cat["x_centroid"], cat["y_centroid"]], axis=1).astype("f8")
    assert np.isfinite(xy).all()
    X, Y = xy.T
    keep = (
        (X >= PAD - 0.5)
        & (X < nx - PAD - 0.5)
        & (Y >= PAD - 0.5)
        & (Y < ny - PAD - 0.5)
    )
    ix, iy = np.rint(xy).astype(int).T
    assert ((ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)).all()
    coverage = masks.all(0)
    c2 = np.logical_and.reduce([np.bitwise_count(m.context[0]) == 2 for m in models])
    # Guard the aperture and compact kernel footprint from holes and boundaries.
    guard = np.array(
        [
            ~maximum_filter(~m, size=(17 if j < 5 else 11), mode="constant", cval=True)
            for j, m in enumerate(masks)
        ]
    )
    annulus = coverage & ~maximum_filter(
        (seg != 0) | ~coverage, size=25, mode="constant", cval=True
    )
    rng = np.random.default_rng(20261218 + tile)
    by, bx = np.nonzero(annulus & c2)
    n = min(len(by), 5000 if tile >= 0 else 500)
    assert n >= 300
    idx = rng.choice(len(by), n, replace=False)
    blanks = np.column_stack([bx[idx], by[idx]]) + rng.uniform(-0.49, 0.49, (n, 2))
    radius = 0.2 / np.mean(arcsec)
    bm = np.array([measure(matched[b], blanks, radius) for b in BANDS]).T
    bn = np.array([measure(m.data.value, blanks, radius) for m in models]).T
    be = np.sqrt(np.array([measure(m.err.value**2, blanks, radius) for m in models]).T)
    assert np.isfinite(bm).all() and np.isfinite(be).all()
    q = quadrants(blanks, nx, ny)
    med = np.median(bm, axis=0)
    s = mad_std(bm, axis=0)
    baseline = np.median(be, axis=0)
    ratio = s / baseline
    # Clip only to describe inter-band correlation. Retain all for MAD estimates.
    corr = np.corrcoef(np.clip((bm - med) / s, -4, 4).T)
    local = np.array(
        [mad_std(bm[q == j], axis=0) if (q == j).sum() >= 120 else s for j in range(4)]
    )
    base = np.array(
        [
            np.median(be[q == j], axis=0) if (q == j).sum() >= 120 else baseline
            for j in range(4)
        ]
    )
    log("BLANKS", n, med, s, baseline, ratio, local)
    assert (s > 0).all()
    save(out / "blanks.npz", xy=blanks, matched=bm, native=bn, formal=be, quadrant=q)

    def columns(prefix, suffixes, err=False):
        return np.stack(
            [
                np.array(
                    cat[f"{prefix}_{b}_flux" + ("_err" if err else "")], dtype="f8"
                )
                for b in suffixes
            ],
            axis=1,
        )

    f = columns("aper02", SUFFIX)
    e = columns("aper02", SUFFIX, True)
    fn = columns("aper02", BANDS)
    en = columns("aper02", BANDS, True)
    assert np.allclose(e, en, equal_nan=True)
    assert np.array_equal(f[:, -1], fn[:, -1], equal_nan=True)
    qobj = quadrants(xy, nx, ny)
    empirical = np.sqrt(local[qobj] ** 2 + np.maximum(0, e**2 - base[qobj] ** 2))
    # Catalog masks neighboring segments. Measure fraction of 0.2" aperture lost.
    fractions = np.zeros(len(labels))
    for i, mask in enumerate(CircularAperture(xy, radius).to_mask(method="exact")):
        cut = mask.cutout(seg, fill_value=0)
        fractions[i] = np.sum(mask.data * ((cut > 0) & (cut != labels[i]))) / np.sum(
            mask.data
        )
    clean = keep & (fractions == 0) & guard.all(0)[iy, ix]
    assert clean.sum() >= 3
    manual = np.array([measure(matched[b], xy[clean], radius) for b in BANDS]).T
    delta = (manual - f[clean]) / np.maximum(1, abs(f[clean]))
    log(
        "APERTURE CROSSCHECK",
        clean.sum(),
        np.median(abs(delta), axis=0),
        np.max(abs(delta), axis=0),
    )
    assert np.median(abs(delta)) < 0.001
    good = (
        guard[:, iy, ix].T
        & np.isfinite(f)
        & np.isfinite(e)
        & (e > 0)
        & (fractions[:, None] < 0.20)
    )
    detimg = inspection["det"]
    rms = inspection["rms"]
    significance = np.divide(
        detimg, rms, out=np.full_like(detimg, np.nan), where=rms > 0
    )
    det = maximum(significance, labels=seg, index=labels)
    valid_flux = np.where(good, f, np.nan)
    valid_err = np.where(good, empirical, np.nan)
    near = np.asarray(cat["nn_distance"])
    sn = f / empirical
    shape = np.stack([cat[f"is_extended_{b}"] for b in BANDS], axis=1)
    compact = ((fn / en > 20) & ~shape).sum(1) >= 3
    bad_core = seg[iy, ix] != labels
    single = np.bitwise_count(np.stack([m.context[0, iy, ix] for m in models], axis=1)) != 2
    flags = []
    for i in range(len(labels)):
        reasons = []
        if compact[i]:
            reasons.append("compact · star risk")
        if near[i] < 0.6:
            reasons.append("neighbor < 0.6″")
        if fractions[i] > 0.001:
            reasons.append(f"blend mask {fractions[i] * 100:.0f}%")
        if fractions[i] >= 0.2:
            reasons.append("masked aperture")
        if not guard[:, iy[i], ix[i]].all():
            reasons.append("coverage edge")
        if single[i].any():
            reasons.append("partial depth")
        if bad_core[i]:
            reasons.append("off-segment center")
        if np.any(np.abs(sn[i]) > 300):
            reasons.append("bright · saturation risk")
        if not good[i].all() and fractions[i] < 0.2 and guard[:, iy[i], ix[i]].all():
            reasons.append("invalid flux/error")
        flags.append(" · ".join(reasons))
    # IDs are local to this six-product segmentation run. Keep original labels, no sorting dependence.
    # Keep a pre-deblend family key, and full-pad centroids for seam diagnostics.
    parent = make_segmentation_image(detimg, PARAMS["snr_threshold"], PARAMS["npixels"], rms, deblend=False, mask=~np.isfinite(detimg)).data
    assert np.array_equal(parent>0,seg>0)
    pp=seg>0
    pairs=np.unique(np.stack([parent[pp],seg[pp]],axis=1),axis=0)
    pairs=pairs[np.argsort(pairs[:,1])]
    assert np.array_equal(pairs[:,1],labels)
    family=pairs[:,0]
    n_child=np.bincount(family)[family]
    del parent, pairs, pp
    cell,tx,ty,*_=tileinfo(2 if tile<0 else tile)
    dx,dy=cell_shift(cell)
    sca=np.zeros((len(labels),6),dtype="u1")
    for j,m in enumerate(models):
        raw=m.context[0,iy,ix]
        for bit,d in enumerate(infos[j]["detector"]):
            hit=(raw&(1<<bit))!=0
            assert np.isin(sca[hit,j],[0,int(d[-2:])]).all()
            sca[hit,j]=int(d[-2:])
    vals = dict(
        id=np.array([f"X{tile + 1:02d}-{int(k):04d}" for k in labels]),
        cell=np.full(len(labels),cell), pre_label=family, n_child=n_child, detector=sca,
        label=labels,
        tile=np.full(len(labels), tile, dtype="i2"),
        x=X+x0+dx, cell_x=X+x0,
        y=Y+y0+dy, cell_y=Y+y0,
        ra=np.array(cat["ra"]),
        dec=np.array(cat["dec"]),
        flux=valid_flux,
        err=valid_err,
        valid=good,
        flags=np.array(flags),
        det=det,
        aperture_mask=fractions,
        nn=near,
        compact=compact,
        off_center=bad_core,
        raw_matched=f,
        raw_err=e,
        native=fn,
        native_err=en,
        native04=columns("aper04", BANDS),
        matched04=columns("aper04", SUFFIX),
        matched08=columns("aper08", SUFFIX),
        extended=shape,
        guarded=guard[:, iy, ix].T,
        coverage=masks[:, iy, ix].T,
        contributors=np.array([m.context[0, iy, ix] for m in models]).T.astype("u1"),
        area=np.asarray(cat["segment_area"]),
    )
    save(out / "real.npz", **{k: v[keep] for k, v in vals.items()})
    # Keep padded centroids and segmentation for edge audit.
    save(out/"segments.npz", x0=x0+dx, y0=y0+dy, seg=seg, x=vals["x"],y=vals["y"],label=labels,keep=keep,n_child=n_child)
    if tile>=0:
        render(tx,ty,models,masks,seg,core)
    area = a[core].astype("f8") * 206264.80624709636**2 / 3600
    summaries = {}
    for name, region in [
        ("core", np.ones_like(coverage)),
        ("context", np.logical_and.reduce([m.context[0] != 0 for m in models])),
        ("good", coverage),
        ("two", coverage & c2),
        ("guard", guard.all(0)),
    ]:
        summaries[name] = [int(region[core].sum()), float(area[region[core]].sum())]
    counts = dict(
        padded=len(cat),
        parent=keep.sum(),
        validAll=(good.all(1) & keep).sum(),
        perBand=good[keep].sum(0).tolist(),
        compact=(compact & keep).sum(),
        blend=((fractions > 0.001) & keep).sum(),
        masked=((fractions >= 0.2) & keep).sum(),
        negative=((f < 0) & good)[keep].sum(0).tolist(),
        neighbors=((near < 0.6) & keep).sum(),
    )
    log("SAMPLE", counts, "AREAS", summaries)
    return dict(
        tile=tile,
        params=PARAMS,
        input=infos,
        area=summaries,
        counts=counts,
        scale=float(np.mean(arcsec)),
        orientation=pa.tolist(),
        median=med.tolist(),
        mad=s.tolist(),
        local=local.tolist(),
        localFormal=base.tolist(),
        formal=baseline.tolist(),
        nativeMad=mad_std(bn, axis=0).tolist(),
        correlation=corr.tolist(),
        nblank=n,
        quadrantN=np.bincount(q, minlength=4).tolist(),
        aperture_check=dict(
            n=clean.sum(),
            frac_median=np.median(abs(delta), axis=0).tolist(),
            frac_max=np.max(abs(delta), axis=0).tolist(),
        ),
    )

def render(tx,ty,models,masks,seg,core):
    # Display only. Native, sky-subtracted nJy/px, same softening in every filter.
    def write(name,img,jpeg=False):
        im=Image.fromarray(np.ascontiguousarray(img[::-1]))
        im.save(IMAGES / (name+f"_{tx}_{ty}."+("jpg" if jpeg else "png")),quality=86,subsampling=0)
    data=np.array([m.data.value[core] for m in models],dtype="f4")
    ok=masks[:,PAD:-PAD,PAD:-PAD]
    data[~ok]=0
    def stretch(f): return np.clip(18+51*np.arcsinh(f/1.2),0,255).astype("u1")
    for b,f,m in zip(BANDS,data,ok,strict=True):
        write(b.upper(),np.where(m,stretch(f),0).astype("u1"),True)
    cnt=ok.sum(0)
    rgb=stretch(data.reshape(3,2,*cnt.shape).mean(1)[::-1].transpose(1,2,0))
    rgb[cnt!=6]=stretch((data.sum(0)/np.maximum(1,cnt))[cnt!=6])[:,None]
    rgb[cnt==0]=0
    write("RGB",rgb,True)
    write("coverage",np.where(cnt==6,255,np.where(cnt>0,128,0)).astype("u1"))
    write("segments",((seg[core]>0)*255).astype("u1"))
