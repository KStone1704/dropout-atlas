"""V3 expanded EDFS 1062. Adapted from Dropout_Atlas_v2/src/phot_measure.py."""

from __future__ import annotations

import argparse
import ast
import copy
import gc
import json
import logging
import time
from unittest.mock import patch

import numpy as np
import roman_datamodels.datamodels as dm
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.modeling.models import Shift
from romancal import __version__ as ROMANCAL
from romancal.datamodels import ModelLibrary
from romancal.multiband_catalog import MultibandCatalogStep
from romancal.multiband_catalog import _catalog_generator as cg
from romancal.multiband_catalog import _multiband_catalog as mb
from romancal.source_catalog._source_catalog import RomanSourceCatalog
from romancal.source_catalog._wcs_utils import pixel_area_map

from analyze import analyze
from phot_base import BANDS, REFDIR, PAD, PARAMS, PILOT, REF, ROOT, SUFFIX, TH, TW, log, tileinfo, getpath, stem


def obsinfo(m, r):
    stem = r["dataset"]
    assert isinstance(m, dm.MosaicModel) and m.data.shape == (5000, 5000)
    assert "dq" not in m and "dq2" not in m
    assert m.meta.filename == stem + "_coadd.asdf"
    assert m.meta.instrument.optical_element.lower() == r["band"]
    assert m.meta.wcsinfo.skycell_name == r["cell"]
    assert m.meta.calibration_software_version == "1.2.0"
    assert abs(float(r["effective_s"]) - m.meta.coadd_info.exposure_time) < 10
    with open(getpath(stem + "_asn.json")) as fp:
        asn = json.load(fp)
    assert asn["code_version"] == "1.2.0" and asn["program"] == "01062"
    assert asn["target"] == m.meta.wcsinfo.skycell_name
    assert len(asn["products"]) == 1 and asn["products"][0]["name"] == stem
    members = [
        m["expname"] for m in asn["products"][0]["members"] if m["exptype"] == "science"
    ]
    assert len(members) in [2,4,6,8] and members == list(m.meta.resample.members)
    assert (
        m.meta.resample.good_bits == "~DO_NOT_USE"
        and m.meta.resample.weight_type == "ivm"
    )
    assert m.meta.resample.pixfrac == 1.0
    assert (
        r["start_utc"] == m.meta.coadd_info.time_first.isot
        and r["end_utc"] == m.meta.coadd_info.time_last.isot
    )
    hdr = m.meta.individual_image_meta
    assert list(hdr.basic["filename"]) == members
    for key in ["dq_init", "photom", "flux", "outlier_detection"]:
        assert all(str(state) == "COMPLETE" for state in hdr.cal_step[key])
    assert all(v.startswith("crds://roman_wfi_photom_") for v in hdr.ref_file["photom"])
    assert [d.upper() for d in hdr.instrument["detector"]] == [f.split("_")[-3].upper() for f in members]
    assert all(
        ast.literal_eval(x)["context"] == "roman_0104.pmap"
        for x in hdr.ref_file["crds"]
    )
    loglines = " ".join(str(x) for x in m.meta.cal_logs)
    assert REF[stem] in loglines and "roman_wfi_apcorr_0019.asdf" in loglines
    with dm.open(str(REFDIR / REF[stem])) as ref:
        assert ref.meta.instrument.optical_element == m.meta.instrument.optical_element
        assert ref.meta.instrument.detector == "WFI02" and ref.meta.pedigree == "MODEL"
    return dict(
        file=m.meta.filename,
        exposure=m.meta.coadd_info.exposure_time,
        contributions=list(map(float, hdr.exposure["effective_exposure_time"])),
        start=m.meta.coadd_info.time_first.isot,
        end=m.meta.coadd_info.time_last.isot,
        psf=REF[stem],
        photom=list(map(str, hdr.ref_file["photom"])),
        detector=list(map(str, hdr.instrument["detector"])),
        photom_fraction=float(
            hdr.photometry["conversion_megajanskys_uncertainty"][0]
            / hdr.photometry["conversion_megajanskys"][0]
        ),
    )


def read_crop(r, x0, y0, nx, ny):
    """Copy data into a fresh in-memory model. No access to data files in write mode."""
    with dm.open(str(getpath(r["dataset"]+"_coadd.asdf"))) as m:
        info = obsinfo(m, r)
        model = dm.MosaicModel()
        model.meta = copy.deepcopy(m.meta)
        model.meta["group_id"] = "EDFS1062-Sep29"
        # Cropped centroids cannot encode the full-skycell flagged_spatial_id.
        # Force documented zero fallback and use local segmentation identities.
        del model.meta.wcsinfo["skycell_name"]
        w = model.meta.wcs
        w.insert_transform("detector", Shift(x0) & Shift(y0), after=True)
        w.bounding_box = ((-0.5, nx - 0.5), (-0.5, ny - 0.5))
        w.pixel_shape = (nx, ny)
        xs, ys = np.meshgrid(np.linspace(0, nx - 1, 5), np.linspace(0, ny - 1, 5))
        coords = np.array(w(xs, ys))
        assert np.max(abs(coords - np.array(m.meta.wcs(xs + x0, ys + y0)))) < 1e-10
        for k in ["data", "err", "weight", "context", "var_rnoise", "var_poisson"]:
            model[k] = np.array(m[k][..., y0 : y0 + ny, x0 : x0 + nx], copy=True)
    ctx = model.context[0]
    assert ctx.max() < (1 << len(info["detector"]))
    good = (
        (ctx != 0)
        & np.isfinite(model.data)
        & np.isfinite(model.weight)
        & (model.weight > 0)
    )
    good &= (
        np.isfinite(model.err)
        & (model.err > 0)
        & np.isfinite(model.var_rnoise)
        & (model.var_rnoise > 0)
    )
    info.update(
        nContext=int((ctx > 0).sum()),
        nGood=int(good.sum()),
        nTwo=int((good & (np.bitwise_count(ctx)==2)).sum()),
        medErrMJysr=float(np.median(model.err[good])),
        medDataMJysr=float(np.median(model.data[good])),
        rnoise=float(np.median(model.var_rnoise[good])),
    )
    model.data[~good] = np.nan
    model.err[~good] = np.nan
    model.var_rnoise[~good] = np.nan
    log("INPUT", info)
    return model, good, coords, info


def reference(m, key):
    if key == "apcorr":
        return str(REFDIR / "roman_wfi_apcorr_0019.asdf")
    if key == "epsf":
        return str(REFDIR / REF[m.meta.filename.removesuffix("_coadd.asdf")])
    raise KeyError(key)


def execute(tile, root=ROOT):
    start = time.monotonic()
    assert ROMANCAL == "1.2.0"
    assert [r["band"] for r in PILOT] == list(BANDS)
    assert (
        len({r["dataset"].split("_")[2] for r in PILOT}) == 6
    )  # would split by pointing
    with dm.open(str(REFDIR / "roman_wfi_apcorr_0019.asdf")) as ap:
        assert (
            ap.meta.pedigree == "SIMULATION" and ap.meta.instrument.detector == "WFI02"
        )
        for b in BANDS:
            ee = getattr(ap.data, b.upper())
            assert (
                np.isfinite(ee.ee_fractions).all() and (np.diff(ee.ee_radii) > 0).all()
            )
    smoke = tile < 0
    out = root / ("smoke" if smoke else f"tile{tile}")
    out.mkdir(exist_ok=True, parents=True)
    nx, ny = (480, 480) if smoke else (TW + 2 * PAD, TH + 2 * PAD)
    cell,ix,iy,x0,y0=tileinfo(2 if smoke else tile)
    if smoke: x0,y0=300,900
    log("BEGIN", tile, x0, y0, nx, ny, PARAMS)
    models = []
    masks = []
    infos = []
    for record in PILOT:
        r = dict(record,cell=cell,dataset=stem(cell,record["band"]))
        model, mask, coords, info = read_crop(r, x0, y0, nx, ny)
        if not models:
            orig = coords
        assert np.max(abs(coords - orig)) < 1e-9
        models.append(model)
        masks.append(mask)
        infos.append(info)
        gc.collect()
    masks = np.array(masks)
    wcs = models[0].meta.wcs
    a = pixel_area_map(wcs, (ny, nx)).to_value(u.sr)
    arcsec = np.sqrt(a) * u.rad.to(u.arcsec)
    xc, yc = (nx - 1) / 2, (ny - 1) / 2
    sky = SkyCoord(
        *wcs(np.array([xc, xc, xc + 1]), np.array([yc, yc + 1, yc])), unit="deg"
    )
    pa = sky[0].position_angle(sky[1:]).to_value(u.deg)
    log("WCS", sky, pa, arcsec.min(), arcsec.max(), a.mean() * 1e15)
    lib = ModelLibrary(models)
    assert len(lib) == 6
    assert [m.meta.instrument.optical_element.lower() for m in models] == list(BANDS)
    step = MultibandCatalogStep(**PARAMS)
    step.get_reference_file = reference
    # Capture, without modifying, the actual detection and matched planes.
    matched = {}
    inspection = {}
    official_match = cg.create_psf_matched_image
    official_segment = mb.make_segmentation_image

    def see_match(model, *args, **kw):
        mm = official_match(model, *args, **kw)
        assert mm.data.unit == u.nJy and mm.err.unit == u.nJy
        assert np.array_equal(mm.err.value, model.err.value, equal_nan=True)
        matched[model.meta.instrument.optical_element.lower()] = mm.data.value.astype(
            "f4"
        )
        return mm

    def see_segment(image, *args, **kw):
        inspection["det"] = np.array(image, dtype="f4")
        inspection["rms"] = np.array(kw["bkg_rms"], dtype="f4")
        return official_segment(image, *args, **kw)

    with (
        patch.object(cg, "create_psf_matched_image", see_match),
        patch.object(mb, "make_segmentation_image", see_segment),
        patch.object(
            RomanSourceCatalog,
            "_get_sfd_map_paths",
            side_effect=OSError("Offline run, no SFD extension"),
        ),
    ):
        cm, sm = step.process(lib)
    cat = cm.source_catalog
    log("OUTPUT", len(cat), cat.colnames, cat.meta.get("ee_fractions"))
    seg = sm.data
    assert len(cat) > 0 and np.array_equal(np.unique(seg)[1:], cat["label"])
    assert np.all(np.asarray(cat["flagged_spatial_id"]) == 0)
    assert set(matched) == set(BANDS[:-1])
    assert cat.meta["psf_match_reference_filter"] == "F184"
    assert not any("_f184m_" in k for k in cat.colnames)
    for b in SUFFIX:
        assert cat[f"aper02_{b}_flux"].unit == u.nJy
        assert cat[f"aper02_{b}_flux_err"].unit == u.nJy
    x = np.array(cat["x_centroid"])
    y = np.array(cat["y_centroid"])
    assert (
        np.nanmax(abs(np.array(wcs(x, y)) - np.array([cat["ra"], cat["dec"]]))) < 1e-7
    )
    cat.write(out / "catalog.ecsv", format="ascii.ecsv", overwrite=True)
    with lib:
        for i, b in enumerate(BANDS):
            m = lib.borrow(i)
            log("PLANE", b, m.data.unit, m.err.unit, m.data.shape, m.data.dtype)
            assert m.meta.instrument.optical_element.lower() == b
            if i == 5:
                matched[b] = m.data.to_value(u.nJy)
            lib.shelve(m, modify=False)
    result = analyze(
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
    )
    result.update(elapsed=time.monotonic() - start,cell=cell,ix=ix,iy=iy)
    (out / "summary.json").write_text(
        json.dumps(result, indent=2, default=lambda t: t.item())
    )
    log("DONE", tile, result["elapsed"])
    return out


if __name__ == "__main__":
    logging.basicConfig(format="%(asctime)s %(message)s", level=logging.INFO)
    parser = argparse.ArgumentParser()
    parser.add_argument("tile", type=int, choices=range(-1,16))
    args = parser.parse_args()
    execute(args.tile)
    import resource
    log("resident set size",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
