"""Expansion uses the validated V2 RomanCAL recipe. One 100 px outer pad per side."""
import json,sys,time,os
from pathlib import Path
import numpy as np
from fetch import V2,BANDS,CELLS,VISITS,PILOT,getpath,stem
import csv
SUFFIX=tuple(b+'m' for b in BANDS[:-1])+('f184',)
REFS={r["band"]:r["epsf"] for r in csv.DictReader((V2 / 'raw/cell.csv').open()) if r["group"]=="v01001" and r["fuller_sample"]=="True"}
REF={stem(c,b):REFS[b] for c in CELLS for b in BANDS}
REFDIR=V2/'raw/phot_refs'
STAGED=os.getenv('EDFS_REMEASURE')=='1'
ROOT=Path('cache/remeasure/tiles' if STAGED else 'cache/tiles')
IMAGES=Path('cache/remeasure/images' if STAGED else 'images')
PAD=100
TW=TH=2400
PARAMS=dict(deblend=True,npixels=9,snr_threshold=5.0,fit_psf=False,psf_match_reference_filter="F184",kernel_fwhms=[3.64],bkg_boxsize=100)
def tileinfo(t):
    ix=t%4; iy=t//4
    cname=f"057m50x{36+ix//2}y{54+iy//2}"
    return cname,ix,iy,TW*(ix%2),TH*(iy%2)
def cell_shift(c):
    return np.array([4800*(int(c[7:9])-36),4800*(int(c[10:12])-54)])-100
def save(path,**kwargs):
    tmp=Path(str(path)+'.tmp')
    with tmp.open('wb') as f: np.savez_compressed(f,**kwargs)
    tmp.replace(path)
def log(*a): print(time.strftime('%H:%M:%S'),*a,flush=True)
