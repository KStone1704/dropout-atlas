"""Merge 16 padded tile catalogs and reclassify detector and sky repeats from native products."""
import argparse,json,hashlib,time
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord
from astropy import units as u
from phot_base import ROOT,BANDS,CELLS,save,tileinfo
from catalogs import pilot_links,validation
from geometry import uv,xy2sky,sky2xy,central,dist,ARCSEC
from repeat import classify

def summarize(d,ts,summary,result):
    depths=[]; tiles=[]
    for t,c in zip(ts,summary,strict=True):
        subset=d['tile']==t
        assert subset.sum()==c['counts']['parent']
        assert np.all(d['cell'][subset]==c['cell'])
        tx=t%4;ty=t//4
        for k,m in enumerate((tx,ty)):
            assert np.all(np.floor((d['xy'][subset,k]+.5)/2400)==m)
        row=dict(cell=c['cell'],tile=t,ix=tx,iy=ty,count=int(subset.sum()),
                 complete=int(d['valid'][subset].all(1).sum()),zero=int((~d['valid'][subset].any(1)).sum()),
                 padded=c['counts']['padded'],scale=c['scale'],pa_y=c['orientation'][0],pa_x=c['orientation'][1],
                 elapsed=c['elapsed'],blanks=c['nblank'])
        for key,[n,a] in c['area'].items():
            row[key+'_pix']=n;row[key+'_arcmin2']=a
        for k,b in enumerate(BANDS):
            depth=np.array(c['local'])[:,k]
            n=np.array(c['quadrantN'])
            for q in range(4):
                depths.append(dict(cell=c['cell'],tile=t,band=b,quadrant=q,blank_n=n[q] if q<len(n) else 0,
                    pooled_sigma=c['mad'][k],blank_median=c['median'][k],reported_sigma=depth[q],
                    nominal5sig_aperture_AB=31.4-2.5*np.log10(5*depth[q]),
                    formal=c['localFormal'][q][k],native_sigma=c['nativeMad'][k]))
        tiles.append(row)
    frame=pd.DataFrame(tiles)
    frame.to_csv(result/'tiles.csv',index=False)
    pd.DataFrame(depths).to_csv(result/'depth.csv',index=False)
    areas=frame.groupby('cell')[[k for k in frame if k.endswith('_arcmin2') or k.endswith('_pix') or k in ['count','complete','zero','padded']]].sum()
    areas.to_csv(result/'areas.csv')
    pix=np.array([[4799.5,4799.5],[4799.5,4800.5],[4800.5,4799.5]])
    x=SkyCoord(xy2sky(pix),representation_type='cartesian')
    scale=x[0].separation(x[1:]).arcsec
    orientation=x[0].position_angle(x[1:]).deg
    return dict(cells=sorted(set(frame.cell)),count=len(d['id']),valid6=int(d['valid'].all(1).sum()),
                zero=int((~d['valid'].any(1)).sum()),scale=float(np.mean(scale)),orientation=orientation.tolist(),
                padded=int(frame.padded.sum()),good_arcmin2=float(frame.good_arcmin2.sum()),guard_arcmin2=float(frame.guard_arcmin2.sum()),
                geometry_arcmin2=float(frame.core_arcmin2.sum()),context_arcmin2=float(frame.context_arcmin2.sum()),
                two_arcmin2=float(frame.two_arcmin2.sum()),negative=int(np.sum(d['valid']&(d['flux']<0))),
                elapsed_tile_seconds=float(frame.elapsed.sum()),valid=d['valid'].sum(0).tolist(),parent_families_ge2=int((d['n_child']>=2).sum()))

def merge(ts,result):
    catalogs=[dict(np.load(ROOT/f'tile{t}/real.npz')) for t in ts]
    summary=[json.loads((ROOT/f'tile{t}/summary.json').read_text()) for t in ts]
    d={k:np.concatenate([tab[k] for tab in catalogs]) for k in catalogs[0]}
    d['xy']=np.column_stack([d['x'],d['y']])
    assert central(d['xy']).all()
    assert np.array_equal(np.isfinite(d['flux'])&np.isfinite(d['err'])&(d['err']>0),d['valid'])
    assert len(set(d['id']))==len(d['id'])
    head=summarize(d,ts,summary,result)
    coords=uv(d['ra'],d['dec'])
    head['max_residual_arcsec']=float(dist(coords,xy2sky(d['xy'])).max())
    assert head['max_residual_arcsec']<.001
    pairs=cKDTree(coords).query_pairs(0.6/ARCSEC,output_type='ndarray')
    L,R=pairs.T
    cross=d['tile'][L]!=d['tile'][R]
    distance=dist(coords[L],coords[R])
    seams=pd.DataFrame(dict(left=d['id'][L],right=d['id'][R],arcsec=distance,cross_tile=cross,
           cross_cell=d['cell'][L]!=d['cell'][R],shared_parent=~cross&(d['pre_label'][L]==d['pre_label'][R])))
    seams.to_csv(result/'nearby_pairs.csv',index=False)
    # A split at the half-pixel ownership boundary can admit two estimates
    # of the same detection when their padded backgrounds move a centroid.
    # Require matching segmentation footprints, then retain the larger core margin.
    duplicates=[]
    keep=np.ones(len(d["id"]),bool)
    for i,j,r in zip(L,R,distance,strict=True):
        if d["tile"][i]==d["tile"][j] or r>=.22:continue
        def pixels(index):
            with np.load(ROOT/f"tile{d['tile'][index]}/segments.npz") as f:
                y,x=np.where(f["seg"]==d["label"][index])
                return set(zip(x+f["x0"],y+f["y0"]))
        left,right=pixels(i),pixels(j)
        iou=len(left&right)/len(left|right)
        assert iou>.5 and keep[i] and keep[j], "Resolve ambiguous seam before fitting"
        center=(d["tile"][[i,j],None]//np.array([1,4])%4)*2400+1199.5
        margin=1200-np.abs(d["xy"][[i,j]]-center).max(1)
        accept,remove=(i,j) if margin[0]>=margin[1] else (j,i)
        keep[remove]=False
        duplicates.append(dict(left=d['id'][i],right=d['id'][j],arcsec=r,iou=iou,left_pixels=len(left),right_pixels=len(right),
                              margin_left=margin[0],margin_right=margin[1],retain=d['id'][accept],remove=d['id'][remove]))
    pd.DataFrame(duplicates).to_csv(result/'duplicates.csv',index=False)
    d={k:v[keep] for k,v in d.items()}
    coords=coords[keep]
    head.update(before_dedup=int(len(keep)),count=int(keep.sum()),valid6=int(d['valid'].all(1).sum()),
                zero=int((~d['valid'].any(1)).sum()),negative=int(np.sum(d['valid']&(d['flux']<0))),
                valid=d['valid'].sum(0).tolist(),parent_families_ge2=int((d['n_child']>=2).sum()))
    areas=pd.read_csv(result/'areas.csv').rename(columns={'count':'pre_dedup_count','complete':'pre_dedup_complete','zero':'pre_dedup_zero'})
    areas['count']=[int((d['cell']==c).sum()) for c in areas.cell]
    areas['complete']=[int(d['valid'][d['cell']==c].all(1).sum()) for c in areas.cell]
    areas['zero']=[int((~d['valid'][d['cell']==c].any(1)).sum()) for c in areas.cell]
    areas.to_csv(result/'areas.csv',index=False)
    head.update(seam_candidates_lt_0p22=int((cross&(distance<.22)).sum()),pairs_lt_0p6=int(len(pairs)),seam_pairs_lt_0p6=int(cross.sum()))
    det=d['detector']
    high=det.max(1)
    conflict=np.any((det!=high[:,None])&(det!=0),1)
    d['sca']=np.where(conflict,0,high)
    head.update(unknown_sca=int((d['sca']==0).sum()),conflicting_sca=int(conflict.sum()))
    bright=d['det']>300
    near=cKDTree(coords[bright]).query(coords,k=2)[0][np.arange(len(coords)),bright.astype(int)]*ARCSEC
    d['bright_dist']=near
    d['flags']=np.array([' · '.join([v for v in [str(s).replace('blend mask 0%','blend mask <0.5%'),
                   f'deblend ×{n}' if n>1 else '', 'bright peak <5″' if a<5 else '',
                   'detector uncertain' if sc==0 else ''] if v]) for s,n,a,sc in zip(d['flags'],d['n_child'],near,d['sca'],strict=True)])
    head['pilot_links']=pilot_links(d,result)
    del d['xy']
    return d,head

def run(ts,result):
    start=time.perf_counter()
    result.mkdir(exist_ok=True,parents=True)
    d,head=merge(ts,result)
    print('Merged',head,flush=True)
    save(result/'photometry.npz',**d)
    head['repeat']=classify(d,result,reference_cells=head['cells'])
    match=np.load(result/'matches.npz')
    shifts=match['shift']
    known=np.isfinite(shifts).any(2)
    d['shift']=np.full(shifts.shape[:2],np.nan)
    d['shift'][known]=np.nanmedian(shifts[known],axis=1)
    out=Path('real.npz') if result==Path('results') and len(ts)==16 else result/'real.npz'
    save(out,**d)
    head['sha256']=hashlib.sha256(out.read_bytes()).hexdigest()
    (result/'summary.json').write_text(json.dumps(head,indent=2,allow_nan=False))
    print('Delivered',out,head['repeat'],flush=True)
    rows={k:d[k] for k in ('id','cell','tile','x','y','ra','dec','sca','pilot_id','n_child','instrument','skyrepeat','tested','skytested')}
    for q in ('ninst','nsky','instrument_available','sky_available','shift'):
        for j,v in enumerate(['v01002','v02001','v02002']):rows[q+'_'+v]=d[q][:,j]
    rows['valid']=d['valid'].sum(1)
    flags=pd.DataFrame(rows)
    flags.to_csv(result/'identity.csv',index=False)
    groups=flags.groupby('cell')[['instrument','skyrepeat','tested','skytested']].sum()
    groups['count']=flags.groupby('cell').size()
    groups.to_csv(result/'cell_identity.csv')
    validation(d,result)
    print('Finished',time.perf_counter()-start,flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--partial',action='store_true')
    ap.add_argument('--replay',action='store_true')
    args=ap.parse_args()
    tiles=range(16) if not args.partial else [i for i in range(16) if (ROOT/f'tile{i}/summary.json').exists()]
    run(tiles,Path('cache/test') if args.partial else Path('cache/replay') if args.replay else Path('results'))
