"""Repeat evidence from independent six-filter L4 catalogs at sky and detector coordinates."""
from geometry import *
from catalogs import l4
from phot_base import save
import pandas as pd

def eligible(points,valid,det,mode,planes,cells):
    covered=np.zeros(len(valid),bool)
    F=np.flatnonzero(valid)
    xy=sky2xy(points[F])
    good=central(xy) if all(c in CELLS for c in cells) else np.ones(len(xy),bool)
    F=F[good]
    pix=np.floor(xy[good]+.5).astype(int)
    for c in cells:
        local=pix-cell_shift(c)
        inside=((local>=100)&(local<4900)).all(1)
        rows=F[inside]
        if not len(rows):continue
        x,y=local[inside].T
        src=planes[c][y,x]
        if mode=='sky':covered[rows]=src>0
        else:covered[rows]=(src==det[rows])&(src>0)&(src<255)
    return covered

def classify(real,result,cells=CELLS,reference_cells=CELLS,added=None):
    selected=cells
    added=added or {}
    all_cells=CELLS+sorted(set().union(*added.values()))
    names=['instrument','sky','reverse','f062','v3','offset_-0.2','offset_0.2']
    xyz=uv(real['ra'],real['dec'])
    sca=real['sca']
    ref,att=all_references(reference_cells)
    pd.DataFrame(att).to_csv(result/'attitudes.csv',index=False)
    p=(len(xyz),3,6,len(names))
    separation=np.full(p,np.inf)
    coverage=np.zeros(p,bool)
    labels=np.full(p[:3]+(2,),-1,dtype='i4')
    native_cell=np.full_like(labels,-1,dtype='i1')
    flux=np.full_like(labels,np.nan,dtype='f8')
    error=np.full_like(flux,np.nan)
    warning=np.full_like(labels,-1,dtype='i4')
    shifts=np.full(p[:3],np.nan)
    summaries=[]
    for j,v in enumerate(VISITS[1:]):
        for k,b in enumerate(BANDS):
            cells=selected+added.get(v,[])
            cat,summary=l4(v,b,cells)
            native=uv(cat.ra_centroid.values,cat.dec_centroid.values)
            tree=cKDTree(native)
            flags=cat.warning_flags.values
            cell=np.array([all_cells.index(c) for c in cat.cell],dtype='i1')
            planes={}
            for c in cells:
                name=stem(c,b,v)
                planes[c]=source_detector(get_context(name),metadata(name))
                assert not np.any(planes[c]==255)
            for m,mode in enumerate(names):
                points,valid=projected(xyz,sca,v,b,ref,mode=mode)
                if m==0:shifts[valid,j,k]=dist(points[valid],xyz[valid])
                d,idx=mutual(points,native,valid,tree)
                separation[:,j,k,m]=d
                coverage[:,j,k,m]=eligible(points,valid,sca,mode,planes,cells)
                if m<2:
                    matched=idx>=0
                    labels[matched,j,k,m]=cat.label.values[idx[matched]]
                    native_cell[matched,j,k,m]=cell[idx[matched]]
                    flux[matched,j,k,m]=cat.aper02_flux.values[idx[matched]]
                    error[matched,j,k,m]=cat.aper02_flux_err.values[idx[matched]]
                    warning[matched,j,k,m]=flags[idx[matched]]
                    summary[mode+'_mutual_lt_0.1']=int((d<.1).sum())
                    summary[mode+'_covered']=int(coverage[:,j,k,m].sum())
                    summary[mode+'_match_without_center']=int(((d<.1)&~coverage[:,j,k,m]).sum())
            summaries.append(summary)
            print(v,b,summary,flush=True)
    pd.DataFrame(summaries).to_csv(result/'later.csv',index=False)
    save(result/'matches.npz',id=real['id'],visit=VISITS[1:],bands=BANDS,modes=names,separation=separation,
         coverage=coverage,cells=all_cells,shift=shifts,label=labels,native_cell=native_cell,flux=flux,err=error,warning=warning)
    def test(count):return ((count>=2).sum(1)>=2)
    def count(radius,require_coverage=True):
        return (((separation<radius)&coverage) if require_coverage else (separation<radius)).sum(2,dtype='u1')
    available=coverage.sum(2,dtype='u1')
    measured=count(.1)
    enough=test(available)
    hits=test(measured)
    assert np.all(~hits|enough)
    real.update(instrument=hits[:,0],skyrepeat=hits[:,1],tested=enough[:,0],skytested=enough[:,1],ninst=measured[:,:,0],
              nsky=measured[:,:,1],instrument_available=available[:,:,0],sky_available=available[:,:,1])
    controls=[]
    for cut in [.05,.1,.15,.2]:
        for ctx in [False,True]:
            f=test(count(cut,ctx))
            for detector in [0,*np.unique(sca[sca>0])]:
                sel=(sca==detector) if detector else np.ones(len(f),bool)
                controls.append(dict(radius=cut,require_context=ctx,detector=int(detector) if detector else 'all',
                   n=sel.sum(),sky_and_instrument=(sel&f[:,0]&f[:,1]).sum(),
                   available_instrument=(sel&enough[:,0]).sum(),available_sky=(sel&enough[:,1]).sum(),
                   changed_f062=(sel&(f[:,0]!=f[:,3])).sum(),changed_v3=(sel&(f[:,0]!=f[:,4])).sum(),
                   **{name:(sel&f[:,i]).sum() for i,name in enumerate(names)}))
    pd.DataFrame(controls).to_csv(result/'controls.csv',index=False)
    a=real['instrument'];s=real['skyrepeat']
    both_tested=real['tested']&real['skytested']
    return dict(tested=int(enough[:,0].sum()),skytested=int(enough[:,1].sum()),instrument=int(a.sum()),
        skyrepeat=int(s.sum()),both=int((a&s).sum()),both_tested=int(both_tested.sum()),
        unresolved_both_tested=int((both_tested&~a&~s).sum()),
        without_two_complete_tests_no_hit=int((~both_tested&~a&~s).sum()),
        without_context_filter=test(count(.1,False)).sum(0).tolist(), order=names, controls=hits.sum(0).tolist(),
        shift_arcsec=np.nanpercentile(shifts,[0,10,50,90,100]).tolist())
