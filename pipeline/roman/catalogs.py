"""Read and canonicalize native L4 catalogs. Positions, not labels, establish identity."""
from geometry import *
import pandas as pd
import pyarrow.parquet as pq
from pathlib import Path

def l4(v,b,cells=CELLS):
    sources=[]
    for c in cells:
        name=stem(c,b,v)
        file=getpath(name+'_cat.parquet')
        columns=['label','ra_centroid','dec_centroid','x_centroid','y_centroid','aper02_flux','aper02_flux_err',
                 'aper08_flux','aper08_flux_err','nn_distance','warning_flags']
        cat=pq.read_table(file,columns=columns)
        h=cat.schema.metadata
        assert h[b'roman.meta.calibration_software_version']==b'1.2.0'
        assert h[b'roman.meta.wcsinfo.skycell_name'].decode()==c
        assert h[b'roman.meta.filename'].decode()==file.name
        assert h[b'roman.meta.instrument.optical_element'].decode()==b.upper()
        assert h[b'roman.meta.coadd_info.time_first'].startswith(b'2026-09-29' if v.startswith('v01') else b'2026-10-11')
        for k,unit in [('ra_centroid','deg'),('dec_centroid','deg'),('aper02_flux','nJy'),('aper02_flux_err','nJy')]:
            assert ('name: '+k+', unit: '+unit+',').encode() in h[b'table_meta_yaml']
        t=cat.to_pandas()
        assert t.label.is_unique
        t['cell']=c
        local=t[['x_centroid','y_centroid']].to_numpy()
        xy=local+cell_shift(c)
        t['X'],t['Y']=xy.T
        assert np.isfinite(xy).all()
        err=dist(uv(t.ra_centroid.values,t.dec_centroid.values),xy2sky(xy))
        assert np.max(err)<.001,(name,err.max())
        t['residual']=err
        t['own']=((local>=99.5)&(local<4899.5)).all(1)
        sources.append(t)
    cat=pd.concat(sources,ignore_index=True)
    own=cat[cat.own].reset_index(drop=True)
    # Canonical core ownership may disagree for edge centroids from separate fits.
    # Collapse sub-resolution duplicates cross-cell only, preserving both IDs in a ledger.
    xy=own[['X','Y']].to_numpy(); pairs=cKDTree(xy).query_pairs(.1/.05497,output_type='ndarray')
    drop=set()
    for i,j in pairs:
        if own.cell[i]==own.cell[j]:continue
        excess=np.abs(own.loc[[i,j],['x_centroid','y_centroid']].to_numpy()-2499.5).max(1)
        drop.add([i,j][int(np.argmax(excess))])
    summary=dict(visit=v,band=b,total=len(cat),central=len(own),seam_duplicate=len(drop),max_arcsec=cat.residual.max())
    return own.drop(index=list(drop)).reset_index(drop=True),summary

def validation(real,result,cells=CELLS):
    """Flux agreement at fixed shared positions and detector-specific repeat ratios."""
    xyz=uv(real['ra'],real['dec'])
    sca=real['sca']
    def pairs(r,t):
        d,i=mutual(r,t)
        other=cKDTree(t).query(r,k=2)[0][:,1]*ARCSEC
        rev=cKDTree(r).query(t,k=2)[0][:,1]*ARCSEC
        return (d<.15)&(other>.30)&(rev[i]>.30),i
    checks=[]
    for j,b in enumerate(BANDS):
        c,s=l4(VISITS[0],b,cells)
        cxyz=uv(c.ra_centroid.values,c.dec_centroid.values)
        pair,i=pairs(xyz,cxyz)
        t=c.iloc[i].reset_index(drop=True)
        good=pair & real['valid'][:,j] & (real['nn']>1.2) & (real['aperture_mask']==0)
        good &= (t.nn_distance.values>1.2)&(t.warning_flags.values==0)&(t.aper02_flux.values>20*t.aper02_flux_err.values)&(t.aper02_flux_err.values>0)
        def flux_ratio(flux):
            return np.divide(flux,t.aper02_flux.values,out=np.full(len(t),np.nan),where=good)
        native=flux_ratio(real['native'][:,j])
        matched=flux_ratio(real['raw_matched'][:,j])
        second,ss=l4(VISITS[2],b,cells)
        ok,k=pairs(xyz,uv(second.ra_centroid.values,second.dec_centroid.values))
        y=second.iloc[k].reset_index(drop=True)
        again=good & ok & (y.nn_distance.values>1.2)&(y.warning_flags.values==0)&(y.aper02_flux.values>20*y.aper02_flux_err.values)&(y.aper02_flux_err.values>0)
        for d in [0,*np.unique(sca[sca>0])]:
            sub=(sca==d) if d else np.ones(len(sca),bool)
            g=good&sub
            a=again&sub
            checks.append(dict(sca=int(d) if d else 'all',band=b,n=g.sum(),
             native_over_l4=np.median(native[g]) if g.any() else None,
             matched_over_l4=np.median(matched[g]) if g.any() else None,
             repeated=a.sum(),oct_sep_02=np.median(y.aper02_flux.values[a]/t.aper02_flux.values[a]) if a.any() else None,
             oct_sep_08=np.median(y.aper08_flux.values[a]/t.aper08_flux.values[a]) if a.any() else None,
             L4_full=s['total'],L4_canonical=len(c),max_wcs_arcsec=s['max_arcsec']))
    pd.DataFrame(checks).to_csv(result/'native.csv',index=False)

def pilot_links(r,result):
    old=np.load('../../Dropout_Atlas_v2/cache/real.npz')
    now=uv(r['ra'],r['dec'])
    ref=uv(old['ra'],old['dec'])
    sep,i=mutual(ref,now)
    pair=sep<.10
    linked=np.full(len(r['id']),'',dtype='U12')
    linked[i[pair]]=old['id'][pair]
    r['pilot_id']=linked
    agreement=((old['valid']==r['valid'][i]).all(1))&pair
    table=pd.DataFrame({'pilot_id':old['id'],'expansion_id':np.where(pair,r['id'][i],''),
        'matched_arcsec':np.where(pair,sep,np.nan),'same_valid_mask':agreement})
    table.to_csv(result/'pilot_crosswalk.csv',index=False)
    return dict(pilot=len(ref),matched=int(pair.sum()),same_mask=int(agreement.sum()),
       median_arcsec=np.median(sep[pair]) if pair.any() else None)
