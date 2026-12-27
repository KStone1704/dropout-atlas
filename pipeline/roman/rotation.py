"""Exploratory bright-source rotation test. See protocol-rotation.md."""
from pathlib import Path
import json
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
from phot_base import V2,CELLS,VISITS,BANDS,stem
from geometry import uv,dist,mutual,all_references,metadata,get_context,source_detector,ARCSEC
from catalogs import l4
from repeat import eligible

OUT=Path('results/rotation')
SPEED=np.array([0,1,-1,2,-2])
MODES=['sky','around','reverse','twice','negative_twice']

def anchors(name):
    if name=='pilot':
        d=dict(np.load(V2/'cache/real.npz'))
        rep=dict(np.load('results/pilot_repeat.npz'))
        d['sca']=np.full(len(rep['id']),3)
    else:
        d=dict(np.load('real.npz'))
        rep=dict(np.load('results/perimeter/tracks.npz'))
    assert np.array_equal(d['id'],rep['id'])
    points=uv(d['ra'],d['dec'])
    bright=np.flatnonzero((d['det']>1000)&rep['skyrepeat']&(d['sca']>0))
    index=cKDTree(points[bright]).query(points,k=2)[1]
    anchor=bright[index[np.arange(len(points)),(bright[index[:,0]]==np.arange(len(points))).astype(int)]]
    sep=dist(points,points[anchor])
    companion=np.flatnonzero((sep>=1.3)&(sep<=12))
    target=anchor[companion]
    coords=points[companion]
    center=points[target]
    labels=pd.DataFrame(dict(id=d['id'][companion],anchor=d['id'][target],anchor_sca=d['sca'][target],
        anchor_det=d['det'][target],anchor_compact=d['compact'][target],separation=sep[companion],
        det=d['det'][companion],instrument=rep['instrument'][companion],skyrepeat=rep['skyrepeat'][companion],
        nvalid=d['valid'][companion].sum(1),neighbor=d['nn'][companion],flags=d['flags'][companion]))
    if name=='expansion':
        labels['pilot_id']=d['pilot_id'][companion]
        labels['anchor_family_size']=d['n_child'][target]
        labels['same_parent']=(d['tile'][companion]==d['tile'][target])&(d['pre_label'][companion]==d['pre_label'][target])
    shape=(len(target),3,6,len(MODES))
    return dict(name=name,points=points,companion=companion,target=target,labels=labels,center=center,coords=coords,
        sca=d['sca'][target],nbright=len(bright),separation=np.full(shape,np.inf),coverage=np.zeros(shape,bool),
        shift=np.zeros(shape[:3]),flux=np.full(shape,np.nan),error=np.full(shape,np.nan),anchor_dist=np.full(shape[:3],np.inf))

def compare(state,v,b,planes,field,cat,ref):
    j=VISITS[1:].index(v)
    k=BANDS.index(b)
    xyz=state['points']
    a=state['center']
    sca=state['sca']
    p=state['coords']
    tgt=state['target']
    tree=cKDTree(field)
    # Anchor and stationary matches use the full first-epoch sample for both directions.
    d0,ix0=mutual(xyz,field,tree=tree)
    state['anchor_dist'][:,j,k]=d0[tgt]
    anchor_good=(d0[tgt]<.1)&eligible(a,np.ones(len(a),bool),sca,'sky',planes,CELLS)
    angles=np.array([ref[v,b,d][2]-ref[VISITS[0],b,d][2] for d in sca])
    rot=np.deg2rad(angles)[:,None]
    step=2*ARCSEC*np.arcsin(np.abs(np.sin(rot[:,0]*.5))*np.linalg.norm(np.cross(a,p),axis=1))
    state['shift'][:,j,k]=step
    testable=anchor_good&(step>.2)
    for m,s in enumerate(SPEED):
        if s:
            # A positive position angle runs north to east, opposite to an
            # active right-handed rotation about the outward sky unit vector.
            q=p*np.cos(rot*s)-np.cross(a,p)*np.sin(rot*s)+a*((p*a).sum(1)[:,None]*(1-np.cos(rot*s)))
            if s==1:assert np.max(abs(step-dist(p,q)))<1e-8
            ds,ix=mutual(q,field,tree=tree)
        else:
            q=p
            ds=d0[state['companion']]
            ix=ix0[state['companion']]
        ok=eligible(q,np.ones(len(q),bool),sca,'sky',planes,CELLS)&testable
        # A nearby catalog row at the anchor cannot count as a companion.
        # Its being the nearest one does not invalidate the exposure coverage.
        assert np.all((ix!=ix0[tgt])|(ds>=.15)|~testable)
        state['coverage'][:,j,k,m]=ok
        state['separation'][:,j,k,m]=ds
        state['flux'][:,j,k,m]=np.where(ix>=0,cat.aper02_flux.values[ix],np.nan)
        state['error'][:,j,k,m]=np.where(ix>=0,cat.aper02_flux_err.values[ix],np.nan)

def report(state):
    name=state['name']
    df=state['labels']
    valid=state['coverage']
    data=[]
    def passes(vote):
        return (vote.sum(2)>=2).sum(1)>=2
    access=passes(valid)
    for m,key in enumerate(MODES):df['tested_'+key]=access[:,m]
    for r in [.1,.15]:
        hit=valid&(state['separation']<r)
        vote=passes(hit)
        for m,key in enumerate(MODES):
            df[key+f'_{int(r*100)}']=vote[:,m]
            rows=vote[:,m]
            data.append(dict(sample=name,n_anchor=state['nbright'],radius=r,n_companion=len(df),frame=key,
                tested=access[:,m].sum(),hits=rows.sum(),also_instrument=(rows&df.instrument).sum(),
                also_sky=(rows&df.skyrepeat).sum(),hits_otherwise_unflagged=(rows&~df.instrument&~df.skyrepeat).sum()))
    df.to_csv(OUT/f'{name}.csv',index=False)
    fields=['shift','separation','coverage','flux','error','anchor_dist']
    np.savez_compressed(OUT/f'{name}.npz',id=df.id.values.astype('U'),anchor=df.anchor.values.astype('U'),modes=MODES,
        visit=VISITS[1:],band=BANDS,**{k:state[k] for k in fields})
    return data

def main():
    OUT.mkdir(exist_ok=True)
    groups=[anchors(k) for k in ['pilot','expansion']]
    ref,_=all_references()
    for v in VISITS[1:]:
        for b in BANDS:
            planes={c:source_detector(get_context(stem(c,b,v)),metadata(stem(c,b,v))) for c in CELLS}
            cat,_=l4(v,b,CELLS)
            field=uv(cat.ra_centroid.values,cat.dec_centroid.values)
            for obj in groups:compare(obj,v,b,planes,field,cat,ref)
            print(v,b,flush=True)
    out=pd.DataFrame([r for obj in groups for r in report(obj)])
    out.to_csv(OUT/'summary.csv',index=False)
    print(out.to_string(index=False))
if __name__=='__main__':main()
