"""Later visits only. No new detection area. Follow detector predictions beyond the RRN cells."""
from geometry import *
from context import retrieve
from fetch import get
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv,sys
import pandas as pd
OUT=Path('results/perimeter')
OUT.mkdir(exist_ok=True)
def plan():
    src=np.load('results/photometry.npz')
    xyz=uv(src['ra'],src['dec'])
    ref,_=all_references()
    records=[]
    for v in VISITS[1:]:
        for b in BANDS:
            pred,valid=projected(xyz,src['sca'],v,b,ref)
            xy=sky2xy(pred[valid])
            idx=np.floor((xy+.5)/4800).astype(int)
            for (x,y),n in zip(*np.unique(idx,axis=0,return_counts=True)):
                if x in [0,1] and y in [0,1]: continue
                assert x in [-1,0,1] and y in [0,1,2]
                c=f'057m50x{36+x}y{54+y}'
                records.append(dict(cell=c,visit=v,band=b,n=n,stem=stem(c,b,v)))
    return pd.DataFrame(records)
def fetch():
    rows=plan()
    rows.to_csv(OUT/'plan.csv',index=False)
    names=rows.stem.tolist()
    assert len(names)<=90 and len(set(names))==len(names)
    print('Follow only',len(names),'products',flush=True)
    def load(name):
        # These are small public ASNs, L4 catalog tables and indexed L3 context blocks.
        asn=get(name+'_asn.json')
        if not asn:return []
        d=json.loads(Path(asn[1]).read_text())
        assert d['program']=='01062' and d['products'][0]['name']==name
        l4=get(name+'_cat.parquet')
        parts=retrieve(name)
        if not l4 or not parts:return [asn]
        return [asn,l4]+parts
    with ThreadPoolExecutor(4) as pool:result=list(pool.map(load,names))
    inputs=[x[:1]+['full']+x[1:] if len(x)==4 else x for r in result for x in r]
    with (OUT/'sources.csv').open('w') as f:csv.writer(f).writerows([['url','byte_range','path','bytes','sha256']]+inputs)
    bad=[n for n,r in zip(names,result) if len(r)!=5]
    print('failed',len(bad),bad)
    assert not bad
if __name__=='__main__':
    if '--fetch' in sys.argv:fetch()
    else:print(plan().groupby(['cell','visit']).agg({'n':['min','max'],'band':'count'}))
