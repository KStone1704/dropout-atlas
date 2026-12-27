"""Fetch only the selected visit/dither family in the four 1062 cells.
Reuse local V2 pilot ASDF/Parquet inputs. Validate ASDF members against ASNs in measurement."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import time,csv,subprocess,json,sys,os,hashlib,shutil
V2 = Path('../../Dropout_Atlas_v2')
CELLS = ['057m50x36y54','057m50x36y55','057m50x37y55','057m50x37y54']
PILOT = list(csv.DictReader((V2/'raw/pilot.csv').open()))
BANDS = [r['band'] for r in PILOT]
VISITS=['v01001','v01002','v02001','v02002']
PREFIX='https://stpubdata.s3.amazonaws.com/roman/public/1062/'
def stem(cell,band,visit='v01001'):
    return PILOT[BANDS.index(band)]['dataset'].replace(CELLS[-1],cell).replace('v01001',visit)
def perimeter(name):
    return name.startswith('r01062_p_') and name.split('_')[3] not in CELLS
def getpath(name):
    p=V2/'raw'/name
    if p.exists():return p
    if name.endswith('_coadd.asdf') and os.getenv('EDFS_REMEASURE')=='1':
        return Path('cache/remeasure/raw')/name
    root=Path('raw/perimeter') if perimeter(name) else Path('raw')
    root.mkdir(exist_ok=True)
    return root/name
def get(name):
    p=getpath(name)
    url=PREFIX+('L4/' if name.endswith('parquet') else 'L3/')+name
    if not p.exists():
        tmp=p.with_suffix('.partial')
        limit='650000000' if name.endswith('asdf') else '15000000'
        if shutil.disk_usage('.').free < (7<<30):raise RuntimeError('Requires 7 GiB free for staging.')
        result=subprocess.run(['curl','-q','-fSs','--connect-timeout','20','--max-time','600','--retry','3','--max-filesize',limit,'-C','-',url,'-o',str(tmp)])
        if result.returncode:
            print('FAIL',result.returncode,url,flush=True)
            return
        tmp.replace(p)
    with p.open('rb') as f:
        sha=hashlib.file_digest(f,'sha256').hexdigest()
    print(time.ctime(),name,p.stat().st_size,sha[:12],flush=True)
    return [url,str(p),p.stat().st_size,sha]
def fetch(mode,cells):
    visits=VISITS if mode in ('all_asn','l4') else VISITS[:1]
    suffix={'asn':'_asn.json','all_asn':'_asn.json','l4':'_cat.parquet','l3':'_coadd.asdf'}[mode]
    paths=[stem(c,b,v)+suffix for v in visits for c in cells for b in BANDS]
    with ThreadPoolExecutor(3 if mode=='l3' else 5) as pool:
        out=list(pool.map(get,paths))
    with open('results/sources_'+mode+'_'+'_'.join(cells)+'.csv','w') as f:
        csv.writer(f).writerows([['url','path','bytes','sha256']]+[r for r in out if r])
    if mode in ['asn','all_asn']:
        for p in paths:
            if not getpath(p).exists():continue
            a=json.loads(getpath(p).read_text())
            m=a['products'][0]['members']; h=a['skycell_wcs_info']
            print(p,h['x0_projection'],h['y0_projection'],len(m),sorted(set(r['expname'].split('_')[-3] for r in m)))
    print('missing',sum(r is None for r in out))
if __name__=='__main__':
    mode=sys.argv[1]; cells=[CELLS[int(i)] for i in sys.argv[2:]] or CELLS
    fetch(mode,cells)
