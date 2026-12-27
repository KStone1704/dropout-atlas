"""L3 per-pixel exposure coverage and pointing metadata by indexed ASDF byte range.
No HTTP needed when all context records exist. ASDF checksum is over compressed bytes."""
from fetch import perimeter,PREFIX,stem,getpath,BANDS,CELLS,VISITS
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from asdf._compression import Lz4Compressor
import csv,hashlib,json,re,struct,subprocess,sys,time
import numpy as np
root=Path('raw/context');root.mkdir(exist_ok=True)
def hdrstem(name):
    target=Path('raw/perimeter/context') if perimeter(name) else root
    target.mkdir(parents=True,exist_ok=True)
    return target/(name+'.hdr')
def readctx(block):
    magic,size,flags,comp,alloc,compressed,uncompressed,md5=struct.unpack('>4sHI4sQQQ16s',block[:54])
    assert magic==b'\xd3BLK' and size==48 and flags==0 and comp==b'lz4\0'
    assert alloc+54==len(block) and compressed<=alloc and uncompressed==100_000_000
    data=block[54:54+compressed]
    assert md5==hashlib.md5(data,usedforsecurity=False).digest()
    out=np.empty(uncompressed,np.uint8)
    assert Lz4Compressor().decompress([data],out)==len(out)
    return out.view('<u4').reshape(5000,5000)
def request(name,span):
    url=PREFIX+'L3/'+name+'_coadd.asdf'
    local=getpath(name+'_coadd.asdf')
    if local.exists():
        x,y=span.split('-')
        with local.open('rb') as f:
            if x:
                f.seek(int(x))
                return f.read(int(y)-int(x)+1)
            f.seek(-int(y),2);return f.read()
    got=subprocess.check_output(['curl','-q','-fsS','--max-filesize','16000000','--max-time','45','--retry','2','--connect-timeout','15','-r',span,url])
    if span.startswith('-'): assert len(got)==int(span[1:])
    else:
        x,y=map(int,span.split('-'))
        assert len(got)==y+1-x
    return got
def retrieve(name):
    h=hdrstem(name); bi=h.with_suffix('.index'); bc=h.with_suffix('.context')
    try:
        if not h.exists():
            head=request(name,'0-327679')
            assert head.startswith(b'#ASDF') and b'\n...\n' in head
            head=head[:head.index(b'\n...\n')+5]
            h.write_bytes(head)
        header=h.read_bytes()
        assert re.search(rb'\n  context: !core/ndarray-1.1.0\s+source: 2\s+datatype: uint32\s+byteorder: little\s+shape: \[1, 5000, 5000\]',header)
        assert (name+'_coadd.asdf').encode() in header
        if not bi.exists():
            tail=request(name,'-512')
            index=tail[tail.index(b'#ASDF BLOCK INDEX'):]
            bi.write_bytes(index)
        index=bi.read_bytes()
        offsets=[int(x) for x in re.findall(b'\n- ([0-9]+)',index)]
        assert len(offsets)==6 and offsets[0]==len(header)
        a,b=offsets[2:4];assert a<b<a+16000000
        if not bc.exists():
            block=request(name,f'{a}-{b-1}')
            ctx=readctx(block)
            bc.write_bytes(block)
        else:
            ctx=readctx(bc.read_bytes())
        assert ctx.max()<256
        print(name,len(header),b-a,int(np.count_nonzero(ctx)),flush=True)
        return [[PREFIX+'L3/'+name+'_coadd.asdf',s,str(p),p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest()] for p,s in [(h,'0-'+str(len(header)-1)),(bi,'-'+str(len(index))),(bc,f'{a}-{b-1}')]]
    except Exception as e:
        print('FAIL',name,repr(e),flush=True)
        return []
def get_context(name):
    return readctx(hdrstem(name).with_suffix('.context').read_bytes())
if __name__=='__main__':
    visits = VISITS[1:] if sys.argv[1]=='later' else VISITS[:1]
    names=[stem(c,b,v) for v in visits for c in CELLS for b in BANDS]
    if sys.argv[1]=='test':
        import roman_datamodels.datamodels as dm
        t=names[-6]
        assert retrieve(t)
        with dm.open(str(getpath(t+'_coadd.asdf'))) as m:
            assert np.array_equal(m.context[0],get_context(t))
        print('Local context decoder verified against official reader.')
    else:
        with ThreadPoolExecutor(4) as pool: out=list(pool.map(retrieve,names))
        with open('results/context_'+sys.argv[1]+'.csv','w') as f:
            csv.writer(f).writerows([['url','bytes','path','size','sha256']]+[q for r in out for q in r])
        assert all(out)
