"""Z61. Stream clear DESI random positions into common-sky ACT aperture sums."""
from pathlib import Path
from contextlib import ExitStack
import numpy as np
from astropy.io import fits
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
from . import radio_random_data as b,radio_aperture as g
from .compact import signature

d,p,o,rs=b.d,g.p,b.o,g.rs
SIZE=360000
NVAL=9
CUTS=['all','D','A','joint']
SHIFT=[0,1,5]


def group(sky,deep,second):
    return 4*sky+2*deep.astype(int)+second


def position(name):
    """Use catalog order to split the random sample, then sort for map access."""
    keep,flow=b.collect(name)
    i=np.flatnonzero(keep)
    with fits.open(o.raw(name),memmap=True) as hdul:
        t=hdul[1].data
        ra,dec,w=[t[key][i].astype(float) for key in ['RA','DEC','WEIGHT']]
        depth=t['NTILE'][i].astype(int)
    if np.any(depth<1) or not np.all(w>0.) or not np.isfinite(w+ra+dec).all():
        raise ValueError('survey input')
    cell=rs.sky_blocks(ra,dec)
    labels=group(cell,depth>=3,b.halves(name)[i])
    order=np.argsort(dec,kind='stable')
    return dict(ra=ra[order],dec=dec[order],w=w[order],group=labels[order])


def radio(ra,dec,cat,tree):
    parts=[]
    for j in range(0,len(ra),16384):
        k=slice(j,j+16384)
        i,v,r=p.candidates(ra[k],dec[k],tree,cat)
        idx=np.searchsorted(d.EDGE,r)
        bits=np.zeros(len(ra[k]),np.uint8)
        np.bitwise_or.at(bits,i,(1<<idx).astype(np.uint8))
        parts.append(bits)
    return np.concatenate(parts)


def tally(x,flag,field,wt):
    """Within a key sum a count and the eight ACT values, by cut and weight."""
    allow=[np.ones(len(wt),bool),~flag[0],~flag[1],~(flag[0]|flag[1])]
    raw=np.column_stack([np.ones(len(wt)),field.reshape(len(wt),8)])
    out=np.empty((x.shape[0],2,len(allow),NVAL))
    for j,ok in enumerate(allow):
        out[:,0,j]=x@(raw*ok[:,None])
        out[:,1,j]=x@(raw*(wt*ok)[:,None])
    return out


def design(mask,j):
    disk,ring=p.regions(j)
    return (mask&disk)!=0,(mask&ring)!=0


def compute(tab,cat,tree,masks,maps):
    ra,dec,w=tab['ra'],tab['dec'],tab['w']
    cells,i=np.unique(tab['group'],return_inverse=True)
    field=np.empty((len(ra),4,3,2))
    for start in range(0,len(ra),2048):
        k=slice(start,start+2048)
        field[k]=d.sample(ra[k],dec[k],masks,maps)
    x=csr_matrix((np.ones(len(i)),(i,np.arange(len(i)))),shape=(len(cells),len(i)))
    result=[]
    for slot in SHIFT:
        u,v=(ra,dec) if slot==0 else o.geo.destination(ra,dec,12.,(slot-1)*np.pi/4.)
        bits=radio(u,v,cat,tree)
        for j in (range(3) if slot==0 else [d.MAIN]):
            result.append(tally(x,design(bits,j),field[:,:,j],w))
    totals=np.stack(result,axis=1)
    np.testing.assert_allclose(totals[:,1:,0,0,0],
        np.broadcast_to(totals[:,0:1,0,0,0],totals[:,1:,0,0,0].shape))
    if not np.isfinite(totals).all() or totals[:,0,0,0,0].sum()!=len(ra):
        raise ArithmeticError('incomplete randoms')
    return dict(group=cells,sums=totals)

def chunks(name):
    n=int(b.collect(name)[1][-1])
    for start in range(0,n,SIZE):
        yield start,slice(start,min(n,start+SIZE)),b.BASE/(name+'_'+str(start)+'.npz')


def key(name,start):
    from . import measure
    return signature(Path(__file__),Path(p.__file__),Path(d.im.__file__),Path(measure.__file__),
          Path(p.rp.__file__),Path(d.u.__file__),p.rp.files.FILES['nvss'],
          b.stamp(name),b.path(name),start,SIZE)


def fetch(name,start,path,create=None):
    if not path.exists() and create is None:
        raise ValueError('run radio_random_sums first')
    v=b.pr.cached(path,key(name,start),create)
    if v['sums'].shape!=(len(v['group']),5,2,4,9):
        raise ValueError('shape mismatch')
    return v


def merge(pieces):
    keys=np.concatenate([z['group'] for z in pieces])
    values=np.concatenate([z['sums'] for z in pieces])
    code,idx=np.unique(keys,return_inverse=True)
    result=np.zeros((len(code),)+values.shape[1:])
    np.add.at(result,idx,values)
    return code,result


def combined():
    pieces=[]
    n=0
    for name in b.CAPS:
        for start,k,path in chunks(name):
            z=fetch(name,start,path)
            if z['sums'][:,0,0,0,0].sum()!=k.stop-k.start:
                raise ArithmeticError('membership')
            n+=k.stop-k.start
            pieces.append(z)
    code,result=merge(pieces)
    if not (result[:,0,0,0,0].sum()==n and np.all(result[:,:,:,3,0]<=result[:,:,:,1,0]+1.e-6)):
        raise ArithmeticError('combined selection')
    return code,result


def build():
    missing=[name for name in b.CAPS if any(not path.exists() for _,_,path in chunks(name))]
    if not missing:
        return
    b.pr.check_inputs(missing+b.LAYERS+d.MAPS)
    cat=p.raw()
    tree=cKDTree(o.rb.xyz(cat['ra'],cat['dec']))
    with ExitStack() as stack:
        masks,maps=d.im.images(stack)
        for name in missing:
            t=position(name)
            for start,k,path in chunks(name):
                def create():
                    return compute({label:v[k] for label,v in t.items()},cat,tree,masks,maps)
                z=fetch(name,start,path,create)
                print(name,k.stop,len(t['ra']),len(z['group']),path.stat().st_size,flush=True)
            del t


def run():
    build()
    groups,f=combined()
    rows=[]
    for j,radius in enumerate([*d.RADII,d.RADII[1],d.RADII[1]]):
        v=f[:,j,0].sum(axis=0)
        for k,label in enumerate(CUTS):
            x=v[k,1:].reshape(4,2)
            rows.append(dict(radius=radius,offset=[0,0,0,1,5][j],cut=label,groups=len(groups),
                   positions=int(v[k,0]),**dict(zip(d.MAPS,(x[:,0]-x[:,1])/v[k,0]))))
    b.write('positions',rows)
    print(rows[4:8],flush=True)


if __name__=='__main__':
    run()
