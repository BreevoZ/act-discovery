"""Z63. Small signed angular sums for vetoes, count moments and overlap samples."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from . import radio_uniform_geometry as h,measure
from .compact import signature

b,p,d,o=h.b,h.p,h.d,h.o
BATCH=265000
LIMITS=[5,10,15,20,50,100]
CASES=['small','main','large','west','east']+['flux'+str(n) for n in LIMITS]
MOM=['all','N','C2','C3','C4','empty','one','two','thin25','thin50','thin75']
CUTS=['all','D','A','joint']


def design(keys):
    code,j=np.unique(keys,return_inverse=True)
    x=csr_matrix((np.ones(len(j)),(j,np.arange(len(j)))),shape=(len(code),len(j)))
    return code,x


def base(field):
    return np.column_stack([np.ones(len(field)),field.reshape(len(field),-1)])


def sums(x,v,hit):
    before=x@v
    return np.stack([before]+[x@(v*(~k[:,None])) for k in hit.T],axis=1)


def functions(n):
    """Count weights and exact survival probabilities for independent thinning."""
    n=n.astype(float)
    a=n*(n-1.)/2.
    b=a*(n-2.)/3.
    return [np.ones_like(n),n,a,b,b*(n-3.)/4.,n==0.,n==1.,n==2.,
               .75**n,.5**n,.25**n]


def moments(x,field,counts):
    v=base(field[...,0]-field[...,1])
    return np.stack([np.stack([x@(v*u[:,None]) for u in functions(n)],axis=1)
                     for n in counts.T],axis=1)


def paired(x,v,primary,secondary):
    """Four joint states of the veto events. Code 1 is southern-only, 2 northern-only."""
    both=primary.astype(int)+2*secondary.astype(int)
    return np.stack([np.stack([x@(v*(c[:,None]==u)) for u in range(4)],axis=1)
                              for c in both.T],axis=1)


def compute(name,tab,ref,masks,maps):
    ra,dec=tab['ra'],tab['dec']
    keys,x=design(tab['group'])
    field=np.empty((len(ra),4,3,2))
    for start in range(0,len(ra),2048):
        k=slice(start,start+2048)
        field[k]=h.sample(ra[k],dec[k],masks,maps)
    count,flux=h.hits(ra,dec,ref[name])
    cuts=[]
    stats=[]
    for j in range(3):
        num=h.regions(count,j)
        cuts.append(sums(x,base(field[:,:,j]),num>0))
        stats.append(moments(x,field[:,:,j],num))
    v=base(field[:,:,d.MAIN])
    for phi in [0.,np.pi]:
        u,f=o.geo.destination(ra,dec,12.,phi)
        shifted=h.hits(u,f,ref[name])[0]
        cuts.append(sums(x,v,h.regions(shifted,d.MAIN)>0))
    peak=h.regions(flux,d.MAIN,True)
    for lim in LIMITS:
        cuts.append(sums(x,v,peak>=lim))
    common=np.zeros((len(keys),2,3,4,9))
    use=dec>=-39.5
    if name=='south' and use.any():
        cnt,val=h.hits(ra[use],dec[use],ref['north'])
        s=x[:,use]
        common[:,0]=paired(s,v[use],h.regions(count[use],d.MAIN)>0,h.regions(cnt,d.MAIN)>0)
        common[:,1]=paired(s,v[use],peak[use]>=20.,h.regions(val,d.MAIN,True)>=20.)
    return dict(group=keys,cuts=np.stack(cuts,axis=1),moments=np.stack(stats,axis=1),overlap=common)


def chunks(name,half):
    size=b.collect(name,half)['flow'][-1]
    for start in range(0,size,BATCH):
        path=b.BASE/(name+str(half)+'_part'+str(start)+'.npz')
        yield start,slice(start,min(size,start+BATCH)),path


def stamp(name,half,start):
    return signature(Path(__file__),*[Path(t.__file__) for t in [d,h,p,d.im,measure,p.rp]],
              p.rp.files.FILES,b.stamp(name,half),b.path(name,half),start,BATCH)


def fetch(name,half,start,path,create=None):
    if not path.exists() and create is None:
        raise ValueError('run radio_uniform_sums')
    out=b.pr.cached(path,stamp(name,half,start),create)
    n=len(out['group'])
    if (out['cuts'].shape!=(n,len(CASES),4,9) or out['moments'].shape!=(n,3,3,len(MOM),5)
        or out['overlap'].shape!=(n,2,3,4,9) or not all(np.isfinite(v).all() for v in out.values())):
        raise ValueError('regional summary')
    return out


def assemble(name):
    parts=[]
    for half in [0,1]:
        for start,i,path in chunks(name,half):
            v=fetch(name,half,start,path)
            if (v['cuts'][:,0,0,0].sum()!=i.stop-i.start or (v['group']%2!=half).any()):
                raise ArithmeticError('batch membership')
            parts.append(v)
    keys,x=design(np.concatenate([z['group'] for z in parts]))
    out={'group':keys}
    for k in ['cuts','moments','overlap']:
        t=np.concatenate([z[k] for z in parts])
        out[k]=(x@t.reshape(len(t),-1)).reshape((len(keys),)+t.shape[1:])
    n=out['cuts'][:,:,:,0]
    np.testing.assert_equal(n[:,:,0],np.broadcast_to(n[:,:1,0],n[:,:,0].shape))
    if (n[:,:,3]>np.minimum(n[:,:,1],n[:,:,2])).any() or (n[:,:,1:]>n[:,:,:1]).any():
        raise ArithmeticError('nested vetoes')
    for i in range(3):
        np.testing.assert_equal(n[:,i,1:],out['moments'][:,i,:,MOM.index('empty'),0])
    overlap=n[:,0,0]*(keys//2%4==2)
    pop=out['overlap'][...,0].sum(axis=-1)
    np.testing.assert_equal(pop,np.broadcast_to(overlap[:,None,None],pop.shape))
    return out

def build():
    missing=[(name,half) for name in b.AREAS for half in (0,1)
             if any(not path.exists() for _,_,path in chunks(name,half))]
    if not missing:
        return
    b.pr.check_inputs(b.b.LAYERS+d.MAPS)
    ref={name:h.catalog(name) for name in b.AREAS}
    with ExitStack() as stack:
        masks,maps=d.im.images(stack)
        for name,half in missing:
            t=b.position(name,half)
            for start,k,path in chunks(name,half):
                def create():
                    part={j:v[k] for j,v in t.items()}
                    return compute(name,part,ref,masks,maps)
                u=fetch(name,half,start,path,create)
                print(name,half,k.stop,len(t['ra']),len(u['group']),path.stat().st_size,flush=True)
            del t


def run():
    build()
    rows=[]
    for name in b.AREAS:
        z=assemble(name)
        for j,variant in enumerate(CASES):
            counts=z['cuts'][:,j,:,0].sum(axis=0)
            rows.append(dict(area=name,case=variant,groups=len(z['group']),
                    positions=counts[0],D=counts[1],A=counts[2],joint=counts[3]))
    b.write('counts',rows)


if __name__=='__main__':
    run()
