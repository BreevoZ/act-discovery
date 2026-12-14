"""Z36. Calibrate the training self term and the optical centering in each realization."""
from pathlib import Path
from time import monotonic
import numpy as np
from . import inverse_pairs as ip,thin_mean as mean
from .compact import signature

k,d,p,a,cell=ip.k,ip.d,ip.p,ip.a,ip.cell
sh,op=k.sh,p.op
G,_,R=sh.SHAPE
I,J=np.triu_indices(R)
STAGE='inverse_mean'


def directions(cat,patch,ids,draw):
    """Local map rows, selected real centers only, and their index in the global survey."""
    rows=cat.patch_rows(patch)
    keys=rows[:,3].astype(int)
    choose=np.isin(keys,ids,assume_unique=True)
    ix=np.flatnonzero(choose)
    np.testing.assert_array_equal(np.sort(keys[ix]),ids)
    s=rows[ix]
    anchors=np.column_stack([s[:,:2],s[:,6:],s[:,5],s[:,4],
                            np.zeros(len(ix)),ix,np.zeros((len(ix),2))])
    return keys,k.cross(rows,anchors,draw[keys])


def accumulate(cat,z,records,saved,draw,norm):
    """At most one full-catalog array of two directions by mask for the other real endpoint."""
    start=monotonic()
    n=len(draw)
    t0=np.zeros((n,2))
    t1=np.zeros((n,2,k.D))
    for i,(old,new) in enumerate(zip(records,saved,strict=True)):
        np.testing.assert_array_equal(old['block'],new['block'])
        t0[old['ids']]+=p.decode(old)[:,0].sum(axis=1)
        # The sky itself is not needed when gathering real-real optical pairs.
        patch=cell.Patch(None,None,0.,np.zeros(z['shape'][i],np.uint8),None,tuple(z['origin'][i]))
        patch.dec0=(patch.origin[0]-cat.h['CRPIX2']+1.)*cell.STEP
        key,part=directions(cat,patch,new['ids'],draw)
        t1[key]+=part
    print('gathered other endpoints',round(monotonic()-start,2),flush=True)
    t0/=norm
    t1/=norm
    target=sum(rec['even'] for rec in saved)
    obtained=.5*np.einsum('nd,njd->dj',draw,t1)
    np.testing.assert_allclose(obtained,target,rtol=2.e-10,atol=2.e-11)
    print('center term, quadratic error',abs(obtained-target).max(),flush=True)
    return t0,t1


def signed_gram(rows,mark,y,h):
    """A signed sum of self Grams. Each source has one unit-count column per ring."""
    inv=np.linalg.pinv(h,hermitian=True,rcond=1.e-12)
    out=np.zeros((G,len(I),k.D))
    raw=np.zeros((G,len(I)))
    idx=np.flatnonzero(I==J)
    for z in range(G):
        q=np.flatnonzero(rows[:,2]==z)
        for start in range(0,len(q),4000):
            at=q[start:start+4000]
            u=y[at]
            diag=-(u@inv@u.transpose(0,2,1))[:,I,J]
            diag[:,idx]+=u[:,:,0]
            raw[z]+=diag.sum(axis=0)
            out[z]+=diag.T@mark[at]
    return raw,out


def centered(rows,j,t0,t1,mark):
    """Sum a source's own contribution to the random-sky mean, using global identities."""
    out=np.zeros((G,R,2,k.D))
    raw=np.zeros((G,R))
    for z in range(G):
        q=np.flatnonzero(rows[:,2]==z)
        for start in range(0,len(q),4000):
            at=q[start:start+4000]
            idx=rows[at,3].astype(int)
            u=k.sources(t0[idx],t1[idx],mark[at])
            raw[z]+=np.einsum('nrh,nh->r',j[at],t0[idx])
            out[z]+=np.einsum('nrh,nhad->rad',j[at],u)
    return raw.ravel(),out.reshape(k.P,2,k.D)


def project(data,i,patch,w):
    cat,draw,t0,t1,base=data.extra
    rows=cat.patch_rows(patch)
    sign=draw[rows[:,3].astype(int)]
    vals=d.k.sky_sum(patch,rows,w.transpose(1,2,0))
    proj=mean.aggregate(rows,vals).T
    e1=d.close(proj,base['proj'][i,:3])
    raw,out=centered(rows,vals[:,:,1:],t0,t1,sign)
    orig=base['cov'][i,:,0].sum(axis=(0,1))@d.FEATURES
    e2=d.close(raw,orig,tol=5.e-12)
    core=mean.m.region(data.inputs[0],patch,data.ref.blocks[i])
    v=mean.planes(patch,core)[:,:,:3]
    plane=d.k.sky_sum(patch,rows,v)
    diag,extra=signed_gram(rows,sign,plane,base['moment'][i,0,:3,:3])
    e3=d.close(diag,base['shot'][i,0][:,I,J],tol=2.e-11)
    return dict(mean=out,shot=extra,checks=np.array([e1,e2,e3]))


def collect(read_only=True):
    ref,records,kept,version=ip.collect()
    original,base=mean.collect()
    np.testing.assert_array_equal(original.blocks,ref.blocks)
    def setup(data):
        d.k.native()
        k.native()
        cat=p.catalog(data)
        sign=k.c.signs(len(cat.rows))
        t0,t1=accumulate(cat,base,records,kept,sign,ref.total[0])
        return cat,sign,t0,t1,base
    stamp=signature(Path(__file__),Path(mean.__file__),Path(mean.m.__file__),version,
               base['proj'],base['moment'],base['shot'],base['origin'],base['shape'])
    out,v=op.collect(STAGE,stamp,setup,project,read_only,cases=('main',))
    np.testing.assert_array_equal(out.blocks,ref.blocks)
    np.testing.assert_allclose(out.value[0],ref.value[0],atol=2.e-12)
    v['raw']=np.stack([q['terms'] for q in kept])
    v['area_checks']=np.stack([q['check'] for q in kept])
    return ref,base,v


def expand(shot,j):
    """Signed diagonal blocks of the repeated-source normal equations."""
    u=np.zeros((len(shot),G,R,R))
    v=shot[:,:,:,j]
    u[:,:,I,J]=v
    u[:,:,J,I]=v
    out=np.zeros((len(shot),G*R,G*R))
    for h in range(G):
        row=slice(h*R,h*R+R)
        out[:,row,row]=u[:,h]
    return out


def correction(v,shot,j,q):
    """Quantities to subtract from the measured half-sample moments."""
    u=v['raw'][:,:,:,:,j].sum(axis=1)-v['mean'][:,:,:,j]
    d0=shot+q*expand(v['shot'],j)
    e=u[:,:,0]+q*u[:,:,1]
    return d0,e


if __name__=='__main__':
    ref,base,z=collect(False)
    print('centering and training',z['checks'].max(axis=0))
