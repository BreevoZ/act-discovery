"""Z35. Self Gram terms and exact joint propagation through the random-sky mean."""
from pathlib import Path
import numpy as np
from . import thin_pairs as p,member_projection as m,member_mark_projection as mp
from .compact import signature

k,op,sh=p.k,p.op,p.sh
CASES=p.CASES
N=len(CASES)
F=len(m.FIELDS)
G,P,R=sh.SHAPE
PAD=32
NAME='thin_mean'


def planes(patch,core):
    """Pixel weights times each plane column, for both training masks."""
    ny,nx=patch.flag.shape
    y=np.arange(ny)
    x=np.arange(nx)
    area=np.cos(patch.dec0+y*k.cell.STEP)*k.cell.STEP**2
    b=np.ones((ny,nx,3))
    b[:,:,1]=(x-(nx-1)*.5)/nx
    b[:,:,2]=(y[:,None]-(ny-1)*.5)/ny
    use=np.stack([core&(patch.flag>0),core&(patch.flag==1)],axis=2)
    return (b[:,:,None,:]*use[:,:,:,None]*area[:,None,None,None]).reshape(ny,nx,-1)


def aggregate(rows,v):
    """Sum by redshift, first at unit weight and then at the published weight."""
    if v.shape[:2]!=(len(rows),R):
        raise ValueError('source projection order')
    y=np.empty((G,P,R)+v.shape[2:])
    for z in range(G):
        j=np.flatnonzero(rows[:,2]==z)
        values=v[j]
        y[z,0]=values.sum(axis=0)
        y[z,1]=np.tensordot(rows[j,4],values,axes=1)
    return y.reshape((sh.NCOL,)+v.shape[2:])


def self_gram(rows,integrals,h):
    """Single-source angular shells are disjoint before projection off the plane."""
    if integrals.shape!=(len(rows),R,3) or h.shape!=(3,3):
        raise ValueError('plane shape')
    matrix=np.zeros((G,P*R,P*R))
    inverse=np.linalg.pinv(h,rcond=1.e-12,hermitian=True)
    for z in range(G):
        j=np.flatnonzero(rows[:,2]==z)
        y=integrals[j]
        w=rows[j,4]
        # A ring contributes its weighted area to its own diagonal only.
        for a in range(P):
            for b in range(P):
                val=(w**(a+b))@y[:,:,0]
                matrix[z,a*R:(a+1)*R,b*R:(b+1)*R]=np.diag(val)
        maps=np.concatenate([y,w[:,None,None]*y],axis=1)
        def reshape(v):
            return v.transpose(0,2,1).reshape(-1,P*R)
        base=reshape(maps)
        matrix[z]-=base.T@reshape(maps@inverse)
    matrix=.5*(matrix+matrix.swapaxes(1,2))
    if np.linalg.eigvalsh(matrix).min() < -1.e-10:
        raise ArithmeticError('indefinite self Gram')
    return matrix


def global_gram(d):
    if d.shape[-3:]!=(G,P*R,P*R):
        raise ValueError('profile block structure')
    mat=np.zeros(d.shape[:-3]+(sh.NCOL,sh.NCOL))
    for z in range(G):
        q=slice(z*P*R,(z+1)*P*R)
        mat[...,q,q]=d[...,z,:,:]
    return mat


def match(source,record):
    """Location of every contributing source from the optical area on this sky patch."""
    idx=source[record['ids']]
    q=np.flatnonzero(idx>=0)
    return q,idx[q]


def interactions(rows,pixels,records,total,universe):
    """For every source j contract its optical derivative with its own sky-mean projection."""
    order=np.full(universe,-1,np.int32)
    order[rows[:,3].astype(int)]=np.arange(len(rows),dtype=np.int32)
    n=0
    which=np.full(PAD,-1,dtype=np.int16)
    out=np.zeros((PAD,N,2,sh.NCOL))
    for h,rec in enumerate(records):
        item,row=match(order,rec)
        if not len(item):
            continue
        if n==PAD:
            raise ArithmeticError('too many overlapping areas')
        optical=p.decode({key:rec[key][item] for key in ['code','anchor','neighbor']})
        sky=pixels[row]
        dot=np.einsum('ncrq,nkcq->nkcr',optical,sky)
        out[n]=aggregate(rows[row],dot).transpose(1,2,0)/total[:,None,None]
        which[n]=h
        n+=1
    return which,out


def project(data,i,patch,w):
    cat,records,base=data.extra
    rows=cat.patch_rows(patch)
    core=m.region(data.inputs[0],patch,data.ref.blocks[i])
    # Use separate streams for survey operators and detrending moments.
    val=k.sky_sum(patch,rows,w.transpose(1,2,0))
    proj=aggregate(rows,val).T.copy()
    err=abs(proj[:3*len(op.CASES)]-base['proj'][i]).max()
    if err>5.e-10:
        raise ArithmeticError('survey identity')
    sky=val.reshape(len(rows),R,N,3)[...,1:]
    which,cov=interactions(rows,sky,records,data.ref.total,len(cat.rows))
    b=planes(patch,core)
    sample=k.sky_sum(patch,rows,b).reshape(len(rows),R,2,3)
    matrix=[]
    plane_err=[]
    for j in (0,1):
        orig=base['moment'][i,j]
        new=aggregate(rows,sample[:,:,j])
        plane_err.append(abs(new-orig[3:3+sh.NCOL,:3]).max())
        np.testing.assert_allclose(new,orig[3:3+sh.NCOL,:3],atol=5.e-11,rtol=1.e-9)
        matrix.append(self_gram(rows,sample[:,:,j],orig[:3,:3]))
    return dict(which=which,cov=cov,proj=proj,shot=np.stack(matrix),
                support=len(rows),errors=np.array([err,*plane_err]))


def collect(read_only=True):
    ref,records,version=p.stage()
    _,base=m.collect()
    def setup(data):
        k.native()
        return p.catalog(data),records,base
    tag=signature(Path(__file__),Path(m.__file__),version,PAD,base['moment'],base['proj'])
    other,z=op.collect(NAME,tag,setup,project,read_only,cases=CASES)
    np.testing.assert_array_equal(other.blocks,ref.blocks)
    np.testing.assert_array_equal(other.target,ref.target)
    np.testing.assert_array_equal(z['support'],base['support'])
    np.testing.assert_array_equal(z['support'],[row['support'] for row in records])
    if np.any(z['which']>=len(records)) or np.any(z['which']<-1):
        raise ArithmeticError('overlap index')
    if np.any(z['cov'][z['which']==-1]):
        raise ArithmeticError('unused overlap slot')
    _,marked=mp.collect()
    new,old=mp.mapping()
    np.testing.assert_allclose(z['proj']@old,marked['proj']@new,rtol=1.e-9,atol=5.e-10)
    z['raw']=np.stack([r['raw'] for r in records])/ref.total[None,:,None,None]
    z['moment']=base['moment']
    z['pixels']=base['pixels']
    z['pair']=np.stack([r['pair'] for r in records])
    z['audits']=np.stack([np.r_[r['checks'],r['optical_error'],len(r['ids'])] for r in records])
    return ref,z


if __name__=='__main__':
    ref,z=collect(False)
    print('errors',z['errors'].max(axis=0),'overlaps',(z['which']>=0).sum(axis=1).max(),
          'shot trace',np.trace(z['shot'],axis1=-1,axis2=-2).sum(axis=(0,2)),
          'mean contribution',abs(z['cov'].sum(axis=(0,1))).max())
