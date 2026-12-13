"""Z34. Signed projections for completeness, observing depth and spectroscopic marks."""
from pathlib import Path
import numpy as np
from . import member_projection as m,member_marks as mk
from .compact import signature
from .geometry import ARCMIN

sh=mk.sh
op=m.op
NAME='member_mark_projection'
EDGES=np.array([.8,1.6,3.7,8.,18.])
HEIGHT=24
LABELS=mk.LABELS
NZ=len(sh.ZEDGES)-1
UNIT=NZ*len(sh.RADII)
PER=NZ*len(EDGES)
COLS=UNIT+PER*len(LABELS)
PLANE=m.NPLANE
DIM=COLS+PLANE+len(m.FIELDS)
I,J=np.triu_indices(DIM)


def span(key):
    begin=UNIT+LABELS.index(key)*PER
    return slice(begin,begin+PER)


class Catalog(sh.Sources):
    """Use the same source selection for all families, including sources outside the patch."""
    def __init__(self,h,tab,marks):
        super().__init__(h,tab)
        if (marks.shape!=(len(tab),len(LABELS)) or not np.isfinite(marks).all()
             or len(LABELS)%4 or EDGES[-1]>self.rad[-1]):
            raise ValueError('mark array or geometry')
        self.marks=marks
        # Pass a temporary index column through the inherited patch selector.
        self.rows[:,3]=np.arange(len(tab))

    def layers(self,patch):
        base=super().select(patch)
        r=base.rows
        ids=r[:,3].astype(int)
        selected=self.marks[ids]
        np.testing.assert_allclose(1.+selected[:,:4].sum(axis=1),r[:,4],atol=1.e-12,rtol=1.e-12)
        shape=base.shape
        coords=r[:,:3]
        layers=[sh.Layer.make(np.c_[coords,np.ones(len(r))],sh.RADII,NZ,shape,base.dec0)]
        for j in range(0,len(LABELS),4):
            v=np.column_stack([coords,selected[:,j:j+4]])
            layers.append(sh.Layer.make(v,EDGES,NZ,shape,base.dec0))
        return layers

    def brute(self,patch,x,y):
        """Spherical direct sum of marked annuli in the independent full-catalog tree."""
        y0,x0=patch.origin
        lat=(y0+np.asarray(y)+1.-self.h['CRPIX2'])*self.h['CDELT2']
        ra=(x0+np.asarray(x)+1.-self.h['CRPIX1'])*self.h['CDELT1']
        u=mk.c.points(ra,lat)
        near=self.tree.query_ball_point(u,2.*np.sin(.5*EDGES[-1]*ARCMIN)+1.e-10,
                                        return_sorted=True)
        pix=np.repeat(np.arange(len(u)),list(map(len,near)))
        gal=np.concatenate(near).astype(int)
        v=self.vector[gal]
        angle=np.arctan2(np.linalg.norm(np.cross(u[pix],v),axis=1),
                    np.einsum('ij,ij->i',u[pix],v))
        z=self.rows[gal,2].astype(int)
        ring=np.searchsorted(EDGES*ARCMIN,angle,side='right')
        ok=ring<len(EDGES)
        out=np.zeros((len(u),NZ,len(EDGES),len(LABELS)))
        np.add.at(out,(pix[ok],z[ok],ring[ok]),self.marks[gal[ok]])
        return out.transpose(0,3,1,2).reshape(len(u),-1)


def band(layers,start,h):
    nx=layers[0].shape[1]
    v=np.empty((h,nx,COLS))
    v[:,:,:UNIT]=layers[0].band(start,h)
    for j,layer in enumerate(layers[1:]):
        b=UNIT+j*4*PER
        w=layer.band(start,h).reshape(h,nx,NZ,4,len(EDGES))
        v[:,:,b:b+4*PER].reshape(h,nx,4,NZ,len(EDGES))[...]=w.swapaxes(2,3)
    return v


def prepare(data):
    sh.native()
    tab,marks=mk.checked()
    return Catalog(data.inputs[0],tab,marks)


def project(data,k,patch,w):
    cat=data.extra
    layers=cat.layers(patch)
    ans=m.blank(COLS,len(w))
    ans['support']=len(layers[0].rows)
    ny,nx=patch.flag.shape
    block=data.ref.blocks[k]
    core=m.region(data.inputs[0],patch,block)
    rng=np.random.default_rng([848923,int(block)])
    draw=[]
    for j in range(0,ny,HEIGHT):
        h=min(ny-j,HEIGHT)
        v=band(layers,j,h)
        occ=v[:,:,span('N')].sum(axis=2)
        ix=np.unravel_index(occ.argmax(),occ.shape)
        row=np.array([0,h-1,ix[0],rng.integers(h)])
        col=np.array([0,nx-1,ix[1],rng.integers(nx)])
        draw.append((col,row+j,v[row,col,UNIT:],occ.max()))
        sl=slice(j,j+h)
        y=np.arange(j,j+h)
        area=np.cos(patch.dec0+y*m.cell.STEP)*m.cell.STEP**2
        plane=np.ones((h,nx,3))
        plane[:,:,1]=(np.arange(nx)-(nx-1)*.5)/nx
        plane[:,:,2]=(y[:,None]-(ny-1)*.5)/ny
        m.add(ans,v,w[:,sl],plane,patch.values[sl],np.broadcast_to(area[:,None],(h,nx)),
              patch.flag[sl],core[sl])
        del v
    x,y,marked=(np.concatenate([row[j] for row in draw]) for j in range(3))
    truth=cat.brute(patch,x,y)
    np.testing.assert_allclose(marked,truth,rtol=1.e-10,atol=3.e-9)
    for name in ['N','F','H','binary']:
        take=np.arange(COLS)[span(name)]-UNIT
        np.testing.assert_array_equal(marked[:,take],truth[:,take])
    target=op.forward(data.ref,k).reshape(-1,5)
    np.testing.assert_allclose(ans['mapped'],target,atol=5.e-9,rtol=0.)
    q=ans.pop('moment')
    ans['triangle']=q[:,I,J]
    ans['checks'][:]=[len(truth),abs(marked-truth).max(),max(d[3] for d in draw),
                  abs(ans['mapped']-target).max(),abs(truth).max()]
    return ans

CASES=op.CASES+('deep',)


def expand(z,mask):
    q=z['triangle'][:,int(mask)]
    a=np.empty((len(q),DIM,DIM))
    a[:,I,J]=q
    a[:,J,I]=q
    return a


def mapping():
    """Exact common designs. 44 unit columns plus 20 shorter weighted annuli."""
    n=UNIT+PER
    new=np.zeros((COLS,n))
    old=np.zeros((sh.NCOL,n))
    new[:UNIT,:UNIT]=np.eye(UNIT)
    index=np.arange(sh.NCOL).reshape(sh.SHAPE)
    old[index[:,0].ravel(),:UNIT]=np.eye(UNIT)
    r=np.searchsorted(EDGES,sh.RADII)
    use=r<len(EDGES)
    shell=np.zeros((len(sh.RADII),len(EDGES)))
    shell[np.flatnonzero(use),r[use]]=1.
    merged=np.kron(np.eye(NZ),shell)
    old[index[:,1].ravel(),UNIT:]=merged
    new[:UNIT,UNIT:]=merged
    for name in mk.COMPONENTS:
        new[span(name),UNIT:]=np.eye(PER)
    return new,old


def include_fields(design):
    d,r=design.shape
    n=PLANE+len(m.FIELDS)
    out=np.eye(d+n,r+n)
    out[PLANE:]=0.
    out[PLANE:d+PLANE,PLANE:r+PLANE]=design
    out[d+PLANE:,r+PLANE:]=np.eye(len(m.FIELDS))
    return out


def compare(z,ref):
    np.testing.assert_array_equal(z['block'],ref['block'])
    np.testing.assert_array_equal(z['pixels'],ref['pixels'])
    np.testing.assert_array_equal(z['support'],ref['support'])
    a,b=mapping()
    x=z['proj'][:,:ref['proj'].shape[1]]@a
    y=ref['proj']@b
    np.testing.assert_allclose(x,y,rtol=1.e-9,atol=2.e-11)
    err=[abs(x-y).max(axis=(1,2))]
    u,v=include_fields(a),include_fields(b)
    for mask in (0,1):
        p=u.T@expand(z,mask)@u
        q=v.T@ref['moment'][:,mask]@v
        np.testing.assert_allclose(p,q,rtol=1.e-9,atol=1.e-10)
        err.append(abs(p-q).max(axis=(1,2)))
    return np.array(err).T


def collect(read_only=True):
    tag=signature(Path(__file__),Path(m.__file__),mk.stamp(),mk.OUT/'member_marks.csv',
        EDGES,HEIGHT,LABELS,PLANE)
    ref,z=op.collect(NAME,tag,prepare,project,read_only,cases=CASES)
    _,base=m.collect()
    z['agreement']=compare(z,base)
    return ref,z


if __name__=='__main__':
    ref,z=collect(False)
    print('counts',z['pixels'].sum(axis=0),'checks',z['checks'][:,0].sum(),
          'maxima',z['checks'].max(axis=0),'comparison',z['agreement'].max(axis=0))
