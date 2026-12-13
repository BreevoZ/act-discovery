"""Z33. Survey projections and independent pixel normal equations for linear profiles."""
from pathlib import Path
import numpy as np
from . import member_operator as op,member_shells as shells
from .compact import signature
from .measure import sky_blocks

a=op.a
cell=op.cell
FIELDS=a.FIELDS
NAME='member_projection'
NPLANE=3


def region(h,patch,block):
    """Pixel centers in exactly one central training area even when apertures overlap."""
    ny,nx=patch.flag.shape
    y0,x0=patch.origin
    x=(np.arange(nx)+x0)%h['NAXIS1']
    y=np.arange(ny)+y0
    ra=((x+1.-h['CRPIX1'])*h['CDELT1'])%360.
    dec=(y+1.-h['CRPIX2'])*h['CDELT2']
    return sky_blocks(ra[None,:],dec[:,None])==block


def blank(channels,signals):
    p=NPLANE+channels+len(FIELDS)
    return dict(moment=np.zeros((2,p,p)),pixels=np.zeros(2,int),proj=np.zeros((signals,channels)),
                mapped=np.zeros((signals,len(FIELDS))),checks=np.zeros(5),support=0)


def add(record,template,w,plane,field,area,flag,core):
    """Use all template pixels in the test, only unique central pixels for training."""
    count=template.shape[-1]
    valid=core&(flag>0)
    sky=np.where((flag>0)[:,:,None],field,0.)
    record['proj']+=w.reshape(len(w),-1)@template.reshape(-1,count)
    record['mapped']+=w.reshape(len(w),-1)@sky.reshape(-1,len(FIELDS))
    if not valid.any():
        return
    raw=np.column_stack([plane[valid],template[valid],field[valid]])
    u=raw*np.sqrt(area[valid])[:,None]
    inside=flag[valid]==2
    # Compute the small removed part explicitly instead of revisiting all normal pixels.
    a0=u.T@u
    removed=u[inside]
    record['moment'][0]+=a0
    record['moment'][1]+=a0-removed.T@removed
    record['pixels']+=[len(u),len(u)-len(removed)]


def audit(layer,template,start,rng):
    h,nx,n=template.shape
    val=template.reshape(h,nx,layer.groups,2,layer.edge.shape[1])
    if template.min()<-2.e-9:
        raise ArithmeticError('negative count')
    occ=val[:,:,:,0,:].sum(axis=(2,3))
    ix=np.unravel_index(occ.argmax(),occ.shape)
    row=[0,h-1,ix[0],rng.integers(h)]
    col=[0,nx-1,ix[1],rng.integers(nx)]
    return np.array(col),np.array(row)+start,template[row,col],occ.max()


def project(data,k,patch,w):
    """Process local map stripes. The two training masks share the same columns."""
    catalog=data.extra
    layer=catalog.select(patch)
    if layer.channels!=shells.NCOL:
        raise ArithmeticError('model size')
    ans=blank(layer.channels,len(w))
    ans['support']=len(layer.rows)
    ny,nx=patch.flag.shape
    block=data.ref.blocks[k]
    core=region(data.inputs[0],patch,block)
    rng=np.random.default_rng([41533,int(block)])
    draw=[]
    for j in range(0,ny,shells.HEIGHT):
        h=min(ny-j,shells.HEIGHT)
        v=layer.band(j,h)
        draw.append(audit(layer,v,j,rng))
        t=slice(j,j+h)
        y=np.arange(ny)[t]
        area=np.cos(patch.dec0+y*cell.STEP)*cell.STEP**2
        area=np.broadcast_to(area[:,None],(h,nx))
        plane=np.ones((h,nx,3))
        plane[:,:,1]=(np.arange(nx)-(nx-1)*.5)/nx
        plane[:,:,2]=(y[:,None]-(ny-1)*.5)/ny
        add(ans,v,w[:,t],plane,patch.values[t],area,patch.flag[t],core[t])
    np.testing.assert_allclose(ans['mapped'],op.forward(data.ref,k).reshape(-1,5),
                               atol=5.e-9,rtol=0.)
    x,y,v=(np.concatenate([row[j] for row in draw]) for j in range(3))
    test=catalog.brute(patch,x,y)
    np.testing.assert_allclose(v,test,rtol=1.e-10,atol=3.e-9)
    count=np.arange(shells.NCOL).reshape(shells.SHAPE)[:,0].ravel()
    np.testing.assert_array_equal(v[:,count],test[:,count])
    ans['checks'][:]=[len(v),abs(v-test).max(),max(row[3] for row in draw),
                    abs(ans['mapped']-op.forward(data.ref,k).reshape(-1,5)).max(),test.max()]
    return ans


def prepare(data):
    shells.native()
    cat=a.p.c.sources('lrg')
    if len(cat)!=2138627:
        raise ValueError('unexpected population')
    return shells.Sources(data.inputs[0],cat)


def collect(read_only=True):
    tag=signature(Path(__file__),Path(sky_blocks.__code__.co_filename),shells.stamp(),NPLANE)
    ref,z=op.collect(NAME,tag,prepare,project,read_only)
    if (z['pixels']<0).any() or (z['pixels'][:,1]>z['pixels'][:,0]).any():
        raise ArithmeticError('pixel counts')
    np.testing.assert_allclose(z['moment'],z['moment'].swapaxes(-2,-1),atol=1.e-10)
    np.testing.assert_allclose(z['mapped'],z['direct'].reshape(len(ref.blocks),-1,5),atol=1.e-9)
    return ref,z


if __name__=='__main__':
    ref,z=collect(False)
    print('pixels',z['pixels'].sum(axis=0),'audits',z['checks'].sum(axis=0)[0],
          'maxima',z['checks'].max(axis=0))
