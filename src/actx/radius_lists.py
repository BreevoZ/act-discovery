"""Z28. Recomputed optical scales and their matched, common-support controls."""
import numpy as np
from scipy.linalg import lstsq
from . import cylinder_bands as b,cylinder_scales as cs,radius_cells as cell
from .radius_alignment import RADII,BINS

c,m,d,cx=b.c,b.m,b.d,b.cx
MODELS=['joint','main','shared','strict']
FLOORS=[.8,.8,.8,.95]


def prepare(tag,h,tab,t):
    parent=c.sources(tag)
    y=[cs.alternate(parent,tab,r,c.L,3.)[0] if r!=c.R else t for r in RADII]
    label=[c.subset(tab,v,minimum=1)[0] for v in y]
    common=np.logical_and.reduce(label)
    if (label[0]&~common).any() or not (
         (y[0][:,0]<=t[:,0]).all() and (y[2][:,0]>=t[:,0]).all()):
        raise ValueError('nested populations')
    for v in y:
        np.testing.assert_array_equal(v[:,6],t[:,6])
    eligible=cell.clearance(h,tab.dec.values,tab.chi.values)&common
    by=tab.groupby('block').indices
    raw={k:(len(idx),common[idx].sum(),eligible[idx].sum()) for k,idx in by.items()}
    selected=tab.loc[eligible].reset_index(drop=True)
    stats=np.stack([v[eligible] for v in y],axis=1)
    shapes=np.stack([c.evaluate(v[eligible]) for v in y],axis=1)
    grid=c.Grid(parent,selected.chi.min(),np.sqrt(1.2)*RADII[-1],c.L)
    return selected,stats,shapes,grid,raw


def optical(tab,t,grid):
    p=c.coords(tab)
    out=np.empty((len(t),3,5))
    for k,radius in enumerate(RADII):
        z=np.zeros((len(t),16))
        rc=b.native()(len(t),len(grid.points),grid.side,1,grid.step,grid.zero,
           radius,c.L,b.INNER,p,grid.points,grid.ptr,z)
        if rc or not np.isfinite(z).all() or (z<0.).any():
            raise ArithmeticError(('optical annuli',rc))
        out[:,k]=np.column_stack([z[:,1:3].sum(axis=1),.5*z[:,3:7].sum(axis=1),
            z[:,7:9].sum(axis=1),z[:,9:11].sum(axis=1),z[:,11:13].sum(axis=1)])
        v=t[:,k]
        count=v[:,0]
        np.testing.assert_array_equal(z[:,0],v[:,6])
        np.testing.assert_array_equal(z[:,1:11].sum(axis=1),count)
        np.testing.assert_array_equal(out[:,k]@np.array([1.,2.,1.,1.,0.]),count)
        np.testing.assert_allclose(z[:,13:],np.c_[count*v[:,1],v[:,3]+count*v[:,1]**2,v[:,8]],
                                   atol=2.e-10,rtol=1.e-11)
    return out


def catalog(tab,tree,z):
    from scipy.spatial import cKDTree
    centers=c.points(tab.ra.values,tab.dec.values)
    pairs=cKDTree(centers).sparse_distance_matrix(tree,np.sqrt(1.2)*RADII[-1]/tab.chi.min(),
                                                  output_type='ndarray')
    i,j=pairs['i'],pairs['j']
    other=(abs(tab.z.values[i]-z[j])>=.03*(1.+tab.z.values[i])).astype(int)
    a2=b.INNER*tab.chi.values[i]**2
    dist2=(pairs['v']*tab.chi.values[i])**2
    fields=np.zeros((len(tab),3,5,2))
    for k,r in enumerate(RADII):
        index=np.searchsorted(BINS,(dist2-a2)/(r*r-a2),side='right')-1
        use=(index>=0)&(index<5)
        np.add.at(fields[:,k],(i[use],index[use],other[use]),1.)
    fields[:,:,1]*=.5
    return fields


def direct(row,source,z=None):
    p=c.coords(row)[0]
    if z is None:
        ref=source[(abs(source[:,3]-p[3])<c.L)&(source[:,4]!=p[4]),:3]
        tests=[np.ones(len(ref),bool)]
    else:
        ref=source
        s=row.z.iloc[0]
        test=abs(z-s)<.03*(1.+s)
        tests=[test,~test]
    angle=np.arctan2(np.linalg.norm(np.cross(p[:3],ref),axis=1),ref@p[:3])
    distance=2.*np.sin(.5*angle)*p[3]
    a=2.*p[3]*np.sin(1.5*c.ARCMIN)
    out=np.zeros((3,5,len(tests)))
    for k,r in enumerate(RADII):
        edges=np.sqrt(a*a+(r*r-a*a)*BINS)
        for j,keep in enumerate(tests):
            out[k,:,j]=np.histogram(distance[keep],edges)[0]
    out[:,1]*=.5
    return out


def basis(tab,t,x,joint):
    v=d.design(tab,t,'core')
    code=np.unique(t[:,[0,6]] if joint else t[:,[0]],axis=0,return_inverse=True)[1].ravel()
    # Core counts and their squares already belong to the joint indicator span.
    z=v[:,:-5]
    extra=v[:,-3:] if joint else v[:,:0]
    return np.column_stack([np.eye(code.max()+1)[code],z,extra,x[:,1:]])


def remove(z,x):
    scale=np.linalg.norm(z,axis=0)
    q=z[:,scale>1.e-10]/scale[scale>1.e-10]
    theta,_,rank,_=lstsq(q,x,cond=1.e-10,lapack_driver='gelsy')
    net=x-q@theta
    if rank==len(x):
        net[:]=0.
    if abs(q.T@net).max()>1.e-7*max(1.,np.linalg.norm(net)):
        raise ArithmeticError('residual projection')
    return net,rank


def residuals(tab,t,x,model):
    """Unscaled residual of U. Columns use identical galaxies, even in small cells."""
    if model not in MODELS:
        raise ValueError('model')
    if model=='shared':
        z=np.column_stack([basis(tab,t[:,j],x[:,j],True) for j in range(3)])
        net,rank=remove(z,x[:,:,0])
        ranks=np.full(3,rank)
    else:
        net=np.empty((len(t),3))
        ranks=np.empty(3,int)
        joint=model!='main'
        for j in range(3):
            y,h=t[:,j],x[:,j]
            try:
                v,_,r=m.projection(tab,y,h,'joint' if joint else 'main')
                net[:,j],ranks[j]=v[:,0],r+2
            except ArithmeticError as exc:
                if 'no remaining rank' not in str(exc):
                    raise
                net[:,j],ranks[j]=remove(basis(tab,y,h,joint),h[:,0])
    for k in range(3):
        np.testing.assert_allclose(net[:,k]@t[:,k,0],0.,atol=2.e-7)
        np.testing.assert_allclose(net[:,k]@net[:,k],net[:,k]@x[:,k,0],
                                   rtol=1.e-9,atol=5.e-8)
    if model!='main':
        np.testing.assert_allclose(net.T@t[:,0,6],0.,atol=2.e-7)
    if model=='shared':
        np.testing.assert_allclose(net.T@t[:,:,0],0.,atol=2.e-7)
    return net,ranks
