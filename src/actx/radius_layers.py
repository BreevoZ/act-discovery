"""Z29. Exact allocation of dispersion on nested projected-area intervals."""
import numpy as np
from . import radius_lists as r
from .slice_shape import moments

RADII=r.RADII
TERMS=['P','L8','L12','L16']
HIGH=np.tri(3,dtype=bool)


def widths(chi):
    """Available squared projected intervals above the angular hole."""
    a2=r.b.INNER*np.asarray(chi,float)**2
    ext=RADII**2-a2[:,None]
    if np.any(ext<=0.) or not np.isfinite(ext).all():
        raise ValueError('no annulus')
    return np.diff(ext,axis=1,prepend=0.)


def to_layers(t,length):
    """Invert the nested counts, means and centered sums of squares without a new pair list."""
    if (t.ndim!=3 or t.shape[1:]!=(3,9) or length.shape!=t.shape[:2] or
           (length<=0.).any() or not np.isfinite(length).all()):
        raise ValueError('nested inputs')
    count=t[...,0].astype(np.int64)
    if (count<2).any() or not np.array_equal(count,t[...,0]):
        raise ValueError('invalid cumulative count')
    n=np.diff(count,prepend=0,axis=1)
    if (n<0).any():
        raise ValueError('not nested')
    high=np.cumsum(length.astype(np.longdouble),axis=1)
    low=high-length
    mean=t[...,1].astype(np.longdouble)
    total=np.diff(count*mean*high,axis=1,prepend=np.longdouble(0))
    second=np.diff((t[...,3]+count*mean**2)*high**2,axis=1,prepend=np.longdouble(0))
    local=(total-low*n)/length
    squares=(second-2.*low*total+low*low*n)/length**2
    spread=squares-local*local/np.maximum(n,1)
    if ((abs(local[n==0])>1.e-9).any() or (abs(spread[n<2])>1.e-9).any()
         or not np.isfinite(local+spread).all() or np.any(local< -1.e-10)
         or np.any(local>n+1.e-10) or np.any(spread< -1.e-9)
         or np.any(squares>local+1.e-9)):
        raise ArithmeticError('invalid layer moments')
    return n,np.where(n>0,local,0.).astype(float),np.where(n>=2,spread,0.).astype(float)


def reference(n,total):
    use=n>=2
    ans=np.zeros(n.shape+(2,))
    if use.any():
        ans[use]=moments(n[use],total[use],workers=1)
    return ans[...,0],ans[...,1]


def allocate(t,length,score):
    n,total,ss=to_layers(t,length)
    mu,var=reference(n,total)
    nt=t[...,0].astype(np.int64)
    full,variance=reference(nt,nt*t[...,1])
    if (variance<=0.).any() or np.any(var<0.):
        raise ArithmeticError('reference')
    sd=np.sqrt(variance)
    # The low and high endpoints are in squared-distance units from the original hole.
    end=np.cumsum(length,axis=1)
    w=length[:,None,:]/end[:,:,None]*HIGH
    local=total/np.maximum(1,n)
    transformed=(end-length+length*local)[:,None,:]/end[:,:,None]
    center=transformed-t[...,1,None]
    cross=(center**2*n[:,None,:]*HIGH).sum(axis=2)
    unit=w**2/sd[:,:,None]
    coarse=(cross+(w**2*mu[:,None,:]).sum(axis=2)-full)/sd
    detail=unit*(ss-mu)[:,None,:]
    predicted=unit**2*var[:,None,:]
    part=np.concatenate([coarse[...,None],detail],axis=2)
    np.testing.assert_allclose(cross+(w**2*ss[:,None,:]).sum(axis=2),t[...,3],atol=1.e-9,rtol=1.e-10)
    np.testing.assert_allclose(coarse[:,0],0.,atol=2.e-10)
    np.testing.assert_allclose(part.sum(axis=2),score,atol=2.e-8,rtol=1.e-10)
    np.testing.assert_allclose(predicted[:,0,0],1.,atol=1.e-10)
    if not np.isfinite(part).all() or not np.isfinite(predicted).all():
        raise ArithmeticError('layer allocation')
    # Enforce the exact one-layer identity after checking numerical reconstruction.
    part[:,0,0]=0.
    part[:,0,1]=score[:,0]
    return part,predicted,n,total,ss


def brute(center,source):
    """Direct local lists for a single target, independent of nested differences."""
    p=r.c.coords(center)[0]
    v=source[(abs(source[:,3]-p[3])<r.c.L)&(p[4]!=source[:,4]),:3]
    angle=np.arctan2(np.linalg.norm(np.cross(p[:3],v),axis=1),v@p[:3])
    dist2=(2.*p[3]*np.sin(.5*angle))**2
    edges=np.r_[r.b.INNER*p[3]**2,RADII**2]
    data=[]
    for a,b in zip(edges[:-1],edges[1:]):
        x=(dist2[(dist2>=a)&(dist2<b)]-a)/(b-a)
        data.append([len(x),x.sum(),((x-x.mean())**2).sum() if len(x) else 0.])
    return np.array(data)
