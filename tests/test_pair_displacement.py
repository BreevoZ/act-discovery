import numpy as np
import pytest
from actx import pair_displacement as d


@pytest.mark.parametrize('nx',[43,44])
def test_rows(nx):
    rng=np.random.default_rng(9784)
    pad=36
    v=rng.normal(size=(4,122,nx+2*pad))
    w=rng.normal(size=(3,122,nx))
    shift=np.array([-36,-35,-14,-1,0,1,5,22,36])
    actual=d.cross_rows(w,v,shift,pad)
    ref=np.stack([np.einsum('kyx,fyx->kf',w,v[:,:,pad-j:pad-j+nx]) for j in shift],axis=-1)
    np.testing.assert_allclose(actual,ref,atol=3.e-11)
    with pytest.raises(ValueError):
        d.cross_rows(w,v,shift+1,pad)


@pytest.mark.parametrize('origin',[(0,-14),(26,181),(50,44)])
def test_mapping(origin):
    rng=np.random.default_rng(719)
    y0,x0=origin
    ny,nx=130,210
    y,x=80,74
    h=dict(NAXIS1=nx,NAXIS2=ny)
    data=rng.normal(size=(5,ny,nx))
    good=rng.uniform(size=(ny+1,nx))>.01
    good[14:47,83:111]=False
    good2=good[:-1]&good[1:]
    flag=d.cell.cut(good2,y0,y0+y,x0,x0+x)
    data[:,~good2]=np.nan
    masks=[np.ones_like(good),128*good,np.full(good.shape,128)]
    fields=h,data,np.ones(5),masks
    patch=d.cell.Patch(None,None,-.1,flag,None,origin)
    p,r=35,11
    ext=d.extend(fields,patch,p,r,4)
    assert (ext.valid<=ext.fill).all() and (ext.valid!=ext.fill).any()
    np.testing.assert_array_equal(ext.valid[r:-r,p:-p],flag)
    w=rng.normal(size=(3,y,x))*flag
    w-=w.sum(axis=(1,2))[:,None,None]*flag/flag.sum()
    shift=np.array([-p,-3,0,3,p])
    a,c=d.displace(w,ext,shift)
    for j,b in enumerate(shift):
        for u,mask in enumerate([ext.valid,ext.fill]):
            v=mask[r:-r,p-b:p-b+x]
            z=ext.fields[:,r:-r,p-b:p-b+x]*v
            np.testing.assert_allclose(a[u,:,:,j],np.einsum('cyx,fyx->cf',w,z),atol=1.e-10)
            np.testing.assert_allclose(c[u,:,j],(w*w*v).sum(axis=(1,2)),atol=1.e-10)
    z=np.nan_to_num(data[:,y0:y0+y,(x0+np.arange(x))%nx])
    truth=np.einsum('cyx,fyx->cf',w,z)
    power,s=d.transform(w,ext,-9.)
    for j in range(2):
        np.testing.assert_allclose(s[j].sum(axis=(-1,-2)),truth,atol=2.e-10)
        np.testing.assert_allclose(a[j,:,:,2],truth,atol=2.e-10)
    assert power.min()>=0.


@pytest.mark.parametrize('n',[119,120])
def test_grid(n):
    dec=-7.
    m,r=d.grid(n,n,dec)
    w,v=d.cov.operators(n,dec)
    np.testing.assert_array_equal(m,w)
    np.testing.assert_allclose(v*n**2,r)


@pytest.mark.parametrize('axis',[0,1])
def test_single_mode(axis):
    ny,nx=96,144
    t=4
    y,x=np.indices((ny,nx))
    u=2*np.pi*t*(x/nx if axis==0 else y/ny)
    w=np.cos(u)[None]
    v=np.stack([np.cos(u),np.sin(u),-3*np.cos(u)])
    # A full-grid one-mode weight with no taper belongs to one band and orientation.
    from scipy import fft
    k,norm=d.grid(ny,nx,0.)
    z=(fft.rfft2(w).conj()*fft.rfft2(v)).real.reshape(3,-1)
    terms=np.stack([d.bins(k,norm*v/(ny*nx)) for v in z])
    b=int((2*np.pi*t/(nx if axis==0 else ny)/d.cell.STEP)/d.WIDTH)
    target=np.zeros_like(terms)
    target[:,axis,b]=.5*nx*ny*np.array([1.,0.,-3.])
    np.testing.assert_allclose(terms,target,atol=2.e-10)
