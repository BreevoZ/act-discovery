import numpy as np
from actx import thin_draw as d


def test_projection_with_explicit_signs():
    rng=np.random.default_rng(37255)
    n=12
    shape=ny,nx=34,45
    flags=rng.choice([0,1,2],shape,p=[.13,.65,.22])
    core=rng.random(shape)>.31
    y,x=np.indices(shape)
    sky=rng.normal(size=(*shape,d.F))
    patch=d.cell.Patch(None,None,-.61,flags,sky)
    pos=rng.uniform(-5,50,(n,2))
    rows=np.column_stack([pos,rng.integers(0,4,n),np.arange(n)])
    sign=d.c.signs(n,d.B,123)
    w=rng.normal(size=(d.NCH,*shape))
    w[:,flags==0]=0.
    result,normal=d.project(patch,rows,core,w,sign,True)
    vectors=d.k.patch_vectors(patch)
    full=np.zeros((1+d.B,ny*nx,d.sh.SHAPE[0],len(d.sh.RADII)))
    for i,r in enumerate(rows):
        theta=d.k.separation(d.k.directions(patch,r[None,:2])[0],vectors)
        edges=np.searchsorted(d.sh.RADII*d.k.ARCMIN,theta,side='right')
        keep=edges<len(d.sh.RADII)
        full[:,keep,int(r[2]),edges[keep]]+=np.r_[1.,sign[i]][:,None]
    full=full.reshape(1+d.B,ny,nx,d.P)
    use=core&(flags>0)
    weight=d.cell.STEP*np.sqrt(np.cos(patch.dec0+y[use]*d.cell.STEP))
    plane,amp=d.pixelbasis(patch,core,np.arange(ny))
    np.testing.assert_allclose(amp[use],weight)
    base=np.column_stack([plane[use],full[0][use],sky[use]])*weight[:,None]
    np.testing.assert_allclose(normal,base.T@base,atol=2.e-14)
    projected=np.einsum('hyx,ryxp->hrp',w,full)
    np.testing.assert_allclose(projected,result['proj'],atol=2.e-10)
    np.testing.assert_allclose(np.einsum('hyx,yxf->hf',w,sky),result['sky'],atol=2.e-10)
    for j,mat in enumerate(full[1:]):
        v=np.column_stack([base,mat[use]*weight[:,None]])
        t=d.f.residualize((v.T@v)[None])[0]
        np.testing.assert_allclose(t[-d.P:,-d.P:][d.I,d.J],result['diag'][j],atol=2.e-13)
        np.testing.assert_allclose(t[-d.P:,:d.P],result['mix'][j],atol=2.e-13)
        np.testing.assert_allclose(t[-d.P:,d.P:d.P+d.F],result['signal'][j],atol=2.e-13)


def test_only_baseline_repeats_between_mask_groups():
    import pytest
    rng=np.random.default_rng(3845)
    g=2
    proj=rng.normal(size=(g,d.NREP,d.NCH,1+d.B,d.P))
    sky=rng.normal(size=(g,d.NREP,d.NCH,d.F))
    sky[:,:,:3]=sky[:,:1,:3]
    proj[:,:,:3,0]=proj[:,:1,:3,0]
    z=dict(proj=proj,sky=sky,block=np.arange(g),count=np.ones((g,3)),checks=np.zeros((g,5)))
    d.validate(z,z['block'],z['count'])
    proj[0,1,2,0,0]+=1.
    with pytest.raises(AssertionError):
        d.validate(z,z['block'],z['count'])
