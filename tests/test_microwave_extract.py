import numpy as np
from actx import microwave_extract as m,geometry as g


def test_cap_seam_and_high_latitude():
    u=np.array([0,43200-1,0,137,456])
    v=np.array([100,10111,7559,7560,100])
    j,x,y,d=m.addresses(u,v)
    for k in range(len(v)):
        dv,du=np.mgrid[-20:21,-45:46]
        col=(u[k]+du)%43200
        row=v[k]+dv
        r,h=m.x.coordinates(v[k]+.5,u[k]+.5)
        z=g.vector(r,h,*m.x.coordinates(row+.5,col))
        keep=abs(z)<=8.
        use=j==k
        np.testing.assert_array_equal(x[use],col[keep])
        np.testing.assert_array_equal(y[use],row[keep])
        np.testing.assert_array_equal(d['ring'][use],np.ceil(2.*abs(z[keep]))-1.)
        np.testing.assert_allclose(d['west'][use]+1j*d['north'][use],
                   z[keep]/abs(z[keep]),atol=1.e-10,rtol=0.)


def test_synthetic_orthogonality():
    j,_,_,d=m.addresses(np.array([13,56]),np.array([7560,1410]))
    b=d['ring']
    args=m.weights(2,j,d)
    def calc(z):
        return m.quantify(z,*args,d['area'],b<3)
    z=np.full(len(j),27.)
    v,p=calc(z)
    np.testing.assert_allclose(v,0.,atol=2.e-13)
    np.testing.assert_allclose(p,27.,atol=2.e-13)
    v,p=calc(z+2.*(b<2)-5.*(b>=14))
    np.testing.assert_allclose(v[:,:2],np.tile([2.,5.],(2,1)),atol=2.e-13)
    v,_=calc(d['west'])
    np.testing.assert_allclose(v[:,[0,1,3]],0.,atol=1.e-13)
    assert np.min(v[:,2])>.8
    v2,_=calc(d['north'])
    np.testing.assert_allclose(v2[:,2],0.,atol=1.e-13)
    assert np.min(v2[:,3])>.8


def test_mask_support(monkeypatch):
    monkeypatch.setattr(m,'NY',12)
    f=np.ones((12,5))
    s=np.full(f.shape,128)
    i=s.copy()
    i[3,0]=129
    s[5,1]=129
    f[8,2]=.99
    safe,clean=m.masks_at([f,s,i],np.arange(5),np.array([2,5,7,9,11]))
    assert safe.tolist()==[False,True,False,True,False]
    assert clean.tolist()==[False,False,False,True,False]
    p=m.flags(3,np.repeat(np.arange(3),2),np.array([1,8,1,8,1,8]),
             np.array([1,1,1,1,0,1],bool),np.array([0,1,0,0,0,1],bool))
    assert p[:,:3].tolist()==[[True,True,False],[True,False,False],[False,False,False]]
