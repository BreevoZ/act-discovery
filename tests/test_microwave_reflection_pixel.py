import numpy as np
from actx import microwave_reflection_pixel as m


class Image:
    def __init__(self,value):
        self.value=value

    def __getitem__(self,idx):
        return np.full(len(idx[0]),self.value)


def sites():
    return (np.array([[0.,105.],[21603.,7560.],[0.,991.5],[172.5,246.],
                      [43197.,9990.],[1.5,10011.]]),
            np.array([[-1,1],[1,1],[-1,0],[0,1],[1,-1],[0,-1]]))


def test_reflects_paired_pixels_exactly_and_projects_unit_dipole():
    site,sign=sites()
    lay=m.local(site)
    row,col=lay['v'],lay['u']
    for shift in m.SHIFTS:
        center=site+.5*shift*sign
        r,w,n=m.directions(lay,center)
        for axis,component in enumerate([w,n]):
            for low,(k,i,j,b,gap,count) in zip(m.LOW,m.operator(lay,center,axis),strict=True):
                np.testing.assert_equal(k,lay['i'][j])
                assert len(np.unique(np.r_[i,j]))==2*len(i)
                assert np.all((r[i]>=low)&(r[i]<low+1)&(r[j]>=low)&(r[j]<low+1))
                if axis==0:
                    np.testing.assert_equal((col[i]+col[j]-2*center[k,0])%43200,0.)
                    np.testing.assert_equal(row[i],row[j])
                    np.testing.assert_allclose(r[i],r[j],atol=1.e-13,rtol=0.)
                else:
                    np.testing.assert_equal(row[i]+row[j]+1.,2*center[k,1])
                    np.testing.assert_equal(col[i],col[j])
                np.testing.assert_allclose(np.bincount(k,b*(component[i]-component[j])),1.,atol=1.e-13)
                wave=np.sin(r)
                amp=np.bincount(k,b*(wave[i]-wave[j]))
                assert (abs(amp)<=gap+1.e-13).all()


def test_curved_radial_injection_and_arbitrary_longitude_seams():
    site,sign=sites()
    masks=[Image(1.),Image(128),Image(128)]
    z=m.batch(site,sign,masks,[Image(37.)]*4)
    np.testing.assert_equal(z[:,:,:,:,:2],0.)
    np.testing.assert_allclose(z[:,2,:,0,2],0.,atol=1.e-12)
    assert np.max(abs(z[:,0,:,0,2]))>.1
    assert np.max(abs(z[:,2,:,:,2]))<.01
    assert z[:,:,:,:,4].min()>5
