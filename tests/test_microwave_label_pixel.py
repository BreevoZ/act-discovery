import numpy as np
import pytest
from actx import microwave_label_pixel as m


class Image:
    def __init__(self,s):
        self.s=s

    def __getitem__(self,index):
        y,x=index
        return np.sin((x*100.2+y*.7)/self.s)


def test_pixel_grid_is_independent_of_label_and_wrap():
    x=np.array([0,43197,21600,21603,20400,19380])
    y=np.array([30,1524,7560,9057,10275,6960])
    images=[Image(i) for i in range(1,5)]
    point=m.measure(x,y,images)
    assert point.shape==(len(x),4,2)
    _,_,o,cell=m.locations(x,y)
    both=[]
    for dx,dy in m.CLASSES:
        u=(x+(dx-1)//2)%m.m.NX
        v=y+(dy-1)//2
        xx,yy=m.corner(u,v)
        np.testing.assert_array_equal((xx,yy),(x,y))
        k=m.labels(u,v,o)
        both.append(k)
        p=m.a.box(u,v)
        maps=[im[p['v'],p['u']]*scale for im,scale in zip(images,m.m.SCALES,strict=True)]
        old=m.a.measure(p,m.a.offsets(u),m.a.offsets(v),maps,np.array([2.]),np.array([-15.]))
        np.testing.assert_allclose(point,old[:,0,0,:,1:],atol=2.e-5,rtol=1.e-10)
    np.testing.assert_array_equal(np.sort(both,axis=0),np.tile(np.arange(4)[:,None],(1,len(x))))
    with pytest.raises(ValueError):
        m.labels(x+1,y,o)
    with pytest.raises(ValueError):
        m.measure(x+1,y,images)


def test_foreign_and_target_mask_pixels(monkeypatch):
    monkeypatch.setattr(m.m,'NX',288)
    monkeypatch.setattr(m.m,'NY',180)
    grid=m.m.x.g.Grid(180,288,90)
    shape=m.m.x.g.disk(grid,5.94)
    width=m.m.x.g.disk(grid,10.)
    x,y=np.array([0,63,96,0]),np.array([30,60,105,123])
    u,v=(x-1)%288,y-1
    s=np.full((180,288),128)
    i=s.copy()
    f=np.ones_like(s)
    for a,b in zip(u,v,strict=True):
        for h,w in enumerate(shape[b]):
            s[b-5+h,(a+np.arange(-w,w+1))%288]=129
    f[60,72]=0
    i[102,105]=129
    s[123,8]=129
    inside,clear=m.support(x,y,(f,s,i),width,(u,v,shape))
    np.testing.assert_equal(inside,[True,False,False,True])
    np.testing.assert_equal(clear,[True,True,True,False])
    assert not m.support(x,y,(f,s,i),width)[1].any()
    s[v[0],u[0]]=128
    with pytest.raises(ArithmeticError):
        m.support(x,y,(f,s,i),width,(u,v,shape))
