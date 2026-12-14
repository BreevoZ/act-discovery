import numpy as np
from actx import cap_mask as history, periodic_caps as fix


def test_periodic_half_open_spans():
    rng=np.random.default_rng(166)
    ok=rng.random((14,128))>.05
    p=history.prefix(ok,.99)
    left=np.arange(-300,300)
    end=left+rng.integers(0,300,len(left))
    rows=rng.integers(0,len(p),len(left))
    expected=np.array([np.sum(~ok[y,np.arange(a,b)%128]) for y,a,b in zip(rows,left,end)])
    np.testing.assert_array_equal(fix.spans(p,rows,left,end),expected)


def test_center_just_before_column_zero():
    ok=np.ones((11,43200),bool)
    ok[5,130]=False
    p=history.prefix(ok,.99)
    h=dict(CRPIX1=21601.,CRPIX2=6.,CDELT1=-1./120.,CDELT2=1./120.,
           CRVAL1=0.,CRVAL2=0.,NAXIS1=43200,NAXIS2=11,CTYPE1='RA---CAR',CTYPE2='DEC--CAR')
    x=np.array([180.001,179.999])
    y=np.zeros(2)
    new,old,error=fix.details(p,h,x,y,.3)
    np.testing.assert_array_equal(new,[True,True])
    np.testing.assert_array_equal(old,history.caps(p,h,x,y,.3))
    np.testing.assert_array_equal(error,[True,False])
    np.testing.assert_array_equal(fix.caps(p,h,x,y,.3,batch=1),new)
    ok[5,0]=False
    np.testing.assert_array_equal(fix.caps(history.prefix(ok,.99),h,x,y,.3),False)
