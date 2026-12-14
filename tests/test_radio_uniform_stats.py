import numpy as np
from actx import radio_uniform as s


def test_preselection_padding_and_half_minimum():
    group=np.array([0,1,2,3,8,9,10,11,14])
    cols=np.ones((len(group),3,4,9))
    cols[:,:,0,0]=np.array([200,200,200,201,230,450,199,207,700])[:,None]
    k,ok,data=s.split({'group':group,'cuts':cols})
    np.testing.assert_equal(k,[0,1,4,5,7])
    np.testing.assert_equal(ok,[True,True,True,False,False])
    np.testing.assert_equal(data['cuts'][-1,1],0.)


def test_fixed_area_and_compensation():
    rng=np.random.default_rng(5378)
    k=np.array([0,1,4,5,9,13,14,18])
    x=rng.normal(size=(len(k),4,4,2))
    n=rng.integers(200,500,(len(k),4))
    n[:,0]=500+np.arange(len(k))*35
    t=np.concatenate([n[:,:,None],(x*n[:,:,None,None]).reshape(len(k),4,-1)],axis=2)
    converted=s.convert(t)
    z=x[...,0]-x[...,1]
    np.testing.assert_allclose(converted[:,7,:,0],z[:,1]-z[:,2])
    np.testing.assert_allclose(converted[:,6,:,0],z[:,3]-z[:,0])
    c,w,y=s.frame(k,n[:,0],converted)
    for j,cell in enumerate(c):
        sub=k//4==cell
        expected=np.average(z[sub,1]-z[sub,2],axis=0,weights=n[sub,0])
        np.testing.assert_allclose(y[j,7,:,0]/w[j],expected)
    mean,se,loo=s.rs.summarize(w,y)
    expected=np.average(z[:,1]-z[:,0],axis=0,weights=n[:,0])
    np.testing.assert_allclose(mean[4,:,0],expected)
