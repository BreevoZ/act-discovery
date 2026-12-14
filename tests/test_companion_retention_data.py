import numpy as np
import pandas as pd
from actx import companion_retention_data as a


def test_lowest_id_wins_ties():
    r=np.array([12.,12.,12.,15.,16.])
    d=np.full(5,3.)
    v,i=a.best_two(r[:1],d[:1],r,d)
    np.testing.assert_equal(v,[[0.,0.]])
    np.testing.assert_equal(i,[[0,1]])


def test_reciprocity_against_ineligible_galaxies_and_inserted_control():
    t=pd.DataFrame(dict(ra=np.array([20.,20.+10./3600.,50.,50.+3./3600.,70.]),
                        dec=np.zeros(5)))
    q=t.iloc[[0,1,2,4]]
    c,d=a.u.positions(q,1)
    x=np.array([20.+3./3600.,50.+4./3600.,c[-1]])
    z=np.array([1.,3.,11.])
    cat=dict(ra=x,dec=np.array([0.,0.,d[-1]]),flux=z,compact=z>2,error=z*.1)
    s=dict(index=q.index.values)
    g=a.u.identify(q,'nvss',(x,cat['dec'],np.arange(3),None),False)
    v=a.assign(t,q,s,g,cat)
    np.testing.assert_equal(v['row'],[0,1,2,3])
    np.testing.assert_equal(v['slot'],[0,0,0,1])
    np.testing.assert_equal(v['win'],[1,0,0,1])
    np.testing.assert_allclose(v['other'][:3],[7.,3.,1.],atol=1.e-9)
    np.testing.assert_allclose(v['dist'],[3,7,4,0],atol=1.e-8)
    a.validate(s,dict(**g,mask=np.zeros((4,9))),dict(**v,mas=np.ones(4)))


def test_inserted_position_can_lose_to_an_existing_lrg():
    q=pd.DataFrame(dict(ra=[20.],dec=[15.]))
    x,d=a.u.positions(q,3)
    t=pd.DataFrame(dict(ra=[20.,x[0]],dec=[15.,d[0]+.001]))
    cat=dict(ra=np.array([x[0],5.]),dec=np.array([d[0]+.001,9.]),
             flux=np.ones(2),compact=np.ones(2),error=np.ones(2))
    g=a.u.identify(q,'nvss',(cat['ra'],cat['dec'],np.arange(2),None),False)
    v=a.assign(t,q,dict(index=np.array([0])),g,cat)
    np.testing.assert_equal(v['win'],[False])
    np.testing.assert_equal(v['nearest'],[1])
