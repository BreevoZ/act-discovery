import numpy as np
import pandas as pd
from actx.trace_analysis import prepare,units,CUTS,EDGES,mask
from actx.trace_counts import coords


def test_windows_and_random_subtraction():
    x=np.zeros((1,2,len(EDGES),len(CUTS)+1,2))
    x[0,0,5,2,1]=3.
    x[0,1,7,3,0]=2.
    x[0,1,8,3,0]=5.
    x[0,0,4,3,1]=7.
    x[0,0,6,4,1]=11.
    x[0,1,6,1,1]=13.
    y=prepare(x,.5,parts=True).iloc[0]
    assert y.field_separated==2.
    assert y.field_separated_behind==3. and y.field_separated_front==-1.
    assert y.first_separated==3. and y.second_separated==-1.
    assert y.far_separated==-2.5 and y.outer_separated==7.
    assert y.field_near==-6.5 and y.field_tail==11.
    assert y.field_broad==y.field_near+y.field_separated
    assert y.field_all==y.field_broad+y.field_tail+y.field_remote


def test_reference_or_catalog():
    a=pd.DataFrame(dict(z=[.4,.5,.8,.9,.5,.8],Ngal=[6,15,16,9,5,9],
                        ref=[.48,1.,1.,np.nan,.51,.88],spec=[0,1,1,0,0,0]))
    np.testing.assert_equal(coords(a).z.values,[.48,1.,1.,.9,.51,.88])
    np.testing.assert_equal(coords(a,'wh').z.values,[.4,.5,.8,.9,.5,.8])
    np.testing.assert_equal(mask(a,'photo'),[1,0,0,0,0,1])
    np.testing.assert_equal(mask(a,'spec'),[0,1,0,0,0,0])


def test_exhaustive_partition():
    rng=np.random.default_rng(14232)
    x=rng.normal(size=(9,2,len(EDGES),len(CUTS)+1,2))
    y=prepare(x,.5,parts=True)
    for key in ['field','far','inner','outer','first','second']:
        b=y[key+'_all']
        np.testing.assert_allclose(b,y[key+'_central']+y[key+'_wings']+y[key+'_adjacent']+
                                  y[key+'_side']+y[key+'_tail']+y[key+'_remote'])
        np.testing.assert_allclose(b,y[key+'_all_front']+y[key+'_all_behind'])
        u,v=units(x,.5,key,'all')
        np.testing.assert_allclose(b,u-v)

