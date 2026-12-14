import numpy as np
import pytest
from actx import radio_spectrum as z

s=z.s


def test_boundaries_and_geography():
    v=np.array([0.,17.99,18.,349.,360.])
    np.testing.assert_equal(s.region(v),[0,0,1,19,0])
    np.testing.assert_equal(s.region(v,18,9),[19,0,0,18,19])
    f=np.array([30.,45.,70.,100.,150.,220.,299.])
    d=np.zeros_like(f)
    np.testing.assert_equal(s.binning(d,d,f,'main'),[0,1,2,3,4,5,5])
    np.testing.assert_equal(s.binning(d,d,f,'finer'),[0,2,4,6,8,10,11])
    with pytest.raises(ValueError):
        s.binning(d,d,f+1.,'main')


def test_mask_before_selection_and_radii():
    v={'flags':np.full((5,2,4),255,np.uint8),'center':np.array([3,255,7,35,3],np.uint8)}
    v['flags'][0,1]=[3,255,1,1]
    v['flags'][1,1]=[255,1,1,1]
    i,u=s.mask(v,np.arange(5),0,'main')
    np.testing.assert_equal(i,[0,2,3,4])
    np.testing.assert_equal(u['S_gap'],[-.5,0.,-1.,-1.])
    np.testing.assert_equal(u['I_gap'],[-.5,-1.,0.,-1.])
    np.testing.assert_equal(s.mask(v,i,2,'four')[0],[2,3,4])
    np.testing.assert_equal(s.mask(v,np.arange(5),1,'off12')[1]['S_on'],[0.,1.,0.,0.,0.])


def test_never_index_failed_or_empty():
    v={'pos':np.array([0,-1,1,-1,2])}
    raw={'channel':np.full((3,5),255,np.uint8),'field':np.zeros((3,5,4,3))}
    raw['channel'][1,2:]=1
    raw['channel'][2,2:4]=1
    raw['field'][:,0,0,1]=[4.,2.,7.]
    raw['field'][2,1,0,1]=2.
    raw['field'][2,2,0,1]=500.
    i,y=s.sky(v,raw,np.arange(5),0,'main')
    np.testing.assert_equal(i,[0,4])
    np.testing.assert_equal(y['pair_Y_1'],[4.,6.])
    np.testing.assert_equal(s.sky(v,raw,np.arange(5),0,'four')[0],[0])
    np.testing.assert_equal(s.sky(v,raw,np.arange(5),0,'clip')[1]['pair_Y_1'],[4.,5.])


@pytest.mark.parametrize('task',['mask','sky'])
def test_balanced_effect_across_displacements(task):
    n=320
    x=np.arange(n)%2
    ra=np.arange(n)*360./n
    codes=np.arange(n)//10
    y=np.column_stack([x+codes,np.zeros(n),x+codes]*3)
    if task=='mask':
        names=[l+'_'+w for l in ['S','I','both'] for w in ['on','off','gap']]
    else:
        names=[w+'_'+l+'_1' for l in ['Y','T','CIB'] for w in s.d.r.SLOTS]
    rows=s.Rows(np.arange(n),x.astype(bool),codes,ra,x[:,None],y,names)
    out={k:[] for k in ['test','main','grid','support','delete']}
    z.assess('north','main',task,rows,out)
    for r in out['test']:
        assert r['value']==pytest.approx(1.)
        assert r['low']==pytest.approx(1.)
        assert r['min_regions']==15
