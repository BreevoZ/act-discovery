import numpy as np
from actx import exclusion_injection as s


def test_hidden_and_duplicate_sites():
    grid=s.g.Grid(240,480,90)
    rows=np.array([[0,20,120.23,0.],[0,12,121.,478.],[1,12,120.,240.],[1,12,120.,240.]])
    # Use unwrapped offsets for seam rendering.
    rows[1,3]-=480
    a,b=s.stats('I',grid,240,np.array(['a','b']),rows,'snapped')
    assert a['required']==1 and a['wrapped']==1 and a['distinct_grid']==2
    assert b['required']==1 and b['distinct_grid']==1
    assert a['inputs']==b['inputs']==2
    assert abs(s.offset(grid,rows)[0]-6.9)<1.e-7


def test_continuous_and_truncated():
    grid=s.g.Grid(80,160,40)
    rows=np.array([[0,6,40.4,-.35],[1,6,40.,80.]])
    args=('S',grid,80,np.array(['a','b']),rows)
    a,b=s.stats(*args,'continuous')
    assert a['impossible']==1 and b['required']==1
    a,b=s.stats(*args,'clipped')
    assert a['missing']>0 and b['impossible']==1
    a,b=s.stats(*args,'snapped')
    assert a['correct_grid']==b['correct_grid']==1
