import numpy as np
from actx import exclusion_grid as g


def simulated(grid,centers):
    out=np.zeros((grid.ny,grid.nx),bool)
    y,x=np.indices(out.shape)
    lat=grid.latitude(y)
    for row,col,r in centers:
        dl=((x-col+grid.nx//2)%grid.nx-grid.nx//2)*grid.step
        t=grid.latitude(row)
        a=np.sin(dl)*np.cos(lat)
        b=np.sin(lat)*np.cos(t)-np.cos(lat)*np.sin(t)*np.cos(dl)
        c=np.sin(lat)*np.sin(t)+np.cos(lat)*np.cos(t)*np.cos(dl)
        out|=np.arctan2(np.hypot(a,b),c)<r*grid.step
    return out


def test_periodic_blend():
    grid=g.Grid(132,240,66)
    r=5.94
    centers=[(15,0,r),(38,239,r),(44,5,r),(108,81,r)]
    mask=simulated(grid,centers)
    z,(ids,code,ind,idx)=g.invert(mask,grid,[r])
    assert z['plane']>len(z['count'])==3
    assert (z['kind']==0).all() and z['forced'].sum()==4
    ok=z['private']>0
    assert sorted(zip(z['y'][ok],z['x'][ok]))==sorted([(a,b) for a,b,_ in centers])
    key,lo,hi=g.intervals(grid,mask,z['bounds'],ids,code,6.)
    assert len(key)==2 and np.all(lo<r) and np.all(hi>=r)
    for j in range(len(z['x'])):
        true=simulated(grid,[(z['y'][j],z['x'][j],r)])
        np.testing.assert_array_equal(np.flatnonzero(true),np.sort(ids[idx[ind[j]:ind[j+1]]]))


def test_impossible_and_redundant():
    grid=g.Grid(122,260,31)
    mask=simulated(grid,[(55,0,19.8),(55,2,11.88)])
    mask[6,39]=True
    z,_=g.invert(mask,grid,[11.88,19.8])
    np.testing.assert_array_equal(z['uncovered'],[6*grid.nx+39])
    assert (z['kind']==2).sum()==1 and z['forced'].sum()==1
    assert z['degree'].sum()>100
    assert z['radius'][z['private']>0][0]==19.8


def test_diagonal_seam_and_row_wrap():
    mask=np.zeros((23,132),bool)
    mask[5,0]=mask[4,-1]=mask[3,-2]=True
    ids=np.flatnonzero(mask)
    code,n,plane=g.components(mask,ids)
    assert n==1 and plane==2
    np.testing.assert_array_equal(code,0)
    np.testing.assert_array_equal(g.bounding(*np.divmod(ids,132),code,n,132),[[3,5,-2,0,1]])


def test_no_legal_site():
    grid=g.Grid(180,300,91)
    mask=np.zeros((grid.ny,grid.nx),bool)
    mask[1,3]=True
    z,_=g.invert(mask,grid,[5.94])
    assert len(z['y'])==0 and z['missing'][0]==1


def test_private_pixels_and_valid_alternatives():
    ind=np.array([0,2,4,6,7])
    idx=np.array([0,1,1,2,2,0,3])
    dep,owned,forced=g.certificates(ind,idx,5)
    np.testing.assert_array_equal(dep,[2,2,2,1,0])
    np.testing.assert_array_equal(owned,[0,0,0,1])
    np.testing.assert_array_equal(forced,[0,0,0,1,0])
