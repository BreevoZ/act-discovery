import numpy as np
from actx import lattice_raw as a


def test_split_and_seam():
    image=np.full((40,120),128,np.uint8)
    for y,x in [(5,0),(16,119),(22,61),(33,59)]:
        image[y-1:y+2,(np.arange(x-3,x+4)%120)]=129
    z=a.scan(image,halo=15).sort_values('y')
    np.testing.assert_array_equal(z.x,[0,119,61,59])
    assert len(z)==4 and z.pixels.sum()==84 and z.asymmetry.sum()==0
    np.testing.assert_array_equal(z.runs,3)


def test_disconnected_row_and_asymmetry():
    image=np.full((40,120),128,np.uint8)
    image[8:12,3:10]=129
    image[9,5]=128
    t=a.scan(image,halo=15)
    assert len(t)==1 and t.asymmetry.iloc[0]==1 and t.runs.iloc[0]==5
    # Only failed pixels vote. Removing the mirror restores reflection symmetry.
    image[9,7]=128
    t=a.scan(image,halo=15)
    assert t.asymmetry.iloc[0]==0 and t.runs.iloc[0]==6
