from itertools import permutations
import numpy as np
from actx.higher_photons import distinct,angular
from actx.aperture import compensate


def test_distinct_high_orders_by_exhaustive_enumeration():
    n=np.array([2,0,1,3])
    rng=np.random.default_rng(548174)
    terms=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    pixels=np.repeat(np.arange(4),n)
    for order in (1,2,3,4):
        expect=0j
        for p in permutations(np.arange(n.sum()),order):
            expect+=np.prod([terms[j,pixels[k]] for j,k in enumerate(p)])
        np.testing.assert_allclose(distinct(n,*terms[:order]),expect,atol=1.e-10)


def test_spins_on_masked_constant():
    x=np.arange(-90,91)*.015+.0004
    grid=x[:,None]*1j+x[None,:]
    area=np.full(grid.shape,.015**2)
    ok=abs(grid+.63j)>.20
    ids,k,stat=compensate(grid,area,ok,.045)
    assert stat['reason']=='ok'
    y=angular(grid.flat[ids],area.flat[ids])
    np.testing.assert_allclose(area.flat[ids]@y,0,atol=1.e-12)
    np.testing.assert_allclose(y[:,1],k[:,0]+1j*k[:,1],atol=1.e-12)
