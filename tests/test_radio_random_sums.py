import numpy as np
from scipy.sparse import csr_matrix
from actx import radio_random_sums as z


def test_regions_weights_and_chunk_merge_against_enumeration():
    rng=np.random.default_rng(368)
    n=352
    sky=rng.integers(0,5,n)
    deep=rng.random(n)<.5
    second=rng.integers(2,size=n)
    block=z.group(sky,deep,second)
    np.testing.assert_equal(block//4,sky)
    np.testing.assert_equal((block//2)%2,deep)
    np.testing.assert_equal(block%2,second)
    bits=rng.integers(0,64,n)
    y=rng.normal(size=(n,4,2))
    w=rng.uniform(.4,1.8,n)
    parts=[]
    for index in np.array_split(np.arange(n),7):
        a,j=np.unique(block[index],return_inverse=True)
        x=csr_matrix((np.ones(len(j)),(j,np.arange(len(j)))),shape=(len(a),len(j)))
        vals=z.tally(x,z.design(bits[index],1),y[index],w[index])
        parts.append(dict(group=a,sums=vals))
    a,t=z.merge(parts)
    for i,b in enumerate(a):
        for j,flag in enumerate([0,7,24,31]):
            use=(block==b)&((bits&flag)==0)
            np.testing.assert_allclose(t[i,0,j,0],use.sum())
            np.testing.assert_allclose(t[i,1,j,0],w[use].sum())
            np.testing.assert_allclose(t[i,1,j,1:],(y[use]*w[use,None,None]).sum(axis=0).ravel())


def test_radio_all_pairs_including_empty_patch():
    cat=dict(ra=np.array([359.99,.012,.045]),dec=np.zeros(3))
    tree=z.cKDTree(z.o.rb.xyz(cat['ra'],cat['dec']))
    got=z.radio(np.array([0.,25.]),np.zeros(2),cat,tree)
    np.testing.assert_equal(got,[17,0])
