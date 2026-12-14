"""Score diagnostics on the same sky, including covariance from shared objects."""
from dataclasses import dataclass
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from . import radio_mirror as h

b,m=h.b,h.m
TAGS=['sumss','nvss']
RADII=[0.,5.,15.,30.,60.,90.,180.]
STEPS=[(k,a) for k in [1,2,3,4,6,8,12,16] for a in [0.,k/2.]]


@dataclass
class Count:
    group: np.ndarray
    ra: np.ndarray
    dec: np.ndarray
    axis: np.ndarray
    q: np.ndarray


def columns(data):
    tabs=[]
    for k,tag in enumerate(TAGS):
        v=data[tag]
        z=b.select(v,tag,'overlap','main')
        i=z.i[z.f>=z.threshold]
        tabs.append((np.full(len(i),k),v['ra'][i],v['dec'][i],v['main'][1][i],v['q'][i]))
    return Count(*(np.concatenate(col) for col in zip(*tabs,strict=True)))


def influence(tab,null=False):
    a=np.zeros((len(tab.q),2))
    common=m.root(tab.q)[0]
    slope=np.empty(2)
    for k in range(2):
        use=tab.group==k
        q=tab.q[use]
        beta=common if null else m.root(q)[0]
        c=np.tanh(q*beta)
        info=(q*q)@(1.-c*c)
        a[use,k]=q*(1.-c)/info
        slope[k]=beta
    if not null:
        np.testing.assert_allclose(a.sum(axis=0),0.,atol=2.e-11)
    return a,slope


def groups(labels,arr):
    name,j,n=np.unique(labels,return_inverse=True,return_counts=True)
    z=np.zeros((len(n),2))
    np.add.at(z,j,arr)
    np.testing.assert_allclose(z.sum(axis=0),arr.sum(axis=0),atol=1.e-12)
    return name,n,z


def sandwich(labels,arr,small=False):
    names,n,z=groups(labels,arr)
    k=len(n)
    v=(z.T@z)*(k/(k-1.) if small else 1.)
    a,c=np.sqrt(np.diag(v))
    contrast=z[:,0]-z[:,1]
    return dict(n=k,largest=n.max(),single=(n==1).sum(),
        both=np.all(z!=0.,axis=1).sum(),se_sumss=a,se_nvss=c,cov=v[0,1],
        corr=v[0,1]/(a*c),independent=np.hypot(a,c),
        se=np.linalg.norm(contrast)*(np.sqrt(k/(k-1.)) if small else 1.),peak_share=max(contrast**2)/(contrast@contrast) if np.any(contrast) else 0.)


def links(ra,dec,radius):
    if radius<=0.:
        return np.arange(len(ra))
    xyz=b.g.o.rb.xyz(ra,dec)
    dist=2.*np.sin(.5*np.deg2rad(radius/3600.))
    i,j=cKDTree(xyz).query_pairs(dist,output_type='ndarray').T
    graph=coo_matrix((np.ones(len(i)),(i,j)),shape=(len(ra),len(ra))).tocsr()
    return connected_components(graph,directed=False)[1]


def sign_test(x,seed):
    """Independent symmetric cluster-scores diagnostic. Exact through 16 groups."""
    n=len(x)
    exact=n<=16
    draws=2**n if exact else 65536
    rng=np.random.default_rng(seed)
    tail=0
    ref=abs(x.sum())
    if not np.isfinite(ref) or not np.any(x):
        raise ValueError('invalid score')
    for j in range(0,draws,2048):
        size=min(draws-j,2048)
        if exact:
            sign=2*((np.arange(j,j+size)[:,None]>>np.arange(n))&1)-1
        else:
            sign=2*rng.integers(0,2,(size,n),dtype=np.int8)-1
        tail+=np.sum(abs(sign@x)>=ref-1.e-12)
    return dict(null_difference=x.sum(),null_se=np.linalg.norm(x),exact=int(exact),
           n_draw=draws,tail=tail,p=(tail+int(not exact))/(draws+int(not exact)),seed=seed)


def audit(data,out):
    z=columns(data)
    scores,beta=influence(z)
    null,pooled=influence(z,True)
    by={k:b.select(data[k],k,'overlap','main') for k in TAGS}
    for r in RADII:
        group=links(z.ra,z.dec,r)
        out['chain'].append(dict(radius=r,**sandwich(group,scores)))
    for j,step in enumerate(STEPS):
        w,s=np.array(step)*b.P
        label=b.s.region(z.axis,w,s)
        names,n,c=groups(label,null)
        result=sign_test(c[:,0]-c[:,1],796412+j)
        pair=m.paired(*(m.fit(by[k],step) for k in TAGS))
        np.testing.assert_allclose(pair.value[0],beta[0]-beta[1],atol=1.e-11)
        value=next(m.summary(pair))
        out['block'].append(dict(width=w,offset=s,beta=value['value'],pooled=pooled[0],
                  jack=value['se'],jack_regions=len(pair.parent),**sandwich(label,scores,True),
                  **result))
        out['score'].extend(dict(width=w,offset=s,region=i,n=k,sumss=x,nvss=y,diff=x-y)
                for i,k,(x,y) in zip(names,n,c,strict=True))
