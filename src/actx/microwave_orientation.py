"""Z53. Separate the two signs using geographic orientations from mask counts."""
import numpy as np
from . import lattice_classes as lc,microwave_balance_stats as b

a,s,st=b.e.a,b.s,b.st
rs=s.rs
GROUP=['miss','hit','interaction']


def geometry(code):
    lat,x=np.divmod(code,1000)
    dec=6.*(lat+.5)-90.
    n=np.maximum(1,np.rint(60.*np.cos(np.deg2rad(dec))).astype(int))
    ra=360.*(x+.5)/n
    np.testing.assert_array_equal(rs.sky_blocks(ra,dec),code)
    o=np.column_stack(lc.orient(ra,dec))
    # Exclude cells with any interior point on the other side of a cut.
    dist=np.minimum(abs(ra-180.),np.abs((ra-10.+180.)%360.-180.))
    clear=np.column_stack([dist>=180./n-1.e-10,abs(dec+5.)>=3.-1.e-10])
    return ra,dec,o,clear


def orient(group,count,values):
    """Unsigned sums -> directed H. The last class is o times the raw A gradient."""
    if values.shape[:2]!=(len(count),2):
        raise ValueError('two axes')
    sky,x,y,flag=group.T
    eligible=(x!=1)&(y!=1)
    code,j=np.unique(sky,return_inverse=True)
    _,_,o,_=geometry(code)
    n=np.zeros((len(code),2,2,3))
    g=np.zeros(n.shape+values.shape[2:])
    for axis,label in enumerate([x,y]):
        native=a.offsets(label)
        preferred=o[j,axis]
        k=np.where(eligible,(native!=preferred).astype(int),2)
        key=(j,flag,axis,k)
        coeff=np.where(eligible,native,preferred)
        np.add.at(n,key,count)
        np.add.at(g,key,b.expand(coeff,values[:,axis])*values[:,axis])
    np.testing.assert_allclose(n.sum(axis=3)[:,:,0],n.sum(axis=3)[:,:,1])
    return code,n,g


def gradients(tag,perp=False):
    d=a.collect(tag)
    f=d['total'][:,1,:,:,1:]
    if perp:
        f=f[...,::-1]*np.array([1.,-1.])
    return orient(d['group'],d['n'],np.moveaxis(f,-1,1))


def displaced(tag):
    t,data=a.m.collect()
    sel,counts=a.q.radio(t,tag)
    flag=counts['40'][:,0]>0
    ok,z=a.h.prepare(data[0])
    n,off=a.h.controls(data)
    use=sel&ok[:,0]&(n[:,0]>=2)
    p,q=z[use,1,2:],off[use,1,2:]
    values=np.stack([p,q,p-q],axis=-1)
    cell=rs.sky_blocks(t.ra.values,t.dec.values)
    group=np.column_stack([cell,t.x.values%3,t.y.values%3,flag]).astype(int)
    return orient(group[use],np.ones(use.sum()),values)


def parts(n,g,sample,reference=False):
    """Return matched H for both signs, with common weights for radio contrasts."""
    ids={'miss':[0],'hit':[1],'interaction':[0,1]}[sample]
    nb=3 if reference else 2
    count=n[:,ids,:,:nb]
    ok=(count>0.).all(axis=(1,3))
    inverse=1./np.maximum(count,1.)
    w=ok/inverse.sum(axis=(1,3))
    v=g[:,ids,:,:nb]
    h=b.expand(inverse,v)*v
    if reference:
        h=h[:,:,:,:2].copy()
        z=v[:,:,:,2]*b.expand(inverse[:,:,:,2],v[:,:,:,2])
        h[:,:,:,0]-=z
        h[:,:,:,1]+=z
    term=h[:,0] if len(ids)==1 else h[:,0]-h[:,1]
    return w,b.expand(w,term)*term


def pool(key,w,f):
    code,j=np.unique(key,return_inverse=True)
    def add(x):
        out=np.zeros((len(code),*x.shape[1:]))
        np.add.at(out,j,x)
        return out
    return code,add(w),add(f)


def matched(table,sample,reference=False,trim=False,width=6):
    code,n,g=table
    w,y=parts(n,g,sample,reference)
    if trim:
        _,_,_,keep=geometry(code)
        w=w*keep
        y=y*b.expand(keep,y)
    if width!=6:
        code,w,y=pool(b.coarse(code,width),w,y)
    k=(w>0.).any(axis=1)
    return code[k],w[k],y[k]


def features(z):
    """Input has final sign dimension. Last two fields are difference and sum."""
    f,r=z[...,0],z[...,1]
    return np.stack([f,r,f-r,f+r],axis=-1)


def curve_stats(w,y):
    """H curves in a cell-by-axis-by-sign-by-shift-by-map array."""
    g=features(np.moveaxis(y,2,-1))
    pt,se,loo=st.estimates(w,g)
    curves=np.concatenate([pt[None],loo])
    trial=np.moveaxis(curves,2,-1)
    n,x=st.roots(trial)
    return pt,se,loo,n,x


def at_zero(code,w,y):
    """The signed H contrast at the center, preserving covariance between axes."""
    t=y[:,:,0]-y[:,:,1]
    val,se,loo=st.estimates(w,t)
    signed=(t/w.sum(axis=0)[None,:,None]).mean(axis=1)
    np.testing.assert_allclose(val[2],signed.sum(axis=0),atol=1.e-12)
    return val,se,loo,signed


def decomposition(n,g):
    """Separate uneven counts, geographic weights and single-sign cells."""
    count=n[:,:,:2]
    h=g[:,:,:2]
    occ=count>0.
    pair=occ.all(axis=2)
    tot=count.sum(axis=2)
    matched=tot*pair
    weight=count.prod(axis=2)/np.maximum(tot,1.)
    mean=h/np.maximum(count,1.)[...,None]
    def estimate(z,w):
        z=z.reshape(len(z),2,-1)
        total=w.sum(axis=0)
        den=np.concatenate([total[None],total-w])
        num=np.concatenate([z.sum(axis=0,keepdims=True),z.sum(axis=0)-z])
        if np.min(den)<=0.:
            raise ValueError('insufficient support')
        return (num/den[...,None]).mean(axis=1)
    aggregate=h.sum(axis=2)
    equal=mean.mean(axis=2)
    whole=estimate(aggregate,tot)
    both=estimate(aggregate*pair[...,None],matched)
    flat=estimate(equal*matched[...,None],matched)
    local=estimate(equal*weight[...,None],weight)
    result=dict(local=local,geography=flat-local,imbalance=both-flat,support=whole-both,
                pooled=whole,change=whole-local)
    np.testing.assert_allclose(result['geography']+result['imbalance']+result['support'],
                               result['change'],atol=1.e-11)
    return result


def roots_decomposition(tag,t):
    """Compare T centers under successive changes going from local to pooled."""
    code,n,z=t
    k=n[:,0].sum(axis=(1,2))>0.
    code,n,z=code[k],n[k,0],z[k,0,:,:,:,1]
    pieces=decomposition(n,z)
    count,raw,f,v=b.reduce(b.e.counts(tag),'miss',6)
    np.testing.assert_array_equal(count,code)
    # A includes a proportional debit in each of the two potential directions.
    w,y=b.local(raw,f[:,:,:,1,:,1],v[:,:,:,1,:,1])
    dual=raw[:,0]+raw[:,1]-.8*raw[:,2:].sum(axis=1)
    values=f[:,:,:,1,:,1]
    single=2.*(values[:,0]-values[:,1]-.4*(values[:,2:]-v[:,:,:,1,:,1]).sum(axis=1))
    def avg(w,y):
        pt,_,loo=st.estimates(w,y)
        return .5*np.concatenate([pt[None],loo])[:,2]
    names=['local_A','local_B','counts_by_region','counts_by_sign','pooled_B','pooled_A']
    steps=[avg(w,y),pieces['local']]
    for k in ['geography','imbalance','support']:
        steps.append(steps[-1]+pieces[k])
    steps.append(avg(dual,single))
    np.testing.assert_allclose(steps[-2],pieces['pooled'],atol=1.e-12)
    vals=np.stack(steps,axis=1)
    count,x=st.roots(vals)
    if (count!=1).any():
        raise ValueError('unstable root decomposition')
    for name,arr in [('at_zero',vals[:,:,10]),('at_7p5',vals[:,:,15]),('root',x)]:
        first=arr[:,0]
        for j,label in enumerate(names+['total','reference_interaction']):
            if j<len(names):
                d=arr[:,j]-arr[:,max(j-1,0)]
                value=arr[0,j]
            elif label=='total':
                d=arr[:,-1]-first
                value=np.nan
            else:
                d=(arr[:,-1]-arr[:,-2])-(first-arr[:,1])
                value=np.nan
            yield dict(tag=tag,term=name,stage=label,point=value,change=d[0],
                       se=d[1:].std()*np.sqrt(len(code)-1.))
