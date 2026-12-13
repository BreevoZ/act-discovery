"""Z19. Joint optical moments and aperture products in bounded, checked sky batches."""
from pathlib import Path
from time import monotonic
import numpy as np
from . import shell_motion as k,velocity_shape_data as d,linear,sky_basis
from .compact import signature
from .pair_reference import cached,check_inputs

WINDOW={'high':(.85,1.05),'low':(.48,.65)}
SAMPLES={'red_high':('lrg','elg','high'),'blue_high':('elg','lrg','high'),
         'red_low':('lrg','cmass','low'),'boss_low':('cmass','lrg','low')}
FIELDS=d.MAPS
RADII=d.RADII
REFERENCES=['cross','own']
MASKS=['main','strict']
MODES=['full','primary','outer']+['ring'+str(i) for i in range(4)]
BASIS=[f'{r}_{a}_{j}' for r in REFERENCES for a in range(4) for j in range(4)]
BASIS+=[r+'_even' for r in REFERENCES]+['perm','perm_even']
NPROJ=len(BASIS)
BASIS+=[r+'_raw' for r in REFERENCES]+['perm_raw','old','one']
N=len(BASIS)
BASE=d.vd.FOLDER/'compact'/'shell_motion'
OUT=d.OUT
SEED=471601
BATCH=12


def weights(name):
    if name not in MODES:
        raise ValueError('unknown shell')
    a=k.WEIGHT.copy()
    if name.startswith('ring'):
        a[np.arange(4)!=int(name[-1])]=0.
    else:
        a[:MODES.index(name)]=0.
    return a


def vector(ref,mode=None):
    a=np.zeros(N)
    if mode is None:
        a[BASIS.index(ref)]=1.
    else:
        i=REFERENCES.index(ref)*16
        a[i:i+16]=weights(mode).ravel()
    return a


def residual(a,x):
    """Z1 projection without division by zero for a missing shell."""
    chi=a.chi.values
    r=np.deg2rad(a.ra.values)
    dec=a.dec.values
    cen=np.angle(np.exp(1j*r).mean())
    dra=np.rad2deg(np.angle(np.exp(1j*(r-cen))))*np.cos(np.deg2rad(dec.mean()))
    def indicators(keys):
        c=np.unique(keys,return_inverse=True)[1].ravel()
        return np.eye(c.max()+1)[c,1:]
    Z=np.column_stack([np.ones(len(a)),indicators(np.floor(chi/50.)),dra,dec-dec.mean(),
                       indicators(a.kind.to_numpy())])
    estimate,_,rank,_=np.linalg.lstsq(Z,x,rcond=1.e-10)
    y=x-Z@estimate
    if abs(Z.T@y).max()>1.e-8*len(a):
        raise ArithmeticError('residual')
    return y,rank


def sources(key):
    check_inputs([key+'_'+side for side in ['ngc','sgc']])
    a=d.vd.catalog(key)
    a['chi']=linear.radial()(a.z.values)
    a['block']=d.vd.cells(a)
    return k.coords(a),a.kind.values,a.groupby('block').indices


def targets(name):
    key,_,win=SAMPLES[name]
    a=d.vd.sample(key)
    old=d.vp.load(key,a)['score'][:,0]
    lo,hi=WINDOW[win]
    ids=np.flatnonzero((a.z.values>lo)&(a.z.values<hi))
    sub=a.iloc[ids].reset_index(drop=True)
    return sub,sub.groupby('block').indices,ids,old[ids]


def apertures(name,ids):
    key=SAMPLES[name][0]
    a=d.vd.sample(key)
    b=d.bb.read(key,a)[ids]
    t=d.va.read(key,a)[ids]
    y=np.concatenate([b[:,:,None],t],axis=2).transpose(0,2,1)
    if y.shape!=(len(ids),len(FIELDS),len(RADII)) or not np.isfinite(y).all():
        raise ValueError('sky input')
    return np.ascontiguousarray(y.reshape(len(ids),-1),float)


def shuffle(s,label,rng):
    out=s.copy()
    for value in np.unique(label):
        j=np.flatnonzero(label==value)
        out[j,3]=s[rng.permutation(j),3]
    return out


def optical(a,old,ref,seed):
    t=k.coords(a)
    rng=np.random.default_rng(seed)
    n=len(a)
    x=np.zeros((n,N))
    uncertainty=np.zeros((2,4,4,4))
    usage=np.zeros((2,4,4))
    power=np.zeros((3,2,4,4))
    uncentered=np.zeros((3,2,4,4))
    kernel=weights('primary')
    for r,(s,label) in enumerate(ref):
        out,cov,counts=k.evaluate(t,s,label)
        uncertainty[r]=cov.sum(axis=0)
        usage[r]=counts.sum(axis=0)
        power[r]=(out**2).sum(axis=0)
        uncentered[r]=out.sum(axis=0)
        x[:,16*r:16*(r+1)]=out[:,0].reshape(n,16)
        x[:,32+r]=(out[:,1]*kernel).sum(axis=(1,2))
        x[:,BASIS.index(REFERENCES[r]+'_raw')]=(out[:,0]*kernel).sum(axis=(1,2))
        if not r:
            null,cond,alt=k.evaluate(t,shuffle(s,label,rng),label)
            np.testing.assert_array_equal(cond,cov)
            np.testing.assert_array_equal(counts[:,[0,1,3]],alt[:,[0,1,3]])
            power[2]=(null**2).sum(axis=0)
            uncentered[2]=null.sum(axis=0)
            x[:,34:36]=(null*kernel).sum(axis=(2,3))
            x[:,BASIS.index('perm_raw')]=x[:,34]
    x[:,:NPROJ],rank=residual(a,x[:,:NPROJ])
    x[:,BASIS.index('old')]=old
    x[:,BASIS.index('one')]=1.
    p=np.column_stack([x@vector(r,'primary') for r in REFERENCES])
    degenerate=((p*p).sum(axis=0)<n*1.e-18).any()
    if not degenerate:
        raw=x[:,[BASIS.index(r+'_raw') for r in REFERENCES]]
        y,stats=d.vp.projection(a,raw)
        np.testing.assert_allclose(p,y*stats['rms'],atol=1.e-9)
    return x,dict(usage=usage,permcov=uncertainty,power=power,sums=uncentered,
                  rank=rank,degenerate=int(degenerate))


def region(b,j,tab,old,ref,y,seed):
    a=tab.iloc[j]
    src=[]
    for xyz,label,by in ref:
        i=by[b]
        src.append((xyz[i],label[i]))
    x,extra=optical(a,old[j],src,seed)
    strict=a.strict.to_numpy(bool)
    total=np.stack([x.T@y[j],x[strict].T@y[j[strict]]])
    gram=np.stack([x.T@x,x[strict].T@x[strict]])
    return dict(block=b,nt=np.array([len(j),strict.sum()]),nr=np.array([len(z[0]) for z in src]),
                gram=gram,total=total.reshape(2,N,len(FIELDS),len(RADII)),**extra)


def version(key):
    return signature(d.key(key),Path(__file__),Path(k.__file__),Path(k.__file__).with_suffix('.cpp'),
                     Path(sky_basis.__file__),Path(sky_basis.__file__).with_name('radial.hpp'),
                     Path(linear.__file__),BASIS,k.WEIGHT,k.EDGE,MODES,MASKS,SEED,BATCH,SAMPLES,WINDOW)


def stack(items):
    return {key:np.stack([x[key] for x in items]) for key in items[0]}


def collect(names=tuple(SAMPLES)):
    start=monotonic()
    src={}
    versions={}
    for name in names:
        key,other,_=SAMPLES[name]
        if key not in versions:
            versions[key]=version(key)
        stamp=signature(versions[key],name)
        tab,by,ids,old=targets(name)
        for label in [other,key]:
            if label not in src:
                src[label]=sources(label)
        refs=[src[other],src[key]]
        blocks=np.array(sorted(by))
        counts=np.array([[len(by[b])]+[len(ref[2].get(b,())) for ref in refs] for b in blocks])
        take=(counts>=[100,300,300]).all(axis=1)
        retained=blocks[take]
        parts=[]
        y=None
        i=0
        for first in range(0,len(retained),BATCH):
            chunk=retained[first:first+BATCH]
            def build():
                nonlocal y
                if y is None:
                    y=apertures(name,ids)
                return stack([region(b,by[b],tab,old,refs,y,(SEED,list(SAMPLES).index(name),int(b)))
                              for b in chunk])
            part=cached(BASE/name/f'block_{first:04d}.npz',signature(stamp,chunk),build)
            np.testing.assert_array_equal(part['block'],chunk)
            parts.append(part)
            if y is not None:
                i+=len(chunk)
                print(name,first+len(chunk),'/',len(retained),'elapsed',round(monotonic()-start,1),flush=True)
        if not parts:
            raise ValueError('insufficient support')
        z={key1:np.concatenate([t[key1] for t in parts]) for key1 in parts[0]}
        np.testing.assert_array_equal(z['nt'][:,0],counts[take,0])
        np.testing.assert_array_equal(z['nr'],counts[take,1:])
        np.testing.assert_allclose(z['gram'][:,:,BASIS.index('one'),BASIS.index('one')],z['nt'])
        good=z['degenerate']==0
        info=dict(counts=counts,block=blocks,take=take,usable=good)
        z={k1:u[good] for k1,u in z.items()}
        print(name,len(z['block']),'cells',z['nt'].sum(axis=0),'targets, new regions',i,flush=True)
        yield name,z,info


if __name__=='__main__':
    for _ in collect():
        pass
