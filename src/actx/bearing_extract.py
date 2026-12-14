"""Z40. Predict a nearby-detection tag at fixed anchor, separation and redshift."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from . import translation_model as m,bearing_caps as g
from .compact import signature

t,ex,e=m.t,m.ex,m.e
p,c=ex.p,ex.c
BASE=p.survey.BASE/'bearing'
BATCH=3
EDGES=np.array([3.,5.,8.,12.,18.,np.inf])
RINGS=len(EDGES)-1
S=m.SHIFTS
F=len(t.FIELDS)
# For the exploratory separation split retain three tag projections at each
# gate: the true position, mean of the nonzero displacements and matched shift.
MODES=['original','displaced','diagonal']
LABELS=['observed','predicted']


def ragged(tab,pos,source):
    centers=c.points(tab.ra.values,tab.dec.values)
    radius=t.al.RADII[-1]/tab.chi.min()
    z=cKDTree(centers).sparse_distance_matrix(source.tree,radius,output_type='ndarray')
    i,j=z['i'],z['j']
    chi=tab.chi.values[i]
    h=p.r.b.INNER*chi**2
    d2=(z['v']*chi)**2
    good=(d2>=h)&(d2<t.al.RADII[-1]**2)
    i,j=i[good],j[good]
    h,d2=h[good],d2[good]
    r=2.*np.arcsin(z['v'][good]*.5)
    band=np.searchsorted(EDGES,r/g.mt.c.ARCMIN,side='right')-1
    if (band<0).any() or (band>=RINGS).any():
        raise ValueError('outside angular bins')
    ratio=(d2[:,None]-h[:,None])/(t.al.RADII[None,:]**2-h[:,None])
    k=np.searchsorted(t.al.BINS,ratio,side='right')-1
    coeff=np.where(k>=4,0.,e.H[np.minimum(k,4)]*np.where(k==1,.5,1.))
    # West and north tangent vectors at this anchor.
    ra=np.deg2rad(tab.ra.values[i])
    lat=np.deg2rad(tab.dec.values[i])
    x,y,z=source.tree.data[j].T
    across=x*np.sin(ra)-y*np.cos(ra)
    up=z*np.cos(lat)-(x*np.cos(ra)+y*np.sin(ra))*np.sin(lat)
    circles=np.column_stack([pos[i],r,np.arctan2(up,across)])
    same=abs(tab.z.values[i]-source.z[j])<.03*(1.+tab.z.values[i])
    cuts=[same,same&source.clean[j],~same] if source.start==0 else [same,~same]
    return i,j,band,coeff,circles,cuts


def combine(q,values,tags):
    # Pair selection weight q [pairs,area,gate,design], five optical or
    # reference entries and a vector of tags independent of the gate.
    n=len(q)
    s=q.reshape(n,2*S*3).T@(values[:,:,None]*tags[:,None,:]).reshape(n,5*(1+2*S))
    return s.reshape(2,S,3,5,1+2*S)


def project(x):
    # [area,gate,design,entry,all + 7 observed + 7 predicted].
    z=x[...,1:].reshape(2,S,3,5,2,S)
    diag=np.moveaxis(np.diagonal(z,axis1=1,axis2=-1),-1,1)
    return np.stack([z[...,0],z[...,1:].mean(axis=-1),diag],axis=-1)


def evaluate(out,tab,pos,d,mask,source,opt,w):
    i,j,b,coeff,circles,cuts=ragged(tab,pos,source)
    if not len(i):
        return np.zeros(4)
    fractions,hits=g.integrate(mask,d,circles)
    np.testing.assert_array_equal(hits,source.tags[j,1:])
    # Independent all-pixel cap union for one fractional and one generic ring.
    how=fractions*(1.-fractions)
    test=np.unique([int(np.argmax(how.sum(axis=-1))),len(i)//2])
    err=0.
    for k in test:
        val,flags=g.reference(mask,d,circles[k])
        np.testing.assert_array_equal(flags,hits[k])
        err=max(err,abs(val-fractions[k]).max())
    if err>1.e-9:
        raise ArithmeticError(('direct cap union',err))
    tags=np.column_stack([np.ones(len(i)),hits,fractions])
    v=np.column_stack([coeff*(.5*(tab.list_id.values[i]!=0.))[:,None],
                             np.einsum('nwi,ni->nw',opt[i],coeff)])
    for f,keep in enumerate(cuts):
        z=source.start+f
        for l in range(RINGS):
            rows=np.flatnonzero(keep&(b==l))
            if not len(rows):
                continue
            mat=combine(w[i[rows]],v[rows],tags[rows])
            out['total'][:,:,:,z]+=mat
            out['angular'][:,:,:,z,l]=project(mat)
            out['pairs'][z,l]=len(rows)
    return np.array([len(j),len(test),err,np.count_nonzero(how)])


def region(inputs,ref,det,anchors,index,block):
    tab=anchors.iloc[index[block]]
    pos,d,mask,test=g.patch(inputs[0],inputs[3],tab)
    _,_,main,strict=ex.rules(test)
    use=main[:,1:].any(axis=1)
    if not use.any():
        raise ValueError('empty area')
    a=tab.loc[use]
    opt=np.concatenate([e.optical(a.iloc[j:j+ex.CHUNK],ref)[0]
                        for j in range(0,len(a),ex.CHUNK)])
    w=np.stack([ex.weight(a,where,main[use,1:],strict[use,1:])
           for where in [np.ones(len(a),bool),e.west.west(a)]],axis=1)
    w*=a.q.values[:,None,None,None]
    refmask=.5*(a.list_id.values!=0.)
    nq=np.einsum('n,naug->aug',refmask,w)
    h=np.einsum('nwi,naug->augwi',opt,w,optimize=True)
    out=dict(total=np.zeros((2,S,3,F,5,1+2*S)),
          angular=np.zeros((2,S,3,F,RINGS,5,2,len(MODES))),pairs=np.zeros((F,RINGS),int))
    info=[evaluate(out,a,pos[use],d,mask,s,opt@t.al.TRACE,w) for s in det]
    return dict(block=block,h=h,nq=nq,audit=np.array(info),**out)


def bounds(z,reference):
    """Validate every area against the actual-tag moments of Z39."""
    np.testing.assert_array_equal(z['block'],reference['block'])
    if not all(np.isfinite(a).all() for a in z.values()):
        raise ArithmeticError('nonfinite area')
    pairs=z['pairs']
    if (pairs[:,:, :]<0).any() or (pairs[:,1]>pairs[:,0]).any():
        raise ValueError('invalid counts')
    np.testing.assert_array_equal(z['audit'][:,:,0],
                  np.column_stack([(pairs[:,0]+pairs[:,2]).sum(axis=1),pairs[:,3:].sum(axis=(1,2))]))
    tag=z['total'][...,:1+S]
    values=[z['h'],z['nq'],np.swapaxes(tag[...,:3,:],-1,-2),np.moveaxis(tag[...,3:,:],-2,-3)]
    truth=[reference['t'][:,:,1:],.5*reference['q'][:,:,1:,:,1:].sum(axis=-1),
           reference['l'][:,:,1:],reference['x'][:,:,1:]]
    checks=[]
    for value,old in zip(values,truth):
        np.testing.assert_allclose(value,old,rtol=2.e-10,atol=2.e-8)
        checks.append(abs(value-old).max())
    for k in range(F):
        for part,total in zip(z['angular'][:,:,:,:,k],z['total'][:,:,:,:,k]):
            np.testing.assert_allclose(part.sum(axis=3),project(total),rtol=1.e-10,atol=1.e-10)
    return np.array(checks)


def restrict(a,keys):
    i=np.searchsorted(a['block'],keys)
    np.testing.assert_array_equal(a['block'][i],keys)
    return {k:y[i] for k,y in a.items()}


def collect(read_only=False):
    start=monotonic()
    prior,_=ex.collect(read_only=True)
    blocks=m.select(prior,'full')[0]
    if not np.isin(m.select(prior,'west')[0],blocks).all():
        raise ValueError('western footprint')
    original=restrict(prior,blocks)
    cat=p.d.cp.Catalogs.read()
    stamp=signature(Path(__file__),Path(g.__file__),Path(g.__file__).with_suffix('.cpp'),
         Path(m.__file__),ex.version(cat,prior['block']),blocks,EDGES,BATCH)
    paths=[BASE/f'{k:04d}.npz' for k in range(0,len(blocks),BATCH)]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('run bearing_extract first')
        p.survey.pr.check_inputs(['mask4','sources4','inpaint4'])
        g.native()
        g.mt.native()
        p.grid.native()
    data=None
    parts=[]
    with p.s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=BATCH) as pool:
        for j,path in enumerate(paths):
            sl=slice(j*BATCH,(j+1)*BATCH)
            group=blocks[sl]
            pivot={k:v[sl] for k,v in original.items()}
            def build():
                nonlocal data
                if data is None:
                    old,_=e.collect(read_only=True)
                    a,idx,ref=t.assemble(inputs[0],old)
                    data=ref,list(t.detections(inputs,cat)),a,idx
                    print('prepared',round(monotonic()-start,1),flush=True)
                def job(b):
                    return region(inputs,*data,b)
                z=p.stack(list(pool.map(job,group)))
                checks=bounds(z,pivot)
                print('circles',sl.stop,len(blocks),round(monotonic()-start,1),
                  int(z['audit'][:,:,0].sum()),'cap',z['audit'][:,:,2].max(),
                  'Z39',checks.max(),flush=True)
                del z['h'],z['nq']
                # Keep the prediction and the radial partition. Observed matrix
                # totals and optical terms remain available in the Z39 archive.
                z['model']=z.pop('total')[...,1+S:]
                z['checks']=np.broadcast_to(checks[None,:],(len(group),len(checks)))
                return z
            parts.append(p.cached(path,signature(stamp,group),build))
    z={k:np.concatenate([part[k] for part in parts]) for k in parts[0]}
    np.testing.assert_array_equal(z['block'],blocks)
    return z,original


if __name__=='__main__':
    z,_=collect()
    print('queries',z['audit'].sum(axis=0),'max error',z['audit'][...,2].max(),
              'observed',z['checks'].max(axis=0),'pairs',z['pairs'].sum(axis=0))
