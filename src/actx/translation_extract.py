"""Z39. Aggregate across the Cartesian product of mask cuts and detection tags."""
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from . import translation_sources as t, coverage_model as v, translation_seam as seam
from .compact import signature

mt,e,p,c=t.mt,t.e,t.p,t.c
BASE=p.survey.BASE/'translated'
DESIGNS=['main','compose','strict']
OLD=[v.DESIGNS.index(k) for k in DESIGNS]
CHECK={'matched':'act_near','other':'act_other_near','xmatch':'x_near','xother':'x_other_near'}
BATCH=4
CHUNK=12000


def rules(test):
    """Expose Z38 as the first row before requiring a full common footprint."""
    old=(test[:,0]>0.)&(test[:,2]>0.)
    prior=test[:,mt.DIM]
    same=(test[:,1:2]>0.)&(test[:,2:mt.DIM]>0.)
    shifted=test[:,mt.DIM+1:]
    def select(f):
        return np.column_stack([old&(prior>=f),same&(shifted>=f)])
    return old,same,select(.8),select(.95)


def weight(tab,area,main,strict):
    q=tab.q.values
    ref=(tab.list_id.values>0)*q
    a=main&area[:,None]
    b=strict&area[:,None]
    key=2*np.floor(tab.z.values*20.).astype(int)+(tab.kind.values%10>=3)
    numerator=np.stack([np.bincount(key,w*ref) for w in b.T],axis=1)
    total=np.stack([np.bincount(key,w*ref) for w in a.T],axis=1)
    if (numerator>total+1.e-10).any():
        raise ArithmeticError('retention')
    frac=np.divide(numerator,total,where=total>0.,out=np.zeros_like(total))
    mid=a*frac[key]
    np.testing.assert_allclose(ref@mid,ref@b,rtol=2.e-11,atol=2.e-9)
    return np.stack([a,mid,b],axis=-1)


def moments(tab,area,main,strict,sky,optical,counts,prod):
    w=weight(tab,area,main,strict)
    z=w.reshape(len(tab),-1)*tab.q.values[:,None]
    identity=(tab.list_id.values[:,None]==np.arange(3)).astype(float)
    ref=.5*(tab.list_id.values!=0.)
    def stack(x):
        return x.reshape(w.shape[1:]+x.shape[1:])
    def sums(values,source=z):
        val=source.T@values.reshape(len(tab),-1)
        return val.reshape(w.shape[1:]+values.shape[1:])
    return dict(n=stack((z>0.).T.astype(float)@identity).astype(int),q=sums(identity),
         q2=sums(identity,z*z),z=sums(identity*tab.z.values[:,None]),
         deep=sums(identity*(tab.kind.values[:,None]%10>=3)),
         t=sums(optical),counts=sums(counts),l=sums(sky,z*ref[:,None]),x=sums(prod))


def integrals(tab,ref,det,audit):
    n=len(tab)
    opt=np.zeros((n,2,3))
    count=np.zeros_like(opt)
    sky=np.zeros((n,len(t.FIELDS),len(t.TAGS),3))
    for i in range(0,n,CHUNK):
        idx=slice(i,i+CHUNK)
        rows=tab.iloc[idx]
        opt[idx],count[idx]=e.optical(rows,ref)
        sky[idx]=t.labels(rows,det)
    error=-1.
    if audit:
        j=int(np.argmax(abs(sky).sum(axis=(1,2,3))))
        error=abs(sky[j]-t.direct(tab.iloc[[j]],det)).max()
        if error>1.e-11:
            raise ArithmeticError(('detections',error))
    prod=np.einsum('nwi,nfvi->nwfv',opt@e.al.TRACE,sky)
    return sky,opt,count,prod,error


def region(inputs,ref,det,anchors,index,block,audit):
    tab=anchors.iloc[index[block]]
    pos,dec0,raw=mt.patch(inputs[0],inputs[3],tab.ra.values,tab.dec.values,tab.chi.values)
    test=mt.evaluate(pos,tab.chi.values,dec0,raw)
    old,same,main,strict=rules(test)
    np.testing.assert_array_equal(old,tab.fixed.values)
    geo=-1.
    if audit:
        points=[int(np.argmin(test[:,mt.DIM])),int(np.argmax(test[:,1]))]
        geo=max(abs(mt.direct(pos[j],tab.chi.values[j],dec0,raw)-test[j]).max() for j in points)
        if geo>5.e-11:
            raise ArithmeticError(('direct spheres',geo))
    if (main[:,1] & ~main[:,0]).any() or (strict[:,1]&~strict[:,0]).any():
        raise ValueError('base nesting')
    # Selection index 0 reproduces the historical Z38 sample with its original veto.
    # Positions 1..7 all use the independently checked native caps, including the zero shift.
    main[:,0]&=tab.previous.values
    strict[:,0]&=tab.previous.values
    del raw
    use=main.any(axis=1)
    a=tab.loc[use]
    if not len(a):
        raise ValueError(('no anchors',block))
    sky,opt,count,prod,error=integrals(a,ref,det,audit)
    locations=[np.ones(len(a),bool),e.west.west(a)]
    data=p.stack([moments(a,place,main[use],strict[use],sky,opt,count,prod)
              for place in locations])
    trace=np.abs(test[:,mt.DIM:,None]-np.array([.8,.95]))
    ident=(tab.list_id.values[:,None]==np.arange(3)).astype(int)
    return dict(block=block,n_input=ident.sum(axis=0),n_common=ident.T@test[:,1],
        central=same.T.astype(int)@ident,audit=np.array([geo,error]),ties=(trace<3.e-12).sum(),
        **data)


def validate(z,original):
    np.testing.assert_array_equal(z['block'],original['block'])
    if not all(np.isfinite(y).all() for y in z.values()):
        raise ArithmeticError('invalid summary')
    n,q=z['n'],z['q']
    if ((n[...,2,:]>n[...,0,:]).any() or (q<0.).any()
        or (n[:,1]>n[:,0]).any() or (q*q>n*z['q2']+1.e-5).any()
        or (z['n_common']>z['n_input']).any() or (z['central']>z['n_common'][:,None]).any()
        or (n[:,0,1:,0,:]>z['central']).any()):
        raise ArithmeticError('eligibility')
    np.testing.assert_allclose(q[...,1,1:].sum(axis=-1),q[...,2,1:].sum(axis=-1),
                              rtol=1.e-10,atol=5.e-9)
    def prior(k):
        return np.take(original[k],OLD,axis=2)
    np.testing.assert_array_equal(n[:,:,0],prior('n'))
    diff=[]
    for key,old in [('q','norm'),('q2','norm2'),('z','z'),('deep','deep'),
                    ('t','optical'),('counts','counts')]:
        pred=prior(old)
        if key in ['t','counts']:
            pred=pred.sum(axis=3)
        value=z[key][:,:,0]
        np.testing.assert_allclose(value,pred,rtol=1.e-9,atol=2.e-8)
        diff.append(abs(value-pred).max())
    l=.5*prior('sky')[:,:,:,1:].sum(axis=3)
    product=prior('product').sum(axis=3)
    for key,near in CHECK.items():
        j=t.FIELDS.index(key)
        for col,field in enumerate([key,near]):
            h=e.FIELDS.index(field)
            for value,ref in [(z['l'][:,:,0,:,j,col],l[...,h,:]),
                              (z['x'][:,:,0,:,:,j,col],product[...,h])]:
                np.testing.assert_allclose(value,ref,rtol=1.e-9,atol=2.e-8)
                diff.append(abs(value-ref).max())
    return np.max(diff)


def version(cat,blocks):
    return signature(Path(__file__),Path(t.__file__),Path(mt.__file__),
          Path(mt.__file__).with_suffix('.cpp'),Path(v.__file__),e.version(cat,blocks),
          Path(seam.__file__),Path(seam.fixed.__file__),
          mt.OFFSETS,mt.PIXELS,mt.CENTRAL,mt.WIDE,t.FIELDS,DESIGNS,OLD,BATCH,CHUNK)


def compatible_key(path,stamp,start,group):
    """Only the completed prefix from the original, stricter all-identities check."""
    key=signature(stamp,group)
    if start>=64 or not path.exists():
        return key
    with np.load(path,allow_pickle=False) as z:
        recorded=str(z['version'])
    if recorded==key:
        return key
    file=Path(__file__).resolve().parents[2]/'research'/'translation_resume.json'
    entry=json.loads(file.read_text())
    if (stamp!=entry['to'] or start+len(group)>entry['completed'] or
            signature(entry['from'],group)!=recorded):
        raise ValueError('unrecognized partial checkpoint')
    return recorded


def collect(read_only=False):
    start=monotonic()
    original,_=e.collect(read_only=True)
    blocks=original['block']
    cat=p.d.cp.Catalogs.read()
    stamp=version(cat,blocks)
    paths=[BASE/f'{k:04d}.npz' for k in range(0,len(blocks),BATCH)]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('run translation_extract first')
        p.survey.pr.check_inputs(['mask4','sources4','inpaint4'])
        mt.native()
        p.grid.native()
    data=None
    parts=[]
    with p.s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=4) as pool:
        for j,path in enumerate(paths):
            sl=slice(j*BATCH,(j+1)*BATCH)
            group=blocks[sl]
            pivot={k:v[sl] for k,v in original.items()}
            def build():
                nonlocal data
                if data is None:
                    a,idx,ref=t.assemble(inputs[0],original)
                    seam.attach(inputs,a)
                    data=ref,list(t.detections(inputs,cat)),a,idx
                    print('translation preparation',round(monotonic()-start,1),flush=True)
                def job(block):
                    return region(inputs,*data,block,block==group[0])
                z=p.stack(list(pool.map(job,group)))
                diff=validate(z,pivot)
                print('translated',sl.stop,len(blocks),round(monotonic()-start,1),
                   'audit',diff,'common',z['n_common'].sum(),'ties',z['ties'].sum(),flush=True)
                return z
            parts.append(p.cached(path,compatible_key(path,stamp,sl.start,group),build))
    z={k:np.concatenate([part[k] for part in parts]) for k in parts[0]}
    return z,validate(z,original)


if __name__=='__main__':
    z,diff=collect()
    print('coverage reference',diff,'audits',z['audit'].max(axis=0),
          'common',z['n_common'].sum(axis=0),'ties',z['ties'].sum())
