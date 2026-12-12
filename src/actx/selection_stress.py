"""W4c. Angular selection × spectroscopic label injections and protection on actual survey classes."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
from astropy.io import fits
import numpy as np
import pandas as pd
from .class_graph import native,calculate,send
from .conditional_data import raw,cells,weights,FOLDER
from .repeat_forecast import SAMPLES,atomic
from .repeat_measure import load
from .proximity import xyz
from .edge_fields import concat

EPS=np.array([0.,.15,.30])
ORDER=['strips','tile','observed']
SEED=9842051


def table(tag,random):
    parts=[]
    lo,hi,_=SAMPLES[tag]
    for cap in ['ngc','sgc']:
        with fits.open(raw(tag+'_'+cap+('_random' if random else '')),memmap=True) as hdul:
            d=hdul[1].data
            v=np.asarray(d['Z'],float)
            k=(v>lo)&(v<hi)&(d['WEIGHT']>0.)
            part=pd.DataFrame(dict(z=v[k],ra=np.array(d['RA'][k],float),dec=np.array(d['DEC'][k],float)))
            if not random:
                nt=np.minimum(np.array(d['NTILE'][k],int),4)
                part['tile']=nt+10*(d['PHOTSYS'][k]=='N').astype(int)
                part['observed']=part.tile+20*(d['FRAC_TLOBS_TILES'][k]>=.9).astype(int)
            parts.append(part)
    frame=pd.concat(parts,ignore_index=True)
    frame['strips']=np.floor((frame.dec+90.)/1.5).astype(int)%2
    frame['block']=cells(frame)
    return frame


def path(tag,random):
    return FOLDER/f'selection_stress_{tag}_{int(random)}.npz'


def case(frame,n,block,random):
    rng=np.random.default_rng([SEED,int(block)])
    count=len(frame)
    if random:
        if count<n:
            return None
        frame=frame.iloc[rng.choice(count,n,replace=False)]
    else:
        assert count==n
    pos=xyz(frame.ra.values,frame.dec.values)
    u=np.log1p(frame.z.values)
    t=np.cos(2.*np.pi*u/.05)
    names=ORDER[:1] if random else ORDER
    classes=frame[names].to_numpy(int)
    items=[np.arange(n)]
    if random:
        assignment=2*classes[:,0]-1
        # Identical random pairing, uniform orientation variate and within-class shuffle at all amplitudes.
        for eps in EPS:
            items.append(send(assignment,t,eps,np.random.default_rng([SEED,int(block),19])))
    v=calculate(pos,u,classes,t,np.column_stack(items))
    return dict(block=block,count=count,n=n,**concat(v))


def run(tag,random,workers=5):
    start=monotonic()
    native()
    f=load(tag)
    frame=table(tag,random)
    groups=frame.groupby('block').indices
    index=f['block']
    def one(k):
        b=index[k]
        if b not in groups and random:
            return None
        return case(frame.iloc[groups[b]],f['n'][k],b,random)
    rows=[]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for k,r in enumerate(pool.map(one,range(len(index)))):
            if r is not None:
                rows.append(r)
            if k==0 or (k+1)%75==0:
                print(tag,random,k+1,len(rows),round(monotonic()-start,1),flush=True)
    y=concat(rows)
    if not random:
        scores=load(tag,'scores')
        np.testing.assert_equal(index,y['block'])
        np.testing.assert_allclose(y['raw'][:,0,:,0],scores['signal'][:,1],atol=3.e-10,rtol=3.e-10)
        np.testing.assert_allclose(y['variance'][:,0],f['V'][:,1],atol=1.e-12)
    atomic(path(tag,random),names=ORDER[:1] if random else ORDER,epsilon=EPS if random else [],**y)
    print(tag,random,len(rows),y['n'].sum(),y['drift'].max(),round(monotonic()-start,1),flush=True)


if __name__=='__main__':
    run('lrg',True)
    run('lrg',False)
    run('elg',False)

