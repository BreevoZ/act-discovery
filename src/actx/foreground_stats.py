"""Z5c. Paired foreground and depth contrasts with shared geographic influences."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import foreground_pairs as f,dipole_regions as r
from .selection_optical import area
from .compact import write_csv
from .inference import holm

REGIONS=['one','two','deep']
MAIN=[(.2,1.),(1.,3.)]
OTHER=[(3.,10.),(.2,3.),(10.,15.)]
FINE=list(zip(f.EDGES[:13],f.EDGES[1:14]))
NAMES=['matched','other','difference']


def pooled(selection,cap,root=f.ROOT):
    members=[]
    for c in f.CAPS if cap=='both' else [cap]:
        with np.load(root/(c+'.npz'),allow_pickle=False) as z:
            members.append(tuple(z[selection+'_'+k] for k in ('block','tile','n','sums')))
    blocks,tiles,n,sums=[np.concatenate(v,axis=0) for v in zip(*members)]
    b,i=np.unique(blocks,return_inverse=True)
    v=np.zeros((len(b),3,*sums.shape[1:]))
    counts=np.zeros((len(b),3),int)
    np.add.at(v,(i,np.minimum(tiles,3)-1),sums)
    np.add.at(counts,(i,np.minimum(tiles,3)-1),n)
    return b,counts,v


def kernel(q,scale,sample):
    # [..., foreground status, inner vs local reference, measured channel]
    if sample=='random':
        v=scale*q[...,0,0]/q[...,1,0]-1.
    elif sample=='raw':
        v=scale*q[...,0,1]/q[...,1,1]-1.
    else:
        k=f.SAMPLES.index(sample)
        v=q[...,0,k]*q[...,1,0]/(q[...,0,0]*q[...,1,k])-1.
    return np.concatenate([v,(v[...,0]-v[...,1])[...,None]],axis=-1)


def contrast(v,lo,hi,sample,outer=(15.,24.)):
    def total(x,y):
        j,k=np.searchsorted(f.EDGES,[x,y])
        if f.EDGES[j]!=x or f.EDGES[k]!=y or j>=k:
            raise ValueError('bad angular window')
        return v[:,:,:,j:k,:].sum(axis=3)
    q=np.stack([total(lo,hi),total(*outer)],axis=-2)
    s=q.sum(axis=0)
    scale=area(*outer)/area(lo,hi)
    with np.errstate(divide='raise',invalid='raise'):
        y=kernel(s,scale,sample)
        # The reference arm is nonzero. Complex step uses a smooth rational function.
        h=kernel(s+1.e-20j*q,scale,sample).imag*1.e20
        j=kernel(s-q,scale,sample)
    np.testing.assert_allclose(h.sum(axis=0),0.,atol=2.e-12)
    return y,h,j


def estimates(root=f.ROOT):
    for sel,cap in [('main','both'),('tight','both'),('loose','both'),('main','ngc'),('main','sgc')]:
        blocks,n,v=pooled(sel,cap,root)
        focus=sel=='main' and cap=='both'
        for lo,hi in MAIN+OTHER+(FINE if focus else []):
            coarse=(lo,hi) in MAIN+OTHER
            for sample in (['high','raw','weight','low','random'] if coarse or focus else ['high']):
                if not focus and sample not in ['high','raw','random']:
                    continue
                y,h,j=contrast(v,lo,hi,sample)
                base=dict(selection=sel,cap=cap,channel=sample,lo=lo,hi=hi)
                for k,label in enumerate(REGIONS):
                    ix=n[:,k]>0
                    info=dict(**base,depth=label,pairs=n[:,k].sum())
                    yield from r.measure(info,NAMES,y[k],h[ix,k],blocks[ix],j[ix,k],False)
                ix=(n[:,0]+n[:,2])>0
                info=dict(**base,depth='one_minus_deep',pairs=n[ix][:,[0,2]].sum())
                geo=focus and (lo,hi) in MAIN and sample=='high'
                yield from r.measure(info,NAMES,y[0]-y[2],h[ix,0]-h[ix,2],blocks[ix],j[ix,0]-j[ix,2],geo)


def report(root,filename,primary):
    table=pd.DataFrame(estimates(root))
    main=(table.selection=='main')&(table.cap=='both')&(table.channel=='high')&(table.width==6)
    window=((table.lo==.2)&(table.hi==1))|((table.lo==1)&(table.hi==3))
    ix=main&window&(table.depth=='one_minus_deep')&(table.field=='difference')
    assert ix.sum()==2
    table.loc[ix,'tail']=student.cdf(table.t[ix],table.regions[ix]-1)
    if primary:
        table.loc[ix,'holm']=holm(table['tail'][ix])
    write_csv(f.vd.OUT/filename,table)
    print(table.loc[main&window&(table.field=='difference'),
                ['lo','hi','depth','pairs','value','se','t']+(['holm'] if primary else [])].to_string(index=False))


if __name__=='__main__':
    f.run()
    report(f.ROOT,'foreground_profiles.csv',primary=True)
