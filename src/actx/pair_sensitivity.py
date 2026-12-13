"""Z16a sensitivity of the projection to mark, cap, depth, binning and sky split."""
from time import monotonic
import numpy as np
import pandas as pd
from . import pair_projection as p
from .compact import write_csv

cm,d,g=p.cm,p.d,p.g
KEY=['pred_sign','res_sign','pressure','pred_pressure','res_pressure']


def variants(a):
    for col,name in [(2,'main'),(1,'cib'),(3,'triple'),(0,'tsznull')]:
        yield name,dict(col=col),['survey','angles']
    yield 'half_step',dict(step=62.5),['survey','angles']
    yield 'phase',dict(phase=.5),['survey','angles']
    pure=a.groupby('block').north.transform('nunique').values==1
    for cap,label in [(True,'ngc'),(False,'sgc')]:
        yield label,dict(mask=pure&(a.north.values==cap)),['survey','angles']
    single=a.tile.values%10==1
    for test,label in [(single,'tile1'),(~single,'tile2plus')]:
        yield label,dict(mask=test),['angles']


def experiments(data):
    ref=data[-1]
    for name,opts,which in variants(data[0]):
        obj=p.observed(data,**opts)
        z=p.fits(obj,ref,which=which)
        yield name,z,obj
        if name=='main':
            yield 'fine_angle',p.fits(obj,ref,nb=g.FINE,which=which),obj
            for fold in range(1,6):
                yield 'split'+str(fold),p.fits(obj,ref,index=fold,which=which),obj
        del obj,z


def check(z):
    v=pd.read_csv(d.OUT/'pair_projection_values.csv')
    for (reference,band),e in z.items():
        x=v.loc[(v.reference==reference)&(v.band==band)].set_index('quantity').loc[e.names]
        np.testing.assert_allclose(e.value,x.value,atol=1.e-11)
        np.testing.assert_allclose(np.sqrt(np.diag(cm.covariance(e)[0])),x.se,atol=1.e-11)


def run():
    start=monotonic()
    counts=[]
    fits=[]
    changes=[]
    for name,z,a in experiments(p.load()):
        if name=='main':
            check(z)
            base=z
        for i,band in enumerate(p.BANDS):
            counts.append(dict(variant=name,band=band,regions=len(a.sky.block),population=len(a.marks.ix),
                 quartets=a.sky.count.sum(),edges=len(a.left),**dict(zip(g.STATS,a.total[:,i].sum(axis=0)))))
        for (ref,band),e in z.items():
            key=dict(variant=name,reference=ref,band=band)
            fits.extend(cm.describe(e,key))
            if name!='main' and name!='tsznull':
                change=p.difference(e,base[ref,band],KEY)
                changes.extend(cm.describe(change,key))
        if name=='ngc' or name=='tile1':
            first=z
        elif name=='sgc' or name=='tile2plus':
            for (ref,band),e in z.items():
                label='ngc_minus_sgc' if name=='sgc' else 'tile1_minus_other'
                key=dict(variant=label,reference=ref,band=band)
                changes.extend(cm.describe(p.difference(first[ref,band],e,KEY),key))
        print(name,round(monotonic()-start,1),flush=True)
    for name,rows in [('counts',counts),('values',fits),('changes',changes)]:
        write_csv(d.OUT/f'pair_sensitivity_{name}.csv',pd.DataFrame(rows))


if __name__=='__main__':
    run()
