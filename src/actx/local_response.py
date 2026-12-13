"""Regional ratios and contrasts at fixed numbers in explicit assignment strata."""
import numpy as np
import pandas as pd
from . import dipole_regions as r

SCHEMES=['unit','published','exact','tiled','narrow','region','five']


def strata(d,scheme='exact'):
    """Return C/<C>, population of each stratum, informative memberships and IDs."""
    cols=[d.block.values,d.tracer.values]
    if scheme!='region':
        cols.extend([d.north.values,d.ntile.values,np.floor(d.z.values*(20 if scheme=='narrow' else 10))])
        if scheme!='tiled':
            cols.append(d.fraction.values)
    h=pd.DataFrame(dict(enumerate(cols))).groupby(list(range(len(cols))),sort=False).ngroup().values
    count=np.bincount(h)
    c=d.C.values
    avg=np.bincount(h,c)/count
    v=c/avg[h]
    active=np.bincount(h,(c-avg[h])**2)>1.e-12
    np.testing.assert_allclose(np.bincount(h,v),count,rtol=2.e-11)
    return v,count[h],active[h],h


def contrasts(d,data,part='all',schemes=SCHEMES,minimum=r.MIN):
    """Sums per geographic cell and survey. Use only eligible centers in d."""
    if not len(d):
        return
    assert len(d)==len(next(iter(data.values())))
    keys=list(data)
    values=np.column_stack(list(data.values()))
    if not np.isfinite(values).all() or not (d.weight.values>0).all():
        raise ValueError('nonfinite observables or invalid weights')
    b=d.block.values*10+d.tracer.values
    codes,j=np.unique(b,return_inverse=True)
    n=np.bincount(j)
    keep=n>=minimum
    if not keep.any():
        return
    def pack(scheme,w,exposure,count,active,nb):
        sums=np.column_stack([np.bincount(j,values[:,k]*w,minlength=len(n)) for k in range(len(keys))])
        sel=(count>=minimum)&keep
        if not sel.any():
            return
        frame=pd.DataFrame(sums[sel]/exposure[sel,None],columns=keys)
        norm=np.bincount(j,w*w)
        frame=frame.assign(block=codes[sel]//10,survey=np.array(r.TAGS)[codes[sel]%10],
                        part=part,scheme=scheme,n=count[sel],exposure=exposure[sel],
                        variable=np.bincount(j,active)[sel].astype(int),strata=nb[sel].astype(int),
                        weight_sq=norm[sel])
        yield frame
    zero=np.zeros(len(d))
    for scheme in schemes:
        if scheme in ('unit','published'):
            w=d.weight.values if scheme=='published' else np.ones(len(d))
            yield from pack(scheme,w,np.bincount(j,w),n,zero,np.zeros(len(n)))
        else:
            w,size,active,h=strata(d,scheme)
            sel=size>=5 if scheme=='five' else np.ones(len(d),bool)
            count=np.bincount(j,sel.astype(int)).astype(int)
            nb=np.rint(np.bincount(j,sel/size))
            # For difference estimates the denominator is the number of centers.
            yield from pack(scheme,(w-1.)*sel,count,count,active&sel,nb)


def parts(d,values,schemes=SCHEMES):
    for part,take in [('all',np.ones(len(d),bool)),('ngc',d.north.values),('sgc',~d.north.values),
                      ('high_z',d.z.values>np.array(list(r.g.PIVOT.values()))[d.tracer.values]),
                      ('low_z',d.z.values<=np.array(list(r.g.PIVOT.values()))[d.tracer.values])]:
        yield from contrasts(d.loc[take],{k:x[take] for k,x in values.items()},part,
                             schemes if part=='all' else ['unit','published','exact'])


def estimate(data,fields,geo=()):
    """Aggregate whole geographic cells, preserving paired weight covariances."""
    for (tag,part),d in data.groupby(['survey','part']):
        base=d[d.scheme=='unit'].sort_values('block')
        if len(base)<3:
            continue
        if base.block.duplicated().any():
            raise ValueError('duplicated unit cells')
        y0,h0,j0=r.location(base[fields].values,base.exposure)
        for scheme,a in d.groupby('scheme'):
            a=a.sort_values('block')
            if len(a)<3:
                continue
            if a.block.duplicated().any():
                raise ValueError('duplicated cells')
            y,h,j=r.location(a[fields].values,a.exposure)
            key=dict(survey=tag,part=part,contrast=scheme,n=a.n.sum(),
                     variable=a.variable.sum(),strata=a.strata.sum())
            yield from r.measure(key,fields,y,h,a.block,j,False)
            if part=='all' and scheme=='exact' and len(geo):
                i=[fields.index(k) for k in geo]
                for row in r.measure(key,geo,y[i],h[:,i],a.block):
                    if row['width']!=6:
                        yield row
            if scheme=='published':
                np.testing.assert_equal(a.block.values,base.block.values)
                np.testing.assert_equal(a.n.values,base.n.values)
                yield from r.measure(dict(key,contrast='change'),fields,y-y0,h-h0,a.block,j-j0,False)
