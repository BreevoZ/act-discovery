"""Z17c. Same-radius comparison and an explicit two-component selection ambiguity."""
import numpy as np
import pandas as pd
from . import velocity_shape_coarse as co
from .inference import holm
from .compact import write_csv

a,s=co.a,co.s
d=a.d
# Illustrative, chosen after seeing the Z1 and Z2 mean and signed channels.
FIRST=-.18
SECOND=.11
RATIO=.4
SEED=77095


def gain_matrix(alpha=FIRST,beta=SECOND,r=RATIO):
    # Channel vectors (-1,0) and (r,1). T has zero response to component one.
    return np.array([[alpha,r*(beta-alpha)],[0.,beta]])


def tilt(q,target):
    """Positive relative weights with a prescribed first signed response."""
    z=np.sign(q)
    h=z-z.mean()
    coefficient=(target-q.mean())/(q@h/len(q))
    w=1.+coefficient*h
    if not np.isfinite(w).all() or w.min()<=0.:
        raise ValueError('infeasible gain')
    np.testing.assert_allclose([w.mean(),q@w/len(q)],[1.,target],atol=1.e-11)
    return w


def witnesses(tag='lrg'):
    cat=d.vd.sample(tag)
    proxy=d.vp.load(tag,cat)['score'][:,0]
    for part in d.PARTS:
        q=proxy if part=='all' else proxy[cat.strict.to_numpy()]
        for j,gain in enumerate([FIRST,SECOND]):
            w=tilt(q,gain)
            yield dict(tag=tag,part=part,component=j+1,gain=gain,ratio=RATIO,
                 mean_q=q.mean(),mean_abs_q=np.mean(abs(q)),weight_min=w.min(),weight_max=w.max(),
                 relative_rms=w.std(),q_weight=q@w/len(q))


def one(raw,n,seed,draws):
    u,h,c=a.moments(n,raw)
    model=a.pr.Profile(u,c)
    result,arcs=model.test(len(n))
    check=s.supremum(raw,draws,seed,exhaustive=len(n)<=16)
    return dict(**result,**check)


def counter(raw,n,seed,draws):
    signed=raw[:,0]
    predicted=gain_matrix()@raw[:,1]
    mismatch=(signed-predicted).reshape(len(raw),-1)
    v,h,c=a.moments(n,mismatch[:,None,:])
    test=a.pr.zero(v[0],c,len(n))
    signs=s.point(mismatch,draws,seed,exhaustive=len(n)<=16)
    details=[]
    for j,r in enumerate(d.RADII):
        for m,name in enumerate(['B','T']):
            x=signed[:,m,j].sum()/n.sum()
            y=predicted[:,m,j].sum()/n.sum()
            k=m*len(d.RADII)+j
            np.testing.assert_allclose(x-y,v[0,k],atol=1.e-12)
            details.append(dict(radius=r,field=name,signed=x,model=y,residual=x-y,se=np.sqrt(c[k,k])))
    return dict(**test,**signs,first=FIRST,second=SECOND,ratio=RATIO),details


def final(a):
    rows=[]
    for part in d.PARTS:
        for r in d.RADII:
            t=a[(a.part==part)&(a.radius==r)]
            if len(t)!=9:
                raise ValueError('area grid')
            rows.append(dict(part=part,radius=r,hot_max=t.p.max(),sign_max=t.p_high.max(),
                             sign_min=t.p_low.min(),max_width=t.loc[t.p_high.idxmax(),'width']))
    v=pd.DataFrame(rows)
    for name in ('sign','hot'):
        v[name+'_holm']=v.groupby('part')[name+'_max'].transform(lambda x:holm(x.values))
    return v


def run():
    z=d.load('lrg')
    out=[]
    mixes=[]
    details=[]
    for part in d.PARTS:
        for width,offset in a.GEO:
            _,n,x=co.raw_sums(z,part,width,offset)
            seed=SEED+int(100*width+offset)
            draws=32767 if width==6. else 8191
            key=dict(part=part,width=width,offset=offset,seed=seed,n=n.sum(),exact=len(n)<=16)
            for j,r in enumerate(d.RADII):
                row=one(x[:,:,:,j],n,seed,draws)
                out.append(dict(**key,radius=r,**row))
            model,det=counter(x,n,seed,draws)
            mixes.append(dict(**key,**model))
            if width==6.:
                details.extend(dict(part=part,**row) for row in det)
            print(part,width,offset,'mix Q',round(model['q'],3),flush=True)
    tab=pd.DataFrame(out)
    by=['part','width','offset']
    tab['adj_sign']=tab.groupby(by).p_high.transform(lambda x:holm(x.values))
    tab['adj_hot']=tab.groupby(by).p.transform(lambda x:holm(x.values))
    v=final(tab)
    print(v.to_string(index=False))
    for name,table in [('radii',tab),('persistent',v),('mixture',mixes),
                       ('counter',details),('tilt',list(witnesses()))]:
        write_csv(a.OUT/f'velocity_shape_{name}.csv',pd.DataFrame(table))


if __name__=='__main__':
    run()
