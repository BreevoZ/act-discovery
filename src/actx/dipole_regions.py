"""Matched Z3b sample and ratio-of-totals inference for regional diagnostics."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import gradients as g, gradient_stats as gs
from .velocity_stats import groups
from .inference import holm

TAGS=list(g.PIVOT)
CAPS=['all','ngc','sgc']
SPLITS=CAPS+['weight','deep','shallow','high_fraction','low_fraction','low_z','high_z']
MIN=gs.MINIMUM


def centers():
    """Strict Z3b control eligibility with catalog attributes, in original chart order."""
    rows=[]
    for t,tag in enumerate(TAGS):
        d=g.sample(tag)
        foot,clear=g.load(tag,d)
        mask=(foot[:,:g.NEAR]==2)&(clear[:,:g.NEAR]==2)&(np.abs(d.dec.values[:,None])<18.5)
        keep=mask[:,0]&(mask[:,1:].sum(axis=1)>=4)
        a=d.loc[keep,['block','id','north','z','ra','dec','weight','kind','deep']].copy()
        a['tracer']=t
        a['code']=(mask[keep]*(1<<np.arange(g.NEAR))).sum(axis=1)
        rows.append(a)
    full=pd.concat(rows,ignore_index=True)
    ok=full.groupby(['block','tracer']).id.transform('size')>=MIN
    return full.loc[ok].sort_values(['block','tracer'],kind='stable',ignore_index=True)


def eligible(a):
    return (a.code.to_numpy()[:,None]&(1<<np.arange(g.NEAR)))!=0


def chart(block,a):
    d=gs.load(block)
    mask=d['flags']>=2
    use=np.zeros(len(mask),bool)
    for i in range(len(TAGS)):
        good=(d['tracer']==i)&mask[:,0]&(mask[:,1:].sum(axis=1)>=4)
        if good.sum()>=MIN:
            use|=good
    np.testing.assert_array_equal(d['tracer'][use],a.tracer.values)
    np.testing.assert_array_equal(d['id'][use],a.id.values)
    np.testing.assert_array_equal(d['north'][use],a.north.values)
    np.testing.assert_array_equal(d['redshift'][use],a.z.values)
    np.testing.assert_array_equal(mask[use],eligible(a))
    return d['z'][use]


def weights(valid):
    """Rows are normalized to unit center minus local-control average, or all zero."""
    k=valid[:,1:].sum(axis=1)
    good=valid[:,0]&(k>=4)
    w=np.zeros(valid.shape,float)
    w[good,0]=1.
    w[good,1:]=-valid[good,1:].astype(float)/k[good,None]
    return w


def pair(w,y):
    return np.einsum('ij,ij->i',w,y)


def split(a,tag):
    yield 'all',np.ones(len(a),bool)
    yield 'ngc',a.north.values
    yield 'sgc',~a.north.values
    yield 'weight',np.ones(len(a),bool)
    if tag!='cmass':
        yield 'deep',a.deep.values
        yield 'shallow',~a.deep.values
        yield 'high_fraction',a.kind.values>=20
        yield 'low_fraction',a.kind.values<20
    yield 'low_z',a.z.values<=g.PIVOT[tag]
    yield 'high_z',a.z.values>g.PIVOT[tag]


def reduce_frame(a,w,values,splits=SPLITS):
    """Per-region estimates. Splits enforce their own center-count support."""
    raw=np.column_stack(list(values.values()))
    if not np.isfinite(raw).all():
        raise ValueError('nonfinite per-center diagnostic')
    for t,ix in a.groupby('tracer',sort=True).indices.items():
        if len(ix)<MIN:
            continue
        d=a.iloc[ix]
        tag=TAGS[t]
        for ver,sel in split(d,tag):
            if ver not in splits:
                continue
            take=ix[sel&(w[ix,0]>0)]
            if len(take)<MIN:
                continue
            v=a.weight.values[take] if ver=='weight' else np.ones(len(take))
            assert v.min()>0
            y=v@raw[take]/v.sum()
            yield dict(survey=tag,part=ver,block=int(d.block.iloc[0]),n=len(take),
                       exposure=v.sum(),eff=v.sum()**2/(v@v),
                       controls=np.count_nonzero(w[take,1:]),**dict(zip(values,y)))


def location(x,n):
    n=np.asarray(n,dtype=float)
    if (n<=0).any() or len(n)!=len(x) or len(n)<3:
        raise ValueError('insufficient support')
    w=n/n.sum()
    val=w@x
    S=(x-val)*w[:,None]
    return val,S,(val-S/(1.-w[:,None]))


def measure(keys,fields,y,S,blocks,deleted=None,geographic=True):
    if not np.isfinite(y).all() or not np.isfinite(S).all():
        raise ValueError('nonfinite influence')
    for lab,h in groups(S,np.asarray(blocks)):
        if not geographic and lab['width']!=6:
            break
        m=len(h)
        if m<3:
            continue
        err=np.linalg.norm(h,axis=0)*np.sqrt(m/(m-1))
        stat=np.divide(y,err,out=np.full_like(y,np.nan),where=(err>0.))
        p=2*student.sf(abs(stat),m-1)
        for j,k in enumerate(fields):
            row=dict(**keys,field=k,**lab,regions=m,value=y[j],se=err[j],t=stat[j],p=p[j])
            if deleted is not None and lab['width']==6:
                row.update(delete_min=deleted[:,j].min(),delete_max=deleted[:,j].max())
            yield row


def analyze(cells,fields,geo,matched=True):
    """Standard, equal-area, common-count and cap-difference estimates."""
    if cells.duplicated(['survey','part','block']).any():
        raise ValueError('duplicate cell')
    for (tag,ver),d in cells.groupby(['survey','part'],sort=False):
        if len(d)<3:
            continue
        key=dict(survey=tag,part=ver,n=d.n.sum())
        x=d[fields].values
        y,S,deleted=location(x,d.exposure)
        yield from measure(key,fields,y,S,d.block,deleted,False)
        if ver in CAPS:
            ind=[fields.index(k) for k in geo]
            for row in measure(key,geo,y[ind],S[:,ind],d.block):
                if row['width']!=6:
                    yield row
            for part in ['equal','common']:
                if not matched:
                    break
                if part=='equal':
                    sub=d
                    n=np.ones(len(sub))
                else:
                    m=cells[cells.part==ver].pivot(index='block',columns='survey',values='n')
                    if not set(TAGS).issubset(m.columns):
                        continue
                    mass=m[TAGS].dropna().min(axis=1)
                    sub=d[d.block.isin(mass.index)]
                    n=mass.loc[sub.block].values
                if len(sub)<3:
                    continue
                val,s,delval=location(sub[fields].values,n)
                base=dict(survey=tag,part=ver+'_'+part,n=sub.n.sum())
                yield from measure(base,fields,val,s,sub.block,delval,False)
    for tag,d in cells.groupby('survey'):
        parts=[d[d.part==cap] for cap in ['sgc','ngc']]
        if any(len(x)<3 for x in parts):
            continue
        blocks=np.unique(np.concatenate([p.block.values for p in parts]))
        difference=np.zeros(len(fields))
        h=np.zeros((len(blocks),len(fields)))
        for sign,p in zip([1,-1],parts):
            val,s,_=location(p[fields].values,p.exposure)
            difference+=sign*val
            h[np.searchsorted(blocks,p.block.values)]+=sign*s
        key=dict(survey=tag,part='sgc_minus_ngc',n=sum(p.n.sum() for p in parts))
        yield from measure(key,fields,difference,h,blocks,geographic=False)
        ind=[fields.index(k) for k in geo]
        for row in measure(key,geo,difference[ind],h[:,ind],blocks):
            if row['width']!=6:
                yield row


def adjust(frame,name,fields,side='two'):
    sel=(frame.width==6)&(frame.survey=='elg')&frame.part.isin(CAPS)&frame.field.isin(fields)
    r=frame.loc[sel]
    if len(r)!=len(CAPS)*len(fields) or r.p.isna().any():
        raise ValueError('incorrect family support '+name)
    tails=r.p.values if side=='two' else student.sf(r.t.values,r.regions.values-1)
    frame.loc[sel,'family']=name
    frame.loc[sel,'tail']=tails
    frame.loc[sel,'holm']=holm(tails)
