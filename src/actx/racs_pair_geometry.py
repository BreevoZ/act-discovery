"""Z105. Are independent pairs of position differences aligned with source elongation?"""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_pair_data as d


def block(y,region,groups=None):
    """Row means or a difference of two means. Delete one occupied block per evaluation."""
    if y.ndim!=2 or len(y)!=len(region) or not np.isfinite(y).all():
        raise ValueError('nonfinite sample or region shape')
    ids,ix,n=np.unique(region,return_inverse=True,return_counts=True)
    if len(ids)<3:
        raise ValueError('few regions')
    def part(g):
        count=np.bincount(ix,weights=g.astype(float))
        if count.sum()<=count.max():
            raise ValueError('no support after deletion')
        total=y[g].sum(axis=0)
        lost=np.zeros((len(ids),y.shape[1]))
        np.add.at(lost,ix[g],y[g])
        return np.vstack([total/count.sum(),(total-lost)/(count.sum()-count[:,None])])
    arr=part(np.ones(len(y),bool)) if groups is None else part(groups)-part(~groups)
    return ids,n,arr


def summarize(out,meta,y,terms,ra,groups=None):
    grids=[]
    for width,phase in d.d.s.GRID:
        region=d.d.s.s.region(ra,width,phase)
        ids,n,arr=block(y,region,groups)
        se=arr[1:].std(axis=0)*np.sqrt(len(ids)-1.)
        fac=t.isf(.025,len(ids)-1)
        grid=np.stack([arr[0],se,arr[0]-fac*se,arr[0]+fac*se,
                  arr[1:].min(axis=0),arr[1:].max(axis=0)])
        grids.append(grid)
        if meta['case']=='main':
            lab=dict(**meta,width=width,phase=phase,regions=len(ids),max_share=n.max()/n.sum())
            for j,k in enumerate(terms):
                v=grid[:,j]
                out['grid'].append(dict(**lab,term=k,value=v[0],se=v[1],low=v[2],high=v[3],
                                       min_delete=v[4],max_delete=v[5]))
            if meta['sample'] in ['flag1','flag0','difference','compact']:
                out['delete'].extend(dict(**lab,reg=g,count=b,q=row[0],dot=row[3],q45=row[4],ea=row[6])
                         for g,b,row in zip(ids,n,arr[1:],strict=True))
    x=np.stack(grids)
    for j,key in enumerate(terms):
        v=x[:,:,j]
        out['main'].append(dict(**meta,term=key,
            primary=int(key=='q' and meta['case']=='main' and meta['sample']=='flag1'),
            value=v[0,0],se=v[0,1],max_se=v[:,1].max(),low=v[:,2].min(),high=v[:,3].max(),
            min_delete=v[:,4].min(),max_delete=v[:,5].max()))


def cap(x,r):
    return x*r/np.maximum(abs(x),r)


def versions(w):
    a,b=w.a.values,w.b.values
    yield 'main',a,b
    yield 'raw',a,w.z_mid.values
    for alternative in ['c25','c100','ctile','cfield','cpart0','cpart1']:
        yield alternative,a,w.z_mid.values-w[alternative].values
    yield 'native',w.z_at.values-w.z_native.values,b
    yield 'other',w.z_at.values,b-w.z_low2.values+w.c2.values
    yield 'other_raw',w.z_at.values,w.z_mid.values-w.z_low2.values
    yield 'cap1',cap(a,1.),cap(b,1.)
    yield 'cap2',cap(a,2.),cap(b,2.)
    yield 'cap3',cap(a,3.),cap(b,3.)
    yield 'global',a-d.median(a),b-d.median(b)
    yield 'unit',a/np.maximum(abs(a),1.e-12),b/np.maximum(abs(b),1.e-12)
    # Shared low1 cancels from A in the primary. Here it is included deliberately.
    yield 'shared',w.z_at.values,b
    yield 'calibration',a,w.c50.values
    yield 'two_low',w.z_low2.values-w.c2.values,b


def masks(w):
    z=w.resolved.values==1
    v=w.compact.values
    f=w.Am.values>=-.5
    g=z&v
    return dict(flag1=g,flag0=v&~z,difference=v,compact=v,all=np.ones(len(w),bool),
        no_compact=~v,flat=g&f,steep=g&~f,elongated=g&(w.elong.values>=.05),
        round=g&(w.elong.values<.05),minimum=g&w.minimum.values.astype(bool),
        many=g&(w.at_nvis.values>1),south=g&(w.dec.values< -40.),
        north=g&(w.dec.values>=-40.),single=g&(w.code.values==d.u.b.GROUPS.index('S')),
        multiple=g&(w.code.values==d.u.b.GROUPS.index('M')),pbright=g&(w.at_flux_20_ghz.values>=100.),
        pfaint=g&(w.at_flux_20_ghz.values<100.),tight=g&(w.at_sep.values<2.))


def influence(out,v,y):
    for key,labels in [('object',v.r1.values),('tile',v.tile.values),('field',v.p_field.values)]:
        ids,n,arr=block(y,labels)
        for i,(j,q) in enumerate(zip(ids,n,strict=True)):
            out['influence'].append(dict(kind=key,id=j,count=q,deleted=arr[i+1,0],
                   delta=arr[0,0]-arr[i+1,0],deleted_dot=arr[i+1,3],deleted_ea=arr[i+1,6]))


def run():
    w=d.collect()
    out={k:[] for k in ['main','grid','delete','influence','counts']}
    selections=masks(w)
    for case,a,b in versions(w):
        raw=d.components(a,b,w.pa.values)
        y=np.column_stack(list(raw.values()))
        for sample,use in selections.items():
            if case!='main' and sample not in ['flag1','flag0','difference','compact']:
                continue
            keep=use&np.isfinite(y).all(axis=1)
            meta=dict(case=case,sample=sample,total=use.sum(),n=keep.sum())
            groups=(w.resolved.values==1)[keep] if sample=='difference' else None
            if case=='main' and sample=='flag1':
                influence(out,w[keep],y[keep])
                manual=(np.real(a[keep]*b[keep]*np.exp(-2.j*np.deg2rad(w.pa.values[keep]))))
                np.testing.assert_allclose(y[keep,0],manual,atol=1.e-10)
            ra=w.ra.values[keep]
            count=min(len(np.unique(d.d.s.s.region(ra,*grid))) for grid in d.d.s.GRID)
            out['counts'].append(dict(**meta,regions=count,supported=int(count>=3)))
            if count>=3:
                summarize(out,meta,y[keep],list(raw),ra,groups)
    for name,rows in out.items():
        d.write('geometry_'+name,rows)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
