"""Z92. Pre-specified ACT aperture tests conditional on avoiding both masks."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_survivor_sample as b

SLOTS=['on','ref','pair']
PRIMARY=[(0,1),(1,1)]
EXTRA=['main','clear6','ref24','bright','faint','adjusted','no_cluster','trim','strict']


def check(x,y,cell,slope):
    """Recheck all main slopes independently after explicit within-cell subtraction."""
    h=np.c_[x,y]
    _,i,n=np.unique(cell,return_inverse=True,return_counts=True)
    center=np.zeros((len(n),h.shape[1]))
    np.add.at(center,i,h)
    z=h-center[i]/n[i,None]
    p=x.shape[1]
    coeff=np.linalg.lstsq(z[:,:p],z[:,p:],rcond=None)[0]
    np.testing.assert_allclose(coeff[0],slope,atol=1.e-11,rtol=1.e-9)


def fit(x,y,cell,region,extra):
    h=b.s.q.regression(x,y,cell,region)
    a=np.vstack([h.value,h.delete])
    terms=dict(size=a)
    if extra:
        k=b.s.q.regression(x[:,[1,0,*range(2,x.shape[1])]],y,cell,region)
        r=np.vstack([k.value,k.delete])
        terms.update(signed=r,up=a+r,down=a-r)
    for name,v in terms.items():
        z=v.reshape(len(v),3,4,3)
        np.testing.assert_allclose(z[:,2],z[:,0]-z[:,1],atol=1.e-9,rtol=1.e-10)
        terms[name]=z
    return h,terms


def estimate(out,w,z,key,case):
    a,values,x,cell=b.prepare(w,z,key,case)
    y=values.reshape(len(a),-1)
    ra=a.ra.values
    info=dict(area=key,case=case,n=len(a))
    main=case=='main'
    if main:
        bins(out,key,a,values)
    steps=b.s.GRID if case in EXTRA else b.s.GRID[:1]
    records=[]
    for width,offset in [*steps,*([(0,0),(-1,0)] if main else [])]:
        if width<=0:
            region=a.p_field.values if width==0 else a.tile.values
        else:
            region=b.s.s.region(ra,width,offset)
        h,values_=fit(x,y,cell,region,main)
        k=len(h.parent)
        crit=t.isf(.00625,k-1)
        if (width,offset)==b.s.GRID[0]:
            check(x,y,cell,h.value)
            out['support'].append(dict(**info,cells=len(np.unique(cell)),regions=k,fields=a.p_field.nunique(),
               largest=h.share.max(),n_negative=(a.D<0.).sum(),n_large=(abs(a.D)>=.20).sum(),
               median_F=a.F.median(),median_abs=abs(a.D).median(),bright=(a.F>=40.).sum(),
               cluster=(z['cluster'][a.index]<=10.).sum(),xray=(z['xray'][a.index]<=10.).sum()))
        for term,v in values_.items():
            se=v[1:].std(axis=0)*np.sqrt(k-1.)
            for j,layer in enumerate(b.MAPS):
                for l,r in enumerate(b.RADII):
                    if not (main and term=='size') and (j,l) not in PRIMARY:
                        continue
                    for i,slot in enumerate(SLOTS):
                        if (not main or term!='size') and slot!='pair':
                            continue
                        value=v[0,i,j,l]
                        err=se[i,j,l]
                        slope=dict(**info,term=term,slot=slot,layer=layer,radius=r)
                        row=dict(**slope,width=width,offset=offset,regions=k,value=value,se=err,
                              low=value-crit*err,high=value+crit*err,share=h.share.max(),
                              min_delete=v[1:,i,j,l].min(),max_delete=v[1:,i,j,l].max())
                        primary=int(main and term=='size' and slot=='pair' and (j,l) in PRIMARY)
                        records.append(dict(**row,primary=primary))
                        if primary:
                            out['delete'].extend(dict(**slope,width=width,offset=offset,
                                region=g,share=p,value=u) for g,p,u in
                                zip(h.parent,h.share,v[1:,i,j,l],strict=True))
    out['grid'].extend(records)
    group=['term','slot','layer','radius']
    for _,tables in pd.DataFrame(records).groupby(group,sort=False):
        sky=tables[tables.width>0]
        row=sky.iloc[0]
        rec={k:row[k] for k in group}
        out['main'].append(dict(**info,**rec,primary=row.primary,grids=len(sky),
              minimum=sky.regions.min(),value=row.value,se=row.se,max_se=sky.se.max(),
              low=sky.low.min(),high=sky.high.max(),low_all=tables.low.min(),high_all=tables.high.max(),
              min_delete=tables.min_delete.min(),max_delete=tables.max_delete.max(),share=sky.share.max()))


def bins(out,key,a,values):
    for band,sel in [('all',np.ones(len(a),bool)),('bright',a.F.values>=40.),('faint',a.F.values<40.)]:
        for j,(lo,hi) in enumerate(zip(b.LIMITS[:-1],b.LIMITS[1:],strict=True)):
            d=a.D.values
            mask=sel&(abs(d)>=lo)&(abs(d)<hi)
            if not mask.any():
                continue
            for i,layer in enumerate(b.MAPS):
                v=values[mask,:,i,1]
                out['bins'].append(dict(area=key,band=band,bin=j,layer=layer,n=mask.sum(),
                     F=a.F.values[mask].mean(),abs_D=abs(d[mask]).mean(),signed_D=d[mask].mean(),
                     on=v[:,0].mean(),ref=v[:,1].mean(),value=v[:,2].mean(),median=np.median(v[:,2]),
                     rms=np.sqrt(np.mean(v[:,2]**2))))


def run():
    w,z=b.d.collect()
    w=b.enrich(w)
    out={k:[] for k in ['flow','bins','support','main','grid','delete']}
    for key in ['south','north']:
        b.flow(out['flow'],w,z,key)
        for case in b.CASES:
            estimate(out,w,z,key,case)
        print(key,'complete',flush=True)
    for k,rows in out.items():
        b.d.write(k,rows)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
