"""Z86. External millimeter associations using the archived 2008–11 SPT-SZ catalog."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_spt_sample as u

s,m,q,b=u.s,u.m,u.q,u.b
CASES=['main','inner','wide','four','short','shape','S','M']


def fit(x,y,cell,parent):
    h=q.regression(x,y,cell,parent)
    k=q.regression(x[:,[1,0,*range(2,x.shape[1])]],y,cell,parent)
    a=np.vstack([h.value,h.delete])
    w=np.vstack([k.value,k.delete])
    return h,dict(magnitude=a,signed=w,up=a+w,down=a-w)


def estimate(out,meta,x,y,cell,ra,fields):
    names=list(y)
    values=np.column_stack(list(y.values()))
    main=meta['case']=='main'
    steps=[*s.GRID,(0,0)] if main else s.GRID[:1]
    for step in steps:
        region=fields if step[0]==0 else s.s.region(ra,*step)
        h,all_slopes=fit(x,values,cell,region)
        k=len(h.parent)
        crit=t.isf(.0125,k-1)
        for key,z in all_slopes.items():
            err=z[1:].std(axis=0)*np.sqrt(k-1.)
            for j,name in enumerate(names):
                if key!='magnitude' and name not in ['sync','spt','act']:
                    continue
                if not main and name not in ['sync','sync_on','sync_off','spt','act',
                      'difference','joint','act_alone','spt_alone','spt_on','act_on']:
                    continue
                primary=int(main and name=='sync' and key=='magnitude' and step[0]!=0)
                value=z[0,j]
                out['grid'].append(dict(**meta,primary=primary,term=name,slope=key,
                    width=step[0],offset=step[1],regions=k,share=h.share.max(),
                    value=value,se=err[j],low=value-crit*err[j],high=value+crit*err[j],
                    min_delete=z[1:,j].min(),max_delete=z[1:,j].max()))
                if primary:
                    out['delete'].extend(dict(**meta,width=step[0],offset=step[1],region=i,
                        value=g,share=v) for i,g,v in zip(h.parent,z[1:,j],h.share,strict=True))


def main_test(v,r,lat,dist,band,out):
    for case in CASES:
        mask,pos,ok=u.support(r,lat,band,case)
        meta=dict(case=case,band=band,n=mask.sum())
        x,cell=u.predictors(v,r,band,mask,case)
        y={k:w[mask] for k,w in u.labels(dist,pos,ok).items()}
        ra=r.ra[mask,0]
        f=v['p_field'][r.index[mask]]
        estimate(out,meta,x,y,cell,ra,f)
        if case!='main':
            continue
        for name in ['sync','numeric','mismatch','dust','all','high','pure','band95','band150','band220']:
            out['counts'].append(dict(**meta,label=name,source=y[name+'_on'].sum(),
                   offset=y[name+'_off'].sum(),rate=y[name].mean(),fields=len(np.unique(f)),
                   cells=len(np.unique(cell)),audits=dist['audit'][0],error=dist['audit'][1]))
        ids=dist['row'][mask,0][y['sync_on']==1.]
        if len(np.unique(ids))!=len(ids):
            raise ArithmeticError('many-to-one 40 arcsec match')
        for k,(l,h) in enumerate(zip(m.BINS[:-1],m.BINS[1:],strict=True)):
            d=r.delta[mask]
            use=(d>=l)&(d<h)
            if use.any():
                out['bins'].append(dict(**meta,bin=k,count=use.sum(),mean=d[use].mean(),
                    median=np.median(r.flux[mask][use]),sync=y['sync_on'][use].sum(),
                    expected=y['sync_off'][use].sum(),dust=y['dust_on'][use].sum()))


def common(v,r,lat,dist,band,out):
    # Deliberately deferred until SPT-only test selection and all fits are complete.
    vv,z=u.a.collect()
    np.testing.assert_array_equal(vv['id'],v['id'])
    select,pos,ok=u.support(r,lat,band,'main')
    i=r.index[select]
    j=np.searchsorted(z['index'],i)
    np.testing.assert_array_equal(z['index'][j],i)
    flags=z['flags'][j][:,pos]
    eligible=(flags&2>0)&ok[select]
    support=eligible[:,0]&(eligible[:,1:].sum(axis=1)>=2)
    joint=select.copy()
    joint[select]=support
    i=r.index[joint]
    ra=r.ra[joint][:,pos]
    dec=r.dec[joint][:,pos]
    tab=s.h.centers()['S']
    info=s.h.query(tab,ra,dec,.5,False)
    act=info['distance']<=40.
    spt=dist['sync'][joint][:,pos]<=40.
    outcomes=dict(act=act,spt=spt,joint=act&spt,spt_alone=spt&~act,act_alone=act&~spt)
    y={}
    for k,mask in outcomes.items():
        on,off,gap=u.average(mask,eligible[support])
        y[k]=gap
        y[k+'_on']=on
        y[k+'_off']=off
    y['difference']=y['spt']-y['act']
    np.testing.assert_allclose(y['joint']+y['spt_alone'],y['spt'],atol=1.e-12)
    np.testing.assert_allclose(y['joint']+y['act_alone'],y['act'],atol=1.e-12)
    for case,take in [('paired',np.ones(len(i),bool)),('act_present',act[:,0]),
                      ('act_absent',~act[:,0]),('spt_absent',~spt[:,0])]:
        meta=dict(case=case,band=band,n=take.sum())
        x,cell=u.predictors(v,r,band,joint)
        ok_y={k:t[take] for k,t in y.items()}
        out['overlap'].append(dict(**meta,**{k:w[take,0].sum() for k,w in outcomes.items()}))
        estimate(out,meta,x[take],ok_y,cell[take],ra[take,0],v['p_field'][i][take])


def run():
    v=b.matched()
    r=u.radio(v)
    lat=u.o.SkyCoord(r.ra,r.dec,unit='deg').galactic.b.deg
    dist=u.distances(u.cat.read(),r)
    out={k:[] for k in ['main','grid','delete','counts','bins','overlap']}
    for band in b.TARGETS:
        main_test(v,r,lat,dist,band,out)
    print('SPT tests fitted',flush=True)
    for band in b.TARGETS:
        common(v,r,lat,dist,band,out)
    rows=pd.DataFrame(out['grid'])
    main=rows[rows.width!=0]
    for (case,band,term,slope),z in main.groupby(['case','band','term','slope']):
        v0=z.iloc[0]
        out['main'].append(dict(case=case,band=band,term=term,slope=slope,n=v0.n,primary=v0.primary,
             grids=len(z),value=v0.value,se=v0.se,regions=v0.regions,minimum=z.regions.min(),
             low=z.low.min(),high=z.high.max(),max_se=z.se.max(),share=z.share.max(),
             min_delete=z.min_delete.min(),max_delete=z.max_delete.max()))
    for name,w in out.items():
        u.write(name,w)
    print(pd.DataFrame(out['main']).query("primary==1").to_string(index=False))
    print(pd.DataFrame(out['overlap']).to_string(index=False))


if __name__=='__main__':
    run()
