"""Z75a. Transfer a continuous spectral test to disjoint fainter pairs."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_spectrum as a
from .compact import write_csv

s,d,q=a.s,a.d,a.q
KEYS={'mask':'S_gap','sky':'pair_Y_1'}
EDGES=np.array([18.,21.,25.,30.])
CASES=['main','match5','match10','match20','match30','no_isolation','isolated',
       'compact','no_cluster','shape','steep','precise','tight6','tight10',
       'four','off12','clip','uncapped','dec','high843','trim','flux22','narrow']


def write(key,rows):
    write_csv(d.o.ROOT/'results'/('radio_fainter_'+key+'.csv'),pd.DataFrame(rows))


def flux(f,g):
    return (f>=18.)&(f<30.)&(g>=20.)&(g<500.)


def selected(z,band,case):
    f,g=z['n_flux'],z['s_flux']
    if band not in ['faint','original'] or case not in CASES:
        raise ValueError('sample')
    r=float(case[5:]) if case.startswith('match') else 15.
    near={'no_isolation':-1.,'isolated':180.}.get(case,90.)
    mask=flux(f,g) if band=='faint' else d.flux(f,g)
    i=np.flatnonzero(mask&(z['sep']<=r)&(z['near']>near)&z['mutual'])
    y,e=d.slope(z,i)
    if not np.isfinite(y+e).all() or not np.all(e>0.):
        raise ValueError('spectral data')
    choices={'compact':(z['n_compact'][i]>0)&(z['s_compact'][i]>0),
             'steep':y<-.5,'precise':e<.15,'no_cluster':z['cluster'][i]>10.,
             'high843':g[i]>=25.,'trim':(y>=-1.4)&(y<=.2),'flux22':f[i]>=22.}
    return i[choices.get(case,np.ones(len(i),bool))]


def design(z,i,case,band):
    f=z['n_flux'][i]
    ra,dec=z['ra'][i],z['dec'][i]
    slope,error=d.slope(z,i)
    edges=s.EDGES if band=='original' else EDGES
    if case=='narrow':
        edges=np.sort(np.r_[edges,np.sqrt(edges[1:]*edges[:-1])])
    band_id=np.searchsorted(edges,f,side='right')-1
    if np.any((band_id<0)|(band_id>=len(edges)-1)):
        raise ValueError('flux support')
    strata=s.region(ra)*len(edges)+band_id
    if case=='dec':
        strata=strata*100+np.floor(dec+90.).astype(int)
    y=slope if case=='uncapped' else np.clip(slope,-1.6,.6)
    features=[y/.5,np.log(f/50.)]
    if case=='shape':
        # One SUMSS resolved survivor in the northern faint sample. Use the joint
        # unresolved label in both strips so every regional deletion has support.
        compact=z['n_compact'][i]*z['s_compact'][i]
        features.extend([dec,compact,z['sep'][i]])
    return strata,np.column_stack(features)


def rows(z,raw,band,case,task):
    i=selected(z,band,case)
    cut={'tight6':1,'tight10':2}.get(case,0)
    if task=='mask':
        i,y=s.mask(z,i,cut,case)
    elif task=='sky':
        i,y=s.sky(z,raw,i,cut,case)
    else:
        raise ValueError('task')
    strata,x=design(z,i,case,band)
    u,e=d.slope(z,i)
    y.update(alpha=u,error=e,F=z['n_flux'][i],logF=x[:,1],dec=z['dec'][i],
             compact=z['n_compact'][i]*z['s_compact'][i],separation=z['sep'][i])
    return s.Rows(i,u>=-.5,strata,z['ra'][i],x,np.column_stack(list(y.values())),list(y))


def describe(row):
    alpha=row.y[:,row.names.index('alpha')]
    e=row.y[:,row.names.index('error')]
    return dict(n=len(alpha),flat=row.flat.sum(),median=np.median(alpha),
                low=np.quantile(alpha,.1),high=np.quantile(alpha,.9),stdev=alpha.std(),
                clipped=np.sum((alpha< -1.6)|(alpha>.6)),median_error=np.median(e),
                mean_error_sq=np.mean(e**2),groups=len(np.unique(row.strata)))


def infer(row,base,task,out):
    scores=[]
    key=KEYS[task]
    for step in a.GRID if base['case']=='main' else a.GRID[:1]:
        fit=a.estimate(row,step)
        if base['case']!='clip':
            a.check_identities(row,fit,task)
        n=len(fit.parent)
        stats=dict(**base,width=step[0],offset=step[1],regions=n,max_share=fit.share.max())
        for j,name in enumerate(row.names):
            value,se=fit.value[j],fit.se[j]
            v=fit.delete[:,j]
            rec=dict(**stats,term=name,value=value,se=se,min_delete=v.min(),max_delete=v.max())
            if step==a.GRID[0]:
                out['main'].append(dict(**rec,average=row.y[:,j].mean()))
            if key==name and base['case']=='main':
                width=t.isf(.05/8.,n-1)*se
                item=dict(**rec,low=value-width,high=value+width)
                scores.append(item)
                out['grid'].append(item)
                out['delete'].extend(dict(**stats,term=name,region=k,value=h,share=w)
                    for k,h,w in zip(fit.parent,v,fit.share,strict=True))
    if scores:
        first=scores[0]
        out['test'].append(dict(**base,primary=int(base['band']=='faint'),term=key,n=len(row.ra),
            value=first['value'],se=first['se'],max_se=max(r['se'] for r in scores),
            min_regions=min(r['regions'] for r in scores),peak=max(r['max_share'] for r in scores),
            low=min(r['low'] for r in scores),high=max(r['high'] for r in scores),
            min_delete=min(r['min_delete'] for r in scores),max_delete=max(r['max_delete'] for r in scores)))


def run():
    out={k:[] for k in ['main','grid','delete','support','test']}
    for area in d.AREAS:
        z,raw=d.collect(area)
        for band in ['faint','original']:
            for case in CASES:
                for task in KEYS:
                    row=rows(z,raw,band,case,task)
                    if case=='main' and band=='original':
                        other=s.rows(z,raw,'continuous',task)
                        for k in ['index','strata','x']:
                            np.testing.assert_array_equal(getattr(row,k),getattr(other,k))
                    n=len(row.index)
                    base=dict(area=area,band=band,case=case,task=task)
                    out['support'].append(dict(**base,**describe(row)))
                    infer(row,base,task,out)
        print(area,'checked',flush=True)
    print(pd.DataFrame(out['test']).to_string(index=False),flush=True)
    for key,rows_ in out.items():
        write(key,rows_)


def rotations():
    """Check chance alignment with rigid rotations under the new cuts."""
    tables={area:d.b.h.catalog(area) for area in d.AREAS}
    out=[]
    for area in d.AREAS:
        z,_=d.collect(area)
        first=tables[area]
        second=tables['north' if area=='south' else 'south']
        index=z['s_row' if area=='south' else 'n_row']
        v,w=first[1],second[1]
        near=d.b.separations(index,v,first[0])[0]
        for shift in d.SHIFT:
            j,sep,rec,off=d.match(index,first,second,shift)
            f,g=d.order(area,v['flux'][index],w['flux'][j])
            use=rec&(np.minimum(near*60.,off)>90.)
            for r in d.RADII:
                mask=use&(sep<=r)&flux(f,g)
                a=d.alpha(f[mask],g[mask])
                out.append(dict(area=area,shift=shift,radius=r,n=len(a),flat=sum(a>=-.5)))
                if shift==0. and r==15.:
                    np.testing.assert_equal(np.flatnonzero(mask),selected(z,'faint','main'))
    write('rotations',out)
    print(pd.DataFrame(out).query('radius==15').to_string(index=False),flush=True)


if __name__=='__main__':
    import sys
    if sys.argv[1:]==['--rotations']:
        rotations()
    elif sys.argv[1:]:
        raise SystemExit('optional --rotations only')
    else:
        run()
