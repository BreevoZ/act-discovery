"""Z76. Contrasts in two strips standardized by RA and radio brightness."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_gradient_data as g

d,f=g.d,g.f
s,a,q=f.s,f.a,f.q
CASES=['main','faint','bright','mid','match5','match10','match30','isolated','crowded',
       'compact','nvss_compact','sumss_compact','resolved','no_residual','precise',
       'log','adjust','narrow','shift','local','middle','peak25','peak40','high843',
       'high_lat','single','multi']
SETS=['outside','inside','lower','high','all']
TESTS=['alpha','flat']


@dataclass
class Sample:
    index: np.ndarray
    north: np.ndarray
    ra: np.ndarray
    dec: np.ndarray
    strata: np.ndarray
    x: np.ndarray
    y: np.ndarray
    names: list


def geography(v,side):
    if side not in SETS:
        raise ValueError('area')
    south=g.strip(v,'south')
    north=g.strip(v,'north')
    if (north&south).any():
        raise ValueError('strip crossing')
    ra,dec,b=[np.where(north,v['n_'+k],v['s_'+k]) for k in ['ra','dec','lat']]
    high=abs(b)>20.
    area={'high':high,'inside':v['original'],'outside':high&~v['original'],
          'lower':(abs(b)>12.)&~high,'all':abs(b)>12.}
    return (north|south)&area[side],north,ra,dec,b


def choose(v,side,case):
    if case not in CASES:
        raise ValueError('setting')
    area,north,ra,dec,b=geography(v,side)
    band='faint' if case=='faint' else 'original'
    radius=float(case[5:]) if case.startswith('match') else 15.
    distance={'isolated':180.,'crowded':-1.}.get(case,90.)
    i=np.flatnonzero(area&g.sample(v,band,radius,distance))
    y,e=d.slope(v,i)
    n=v['n_compact'][i]>0.
    m=v['s_compact'][i]>0.
    peak=v['s_flux_36_cm'][i]
    count=v['s_number_mosaics'][i]
    mask={'bright':v['n_flux'][i]>=70.,'mid':v['n_flux'][i]<70.,
          'compact':n&m,'nvss_compact':n,'sumss_compact':m,'resolved':~(n&m),
          'no_residual':v['n_residual_code'][i]=='','precise':e<.1,
          'middle':(y>=-1.4)&(y<.2),'peak25':peak>=25.,'peak40':peak>=40.,
          'high843':v['s_flux'][i]>=40.,'high_lat':abs(b[i])>=30.,
          'single':count==1,'multi':count>1}
    i=i[mask.get(case,np.ones(len(i),bool))]
    return i,north[i],ra[i],dec[i],b[i]


def fields(v,i,b):
    u,e=d.slope(v,i)
    f1=v['n_flux'][i]
    f2=v['s_flux'][i]
    peak=v['s_flux_36_cm'][i]
    if not np.all(peak>0.):
        raise ValueError('invalid peak')
    # Peak has units mJy/beam. This is a descriptive flux-ratio proxy.
    offset=g.o.geo.vector(v['n_ra'][i],v['n_dec'][i],v['s_ra'][i],v['s_dec'][i])*60.
    np.testing.assert_allclose(abs(offset),v['sep'][i],atol=1.e-7)
    yc=v['s_fit_major_axis'][i]*np.sin(np.deg2rad(abs(v['s_dec'][i])))/45.
    minor=v['s_fit_minor_axis'][i]/45.
    n=v['n_compact'][i]
    m=v['s_compact'][i]
    return dict(alpha=u,flat=u>=-.5,peak=d.alpha(f1,peak),size=d.alpha(f2,peak),
                clipped=np.clip(u,-1.6,.6),f=f1,ln_f=np.log(f1/50.),g=f2,peak843=peak,
                major=yc,minor=minor,area=yc*minor,west=offset.real,north=offset.imag,
                sep=abs(offset),nvss=n,sumss=m,compact=m*n,error=e,
                peak_frac_error=v['s_flux_36_cm_error'][i]/peak,abs_b=abs(b),
                multi=v['s_number_mosaics'][i]>1,residual=v['n_residual_code'][i]!='')


def design(v,side,case):
    i,n,ra,dec,b=choose(v,side,case)
    z=fields(v,i,b)
    width=9 if case=='local' else 18
    sector=s.region(ra,width,9 if case=='shift' else 0)
    edges=f.EDGES if case=='faint' else s.FINE if case=='narrow' else s.EDGES
    flux=np.searchsorted(edges,z['f'],side='right')-1
    bins=sector*len(edges)+flux
    x=[n]
    if case in ['log','adjust']:
        x.append(z['ln_f'])
    if case=='adjust':
        x.extend([z['compact'],z['sep'],z['abs_b']])
    return Sample(i,n,ra,dec,bins,np.column_stack(x).astype(float),
                  np.column_stack(list(z.values())),list(z))


def describe(z):
    m,c,h,w=q.overlap(z.north,z.y,z.strata)
    supported=c[h>0.].sum(axis=0)
    result=dict(n=len(z.ra),south=(~z.north).sum(),north=z.north.sum(),bins=len(h),
          both=(h>0.).sum(),used_south=supported[0],used_north=supported[1],
          mass=h.sum(),max_weight=w.max(),eff_south=1./np.sum(w[~z.north]**2),
          eff_north=1./np.sum(w[z.north]**2))
    for label,flag in [('south',~z.north),('north',z.north)]:
        v=z.y[flag,z.names.index('alpha')]
        for p,u in zip([10,25,50,75,90],np.percentile(v,[10,25,50,75,90]),strict=True):
            result[label+str(p)]=u
    return m,result


def estimate(tab,scale):
    fit=q.regression(tab.x,tab.y,tab.strata,s.region(tab.ra,*scale))
    y=np.vstack([fit.value,fit.delete])
    j,k,l=[tab.names.index(t) for t in ('alpha','peak','size')]
    np.testing.assert_allclose(y[:,j],y[:,k]-y[:,l],atol=1.e-10)
    return fit


def assess(v,side,case,out):
    tab=design(v,side,case)
    base=dict(side=side,case=case)
    present=np.intersect1d(tab.strata[tab.north],tab.strata[~tab.north])
    if not len(present):
        if side=='outside' and case=='main':
            raise ValueError('primary outside contrast lacks support')
        out['support'].append(dict(**base,n=len(tab.ra),south=(~tab.north).sum(),
           north=tab.north.sum(),bins=len(np.unique(tab.strata)),both=0,
           used_south=0,used_north=0,mass=0.))
        print(side,case,'no common strata',flush=True)
        return
    means,stats=describe(tab)
    out['support'].append(dict(**base,**stats))
    pool={key:[] for key in ['alpha','flat','peak','size','clipped','compact','sep']}
    scales=a.GRID if case in ['main','faint','compact'] else a.GRID[:1]
    for step in scales:
        fit=estimate(tab,step)
        n=len(fit.parent)
        info=dict(**base,width=step[0],offset=step[1],regions=n,share=fit.share.max())
        if tab.x.shape[1]==1:
            np.testing.assert_allclose(fit.value,means[1]-means[0],atol=1.e-10)
        for j,key in enumerate(tab.names):
            v0,se=fit.value[j],fit.se[j]
            delta=fit.delete[:,j]
            result=dict(**info,term=key,value=v0,se=se,min_delete=delta.min(),max_delete=delta.max())
            if step==a.GRID[0]:
                out['main'].append(dict(**result,matched_south=means[0,j],matched_north=means[1,j],
                    raw_south=tab.y[~tab.north,j].mean(),raw_north=tab.y[tab.north,j].mean()))
            if key in pool and len(scales)>1:
                critical=t.isf(.05/4.,n-1)
                w=dict(**result,low=v0-critical*se,high=v0+critical*se)
                pool[key].append(w)
                out['grid'].append(w)
                if key in TESTS and case=='main':
                    out['delete'].extend(dict(**info,term=key,region=k,value=y,leverage=u)
                       for k,y,u in zip(fit.parent,delta,fit.share,strict=True))
    if case=='main' or len(scales)>1:
        for k,items in pool.items():
            first=items[0]
            out['test'].append(dict(**base,primary=int(side=='outside' and case=='main' and k in TESTS),
                term=k,n=stats['n'],value=first['value'],se=first['se'],
                min_regions=min(r['regions'] for r in items),max_se=max(r['se'] for r in items),
                share=max(r['share'] for r in items),low=min(r['low'] for r in items),
                high=max(r['high'] for r in items),min_delete=min(r['min_delete'] for r in items),
                max_delete=max(r['max_delete'] for r in items)))


def curves(v):
    """Unweighted declination profiles on the larger overlap, including the gap."""
    rows=[]
    for key in ['original','faint','compact']:
        band='faint' if key=='faint' else 'original'
        keep=g.sample(v,band)&(abs(v['n_lat'])>20.)
        if key=='compact':
            keep&=(v['s_compact']*v['n_compact'])>0.
        for low in np.arange(-40.,-30.,.5):
            i=np.flatnonzero(keep&(v['n_dec']>=low)&(v['n_dec']<low+.5))
            values=fields(v,i,v['n_lat'][i])
            y=np.column_stack(list(values.values()))
            ids,j=np.unique(s.region(v['n_ra'][i],6),return_inverse=True)
            sizes=np.bincount(j)
            deleted=(y.sum(axis=0)-q.grouped(y,j,len(ids)))/(len(i)-sizes[:,None])
            se=deleted.std(axis=0)*np.sqrt(len(ids)-1.)
            for b,k in enumerate(values):
                rows.append(dict(case=key,low=low,center=low+.25,n=len(i),regions=len(ids),
                      term=k,value=y[:,b].mean(),median=np.median(y[:,b]),se=se[b]))
    return rows


def run():
    v=g.collect()
    out={k:[] for k in ['main','support','grid','delete','test']}
    for side in SETS:
        for case in CASES:
            assess(v,side,case,out)
        print(side,len(CASES),'settings',flush=True)
    out['curve']=curves(v)
    t=pd.DataFrame(out['test'])
    print(t[(t.case=='main')&t.term.isin(['alpha','flat','size','peak'])].to_string(index=False),flush=True)
    for key,rows in out.items():
        g.write(key,rows)


if __name__=='__main__':
    run()
