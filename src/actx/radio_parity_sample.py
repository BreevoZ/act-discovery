"""Z78. East–west parity of the fixed SUMSS pointing design."""
from dataclasses import dataclass
import numpy as np
from . import radio_pointing as p

m,g,q=p.m,p.g,p.q
r,d,s=m.r,g.d,p.s
SETS=['discovery','faint','lower','both']
PRIMARY=['faint','lower']
CASES=['main','compact','bright','match5','match10','match30','isolated','loose843',
       'tight843','fine','local','within','trend','position','alternate','projection',
       'ra0','ra180','gal_plus','gal_minus']


@dataclass
class Table:
    i: np.ndarray
    ra: np.ndarray
    dec: np.ndarray
    row: np.ndarray
    strata: np.ndarray
    x: np.ndarray
    y: np.ndarray
    names: list


def template(ra,dec,kind='sphere'):
    """Reflection-odd and even predictors in square degrees."""
    a=p.distance(ra,dec,kind,.25)[0]**2
    b=p.distance(ra,dec,kind,-.25)[0]**2
    u,j=p.distance(ra,dec,kind)
    return (a-b)*.5,u*u,j//96


def positions(v,key,case='main'):
    if key not in SETS or case not in CASES:
        raise ValueError('selection')
    high=key in ['discovery','faint']
    faint=key in ['faint','both']
    ra,dec=v['n_ra'],v['n_dec']
    lat=v['n_lat']
    band=abs(lat)>20. if high else (abs(lat)>12.)&(abs(lat)<=20.)
    f,g8=v['n_flux'],v['s_flux']
    radio=(f>=18.)&(f<30.) if faint else (f>=30.)&(f<300.)
    if case=='bright':
        radio&=f>=(24. if faint else 70.)
    cut={'loose843':10.,'tight843':25. if faint else 40.}.get(case,20.)
    ok=band&(dec>=-40.)&(dec< -30.)&radio&(g8>=cut)&(g8<500.)
    rad=float(case[5:]) if case.startswith('match') else 15.
    ok&=(v['sep']<=rad)&(g.near(v)>(180. if case=='isolated' else 90.))
    if case=='compact':
        ok&=(v['n_compact']*v['s_compact'])>0.
    if case in ['ra0','ra180','gal_plus','gal_minus']:
        ok&={'ra0':ra<180.,'ra180':ra>=180.,'gal_plus':lat>0.,'gal_minus':lat<0.}[case]
    return np.flatnonzero(ok)


def build(v,key,case):
    i=positions(v,key,case)
    ra,dec=v['n_ra'][i],v['n_dec'][i]
    lat=v['n_lat'][i]
    kind='projected' if case=='projection' else 'sphere'
    u,w=(v['s_ra'][i],v['s_dec'][i]) if case=='alternate' else (ra,dec)
    odd,even,row=template(u,w,kind)
    y=r.fields(v,i,lat)
    y.update(same=v['s_flux'][i]==v['s_flux_36_cm'][i],
             noise=p.excess(v['s_flux_36_cm'][i],v['s_flux_36_cm_error'][i]),
             abs_west=abs(y['west']),abs_north=abs(y['north']),
             error_west=np.hypot(15.*np.cos(np.deg2rad(dec))*v['n_dra'][i],v['s_dra'][i]),
             error_north=np.hypot(v['n_ddec'][i],v['s_ddec'][i]),dec=dec)
    x=[odd,even,y['ln_f'],y['ln_f']**2]
    sector=s.region(ra,9 if case=='local' else 18)
    if case=='within':
        sector=np.unique(v['s_mosaic_name'][i],return_inverse=True)[1]
    strata=sector*1000+np.floor((dec+50.)*(4 if case=='fine' else 2))
    if case=='trend':
        x.extend([dec,(ra%18.)/18.])
    if case=='position':
        x.extend([y['west'],y['north'],y['sep'],y['compact']])
    return Table(i,ra,dec,row,strata,np.column_stack(x),np.column_stack(list(y.values())),list(y))


def audit(v,key,tab):
    """Check both reflections and the equality of flux and geometric partitions."""
    x=tab.x[:,0]
    u,y,_=template((-tab.ra)%360.,tab.dec)
    np.testing.assert_allclose(u,-x,atol=1.e-10,rtol=0.)
    np.testing.assert_allclose(y,tab.x[:,1],atol=1.e-10,rtol=0.)
    u2,y2,_=template((tab.ra+p.PERIOD)%360.,tab.dec)
    np.testing.assert_allclose(u2,x,atol=1.e-10,rtol=0.)
    np.testing.assert_allclose(y2,y,atol=1.e-10,rtol=0.)
    if key in ['faint','discovery']:
        sample=m.sample(v,'overlap','faint' if key=='faint' else 'main')
        np.testing.assert_equal(tab.i,sample.i)
    return dict(sample=key,n=len(x),nflat=tab.y[:,tab.names.index('flat')].sum(),
        ord_min=x.min(),ord_max=x.max(),q10=np.quantile(x,.1),q90=np.quantile(x,.9),
        median=np.median(x),sdev=x.std(),corr=np.corrcoef(x,y)[0,1],
        error=abs(x+u).max(),period_error=abs(x-u2).max())
