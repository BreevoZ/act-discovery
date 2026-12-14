"""Z81. Extended SUMSS grid and an unobserved comparison pattern north of it."""
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from . import racs_compare as m
from .compact import signature

b,d,s=m.b,m.d,m.s
p=b.p
NEW={'S3':('sumss',-55.,-48.),'N2':('nvss',-30.,-25.)}
ALL={**d.SETS,**NEW}
CASES=['main','compact_both','match3','match5','match15','bright','faint','all_gauss',
       'ra0','ra180','gal_plus','gal_minus','within','within_p','fine','shape','inner']


def grid():
    """Rows 890–2713 of Bock et al. (1999), stepping by 15 minutes of RA."""
    ra,dec=p.grid()
    first=(np.arange(96)+.5)*p.PERIOD
    second=np.arange(96)*p.PERIOD
    c=np.repeat([-55.-34./60.-12./3600.,-53.-35./60.-24./3600.],96)
    return np.r_[first,second,ra],np.r_[c,dec]


def nearest(ra,dec,phase):
    u,v=grid()
    shift=(ra-phase*p.PERIOD)%360.
    chord,j=cKDTree(p.position(u,v,'sphere')).query(p.position(shift,dec,'sphere'))
    return (d.d.arcsec(chord)/3600.)**2,j


def audit(ra,dec):
    """For all three phases test row coverage including the neighboring 48-field row."""
    u,v=grid()
    us=np.r_[(np.arange(48)+.5)*7.5,u]
    vs=np.r_[np.full(48,-56.-35./60.-24./3600.),v]
    err=[]
    for phase in [0.,-.25,.25]:
        dd,j=nearest(ra,dec,phase)
        if np.sqrt(dd).max()>1.31:
            raise ValueError('design radius')
        rows=np.unique(np.r_[np.linspace(0,len(dd)-1,42,dtype=int),
              np.argsort(dec)[:9],np.argsort(-dd)[:10],np.argsort(np.minimum(ra,360.-ra))[:10]])
        a=d.o.SkyCoord(ra[rows],dec[rows],unit='deg')
        z=d.o.SkyCoord((us+phase*p.PERIOD)%360.,vs,unit='deg')
        dist=a[:,None].separation(z[None,:]).deg
        np.testing.assert_allclose(dd[rows],dist.min(axis=1)**2,atol=1.e-10,rtol=0.)
        if (dist.argmin(axis=1)<48).any():
            raise ValueError('next row can enter')
        err.append(abs(np.sqrt(dd[rows])-dist.min(axis=1)).max())
    return max(err)


def template(ra,dec,north=False):
    if north:
        dec=-60.-dec
    if ((dec< -55.)|(dec> -30.)).any():
        raise ValueError('declination support')
    x=nearest(ra,dec,.25)[0]
    y=nearest(ra,dec,-.25)[0]
    w,k=nearest(ra,dec,0.)
    return .5*(x-y),w,k//96


def collect(key,read_only=True,rebuild=False):
    tag,lo,hi=NEW[key]
    path=d.BASE/(key+'.npz')
    if read_only and not path.exists():
        raise ValueError('run racs_transfer_data')
    d.g.FILES.validate(d.g.raw(tag),tag)
    code=signature(d.version(tag),Path(__file__),lo,hi)
    z=d.g.pr.cached(path,code,lambda:d.build(tag,lo,hi))
    if rebuild:
        fresh=d.build(tag,lo,hi)
        if list(fresh)!=list(z):
            raise ValueError('stored fields')
        for k in z:
            np.testing.assert_equal(fresh[k],z[k])
        print(key,'fresh match',signature(*z.values()),flush=True)
    return d.validate(z,tag,lo,hi)


def select(v,key,case):
    tag,lo,hi=ALL[key]
    if case not in [*CASES,'south50','north50']:
        raise ValueError('setting')
    f,g=(20.,40.) if case=='faint' else (90. if case=='bright' else 40.,300.)
    radius=float(case[5:]) if case.startswith('match') else 10.
    k=(v['dec']>=lo)&(v['dec']<hi)&(abs(v['lat'])>20.)&(v['flux']>=f)&(v['flux']<g)
    k&=(v['near']>90.)&(v['sep']<=radius)&v['back']&(v['p_near']>90.)&(v['p_flux']>0.)
    if case!='all_gauss':
        k&=v['n']==1.
    alt=dict(compact_both=(v['major']<=28.)&(v['minor']<=28.)&(v['p_compact']>0.),
        ra0=v['ra']<180.,ra180=v['ra']>=180.,gal_plus=v['lat']>0.,gal_minus=v['lat']<0.,
        inner=(v['dec']>=lo+.5)&(v['dec']<hi-.5),south50=v['dec']< -50.,north50=v['dec']>=-50.)
    if case in alt:
        k&=alt[case]
    return np.flatnonzero(k)


def build(v,key,case):
    z=b.subset(v,select(v,key,case))
    ra,dec=z['ra'],z['dec']
    x,w,row=template(ra,dec,key=='N2')
    u=np.log(z['flux']/60.)
    terms=[x,w,u,u*u]
    sector=s.region(ra)
    if case in ['within','within_p']:
        sector=z['tile' if case=='within' else 'p_tile']
    if case=='shape':
        terms.extend([np.log(z['major']/25.),np.log(z['minor']/25.),z['radius']])
    i=sector*1000+np.floor((dec+60.)*(4 if case=='fine' else 2)).astype(int)
    y=b.responses(z)
    return b.Table(ra,dec,row,i,np.column_stack(terms),np.column_stack(list(y.values())),list(y))


def run(rebuild=False):
    rows=[]
    for key,(tag,_,_) in NEW.items():
        v=collect(key,False,rebuild)
        i=select(v,key,'main')
        old=d.collect(tag)
        ref='S2' if tag=='sumss' else 'N'
        j=select(old,ref,'main')
        for case in CASES:
            np.testing.assert_equal(select(old,ref,case),b.selection(old,ref,case))
        for name in ['ref_id','row']:
            if np.intersect1d(v[name][i],old[name][j]).size:
                raise ValueError('reused object')
        tab=build(v,key,'main')
        if key=='N2':
            x,e,_=b.b.template(tab.ra,-60.-tab.dec)
            np.testing.assert_allclose(np.column_stack([x,e]),tab.x[:,:2],atol=1.e-10)
        err=audit(tab.ra,-60.-tab.dec if key=='N2' else tab.dec)
        rows.append(dict(sample=key,bytes=(d.BASE/(key+'.npz')).stat().st_size,
             area=len(v['ra']),n=len(i),error=err,tiles=len(np.unique(v['tile'][i]))))
    print(rows,flush=True)
    if not rebuild:
        d.write('transfer_flow',rows)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in [[],['--rebuild']]:
        raise SystemExit('optional --rebuild only')
    run(bool(sys.argv[1:]))
