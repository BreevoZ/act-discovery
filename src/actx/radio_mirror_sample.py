"""Z79. Survey count samples closed under a reflection of the pointing grid."""
from dataclasses import dataclass
import numpy as np
from . import radio_parity_sample as b

p,g,s=b.p,b.g,b.s
P=p.PERIOD
STEPS=[(2,0),(3,0),(3,1.5),(4,0),(4,2),(6,0),(6,3)]
CASES=['main','fainter','brighter','bright','total','compact','resolved',
       'interior','high','gal_plus','gal_minus','ra0','ra180',
       'wide','shifted','whole','naive','oddaxis','evenaxis']
AREAS=['overlap','extension']
LIMITS={'overlap':(-40.,-30.),'extension':(-48.,-40.)}
FLUX={'nvss':30.,'sumss':40.}
STEP=1.25


def latitude(r,d):
    return g.o.SkyCoord(r,d,unit='deg').galactic.b.deg


def reflect(ra,width=P/2.,shift=0.):
    if width not in [P,P/2.] or shift not in [0.,P/2.]:
        raise ValueError('meridian')
    delta=((ra-shift+width/2.)%width)-width/2.
    axis=(np.rint((ra-delta)/(P/2.))*(P/2.))%360.
    valid=np.abs(delta)<width/2.-1.e-9
    return (ra-2.*delta)%360.,axis,valid


def geometry(ra,dec):
    v=dict(ra=ra%360.,dec=dec,lat=latitude(ra,dec))
    ra=v['ra']
    v['q'],v['d'],v['row']=b.template(ra,dec)
    for name,width,shift in [('main',P/2.,0.),('wide',P,0.),('shifted',P,P/2.)]:
        mir,axis,valid=reflect(ra,width,shift)
        x,axis2,eligible=reflect(mir,width,shift)
        np.testing.assert_equal(eligible,valid)
        np.testing.assert_allclose(((ra-x+180.)%360.-180.)[valid],0.,atol=1.e-10)
        np.testing.assert_allclose(((axis-axis2+180.)%360.-180.)[valid],0.,atol=1.e-10)
        q,d,_=b.template(mir,dec)
        np.testing.assert_allclose(q,-v['q'],atol=1.e-10,rtol=0.)
        np.testing.assert_allclose(d,v['d'],atol=1.e-10,rtol=0.)
        v[name]=(latitude(mir,dec),axis,valid)
    u=np.floor(ra/P)*P+.5*P
    # The half-period in RA bounds the entire great-circle displacement.
    v['full']=np.abs(latitude(u,dec))>22.
    if (v['full']&(abs(v['lat'])<=20.)).any():
        raise ArithmeticError('whole period support')
    v['center']=u
    return v


def data(tag):
    area={'nvss':'north','sumss':'south'}[tag]
    _,z=g.b.h.catalog(area)
    lo=-40. if tag=='nvss' else -48.
    i=np.flatnonzero((z['dec']>=lo)&(z['dec']< -30.))
    v=geometry(z['ra'][i],z['dec'][i])
    v.update(total=z['flux'][i],compact=z['compact'][i]>0.,index=i)
    v['flux']=g.metadata(tag,z,i)['flux_36_cm'] if tag=='sumss' else v['total']
    if not np.all(np.isfinite(v['flux'])):
        raise ValueError('count flux')
    return v


@dataclass
class Sample:
    threshold: float
    i: np.ndarray
    q: np.ndarray
    axis: np.ndarray
    f: np.ndarray
    row: np.ndarray
    before: int


def select(v,tag,area,case):
    if case not in CASES or (tag=='nvss' and area=='extension'):
        raise ValueError('area or case')
    lo,hi=LIMITS[area]
    if case=='interior':
        lo+=.5
        hi-=.5
    f=v['total'] if case=='total' else v['flux']
    threshold=FLUX[tag]*{'fainter':.75,'brighter':1.5,'bright':2.5}.get(case,1.)
    use=(v['dec']>=lo)&(v['dec']<hi)&(f>=threshold/STEP)
    lat=30. if case=='high' else 20.
    cut='main' if case not in ['wide','shifted'] else case
    mir,axis,ok=v[cut]
    use&=abs(v['lat'])>lat
    before=int(np.sum(use&(f>=threshold)))
    if case=='whole':
        axis=v['center']
        use&=v['full']
    else:
        use&=ok
        if case!='naive':
            use&=abs(mir)>lat
    if case in ['compact','resolved']:
        use&=v['compact']==(case=='compact')
    if case in ['gal_plus','gal_minus']:
        use&=(v['lat']>0.)==(case=='gal_plus')
    if case in ['ra0','ra180']:
        use&=(axis<180.)==(case=='ra0')
    if case in ['oddaxis','evenaxis']:
        # Complementary axis classes. Either class keeps both mirror sides.
        use&=(np.rint(axis/(P/2.)).astype(int)%2)==int(case=='oddaxis')
    i=np.flatnonzero(use)
    return Sample(threshold,i,v['q'][i],axis[i],f[i],v['row'][i],before)
