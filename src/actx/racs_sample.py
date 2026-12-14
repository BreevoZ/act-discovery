"""Z80. Contrasts at anchors selected by the third instrument only."""
from dataclasses import dataclass
import numpy as np
from . import racs_data as d,radio_parity_sample as b

s,q,p=b.s,b.q,b.p
GRID=b.r.a.GRID
KEYS=['ln_ratio','west']
CASES=['main','match5','match15','match30','no_iso','far','match3','all_gauss',
       'compact_ref','compact_pair','compact_both','bright','mid','faint','single',
       'ra0','ra180','gal_plus','gal_minus','lat30','fine','local','within','within_p',
       'small_tile','large_tile','trend','inner','phase_pos','projected','shape']


@dataclass
class Table:
    ra: np.ndarray
    dec: np.ndarray
    row: np.ndarray
    stratum: np.ndarray
    x: np.ndarray
    y: np.ndarray
    names: list


def selection(v,key,case):
    if case not in CASES:
        raise ValueError('case')
    h=d.cuts(v,key)
    if case.startswith('match'):
        h['close']=v['sep']<=float(case[5:])
    if case in ['no_iso','far']:
        limit=180. if case=='far' else -1.
        h['isolated']=v['near']>limit
        h['partner_isolated']=v['p_near']>limit
    if case=='all_gauss':
        h.pop('gaussian')
    if case=='faint':
        h['flux']=(v['flux']>=20.)&(v['flux']<40.)
    use=np.logical_and.reduce(list(h.values()))
    compact=(v['major']<=28.)&(v['minor']<=28.)
    small=v['p_compact']>0.
    lo,hi=d.SETS[key][1:]
    mask=dict(compact_ref=compact,compact_pair=small,
              compact_both=compact&small,bright=v['flux']>=90.,mid=v['flux']<90.,
              single=v['single'],gal_plus=v['lat']>0.,gal_minus=v['lat']<0.,
              ra0=v['ra']<180.,ra180=v['ra']>=180.,lat30=abs(v['lat'])>30.,
              small_tile=v['radius']<=2.,large_tile=v['radius']>2.,
              inner=(v['dec']>=lo+.5)&(v['dec']<hi-.5))
    if case in mask:
        use&=mask[case]
    i=np.flatnonzero(use)
    if case=='main':
        np.testing.assert_equal(i,d.primary(v,key))
    return i


def covariates(z,case):
    ra,dec=z['ra'],z['dec']
    r,d1=(z['p_ra'],z['p_dec']) if case=='phase_pos' else (ra,dec)
    odd,even,row=b.template(r,d1,'projected' if case=='projected' else 'sphere')
    u=np.log(z['flux']/60.)
    x=[odd,even,u,u*u]
    sector=s.region(ra,9 if case=='local' else 18)
    if case in ['within','within_p']:
        sector=z['tile' if case=='within' else 'p_tile']
    if case=='trend':
        x.extend([dec,(ra%18.)/18.])
    if case=='shape':
        x.extend([np.log(z['major']/25.),np.log(z['minor']/25.),z['radius']])
    band=np.floor((dec+60.)*(4 if case=='fine' else 2)).astype(int)
    return np.column_stack(x),sector*1000+band,row


def responses(z):
    flux=z['flux']
    # Logs are numerical ratios in mJy with an explicit peak proxy.
    t=np.log(z['p_flux']/flux)
    y=dict(ln_ratio=t,west=z['west'],north=z['north'],sep=z['sep'],
         abs_west=abs(z['west']),abs_north=abs(z['north']),
         clipped=np.clip(t,-.6,.6),p_compact=z['p_compact'],
         ref_ratio=np.log(flux/z['peak']),ref_wide=z['major']>28.,
         ref_major=z['major'],ref_minor=z['minor'],ref_noise=z['noise'],
         radius=z['radius'],p_error=z['p_error']/z['p_flux'],dec=z['dec'])
    if 'p_peak' in z:
        size=np.log(z['p_flux']/z['p_peak'])
        norm=np.sin(np.deg2rad(abs(z['p_dec'])))/45.
        y.update(ln_peak=np.log(z['p_peak']/flux),
             ln_peaks=np.log(z['p_peak']/z['peak']),ln_size=size,
             same=z['p_peak']==z['p_flux'],major=z['p_major']*norm,minor=z['p_minor']/45.,
             noise=p.excess(z['p_peak'],z['p_peakerr']))
        np.testing.assert_allclose(y['ln_ratio'],y['ln_peak']+size,atol=1.e-12)
    return y


def table(z,case,y):
    x,h,row=covariates(z,case)
    return Table(z['ra'],z['dec'],row,h,x,np.column_stack(list(y.values())),list(y))


def subset(v,i):
    return {k:a[i] for k,a in v.items()}


def build(v,key,case):
    z=subset(v,selection(v,key,case))
    return table(z,case,responses(z))


def triple(a,c):
    """Vector differences in the same RACS tangent plane, with a direct bearing check."""
    ia,ic=d.primary(a,'S1'),d.primary(c,'N')
    ids,j,k=np.intersect1d(a['ref_id'][ia],c['ref_id'][ic],assume_unique=True,return_indices=True)
    z,u=subset(a,ia[j]),subset(c,ic[k])
    for key in ['ref_id','flux','ra','dec','tile']:
        np.testing.assert_equal(z[key],u[key])
    y={}
    for term in ['ln_ratio','west','north']:
        f,d1=responses(z)[term],responses(u)[term]
        y['sumss_'+term],y['nvss_'+term],y['diff_'+term]=f,d1,f-d1
    np.testing.assert_allclose(y['diff_ln_ratio'],np.log(z['p_flux']/u['p_flux']),atol=1.e-12)
    off=d.o.geo.vector(u['p_ra'],u['p_dec'],z['p_ra'],z['p_dec'])*60.
    y.update(direct_west=off.real,direct_north=off.imag,
             delta_west=off.real-y['diff_west'],delta_north=off.imag-y['diff_north'],
             diff_peak=np.log(z['p_peak']/u['p_flux']))
    return table(z,'main',y)
