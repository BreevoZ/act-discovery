"""Pre-mask totals, uniform exposures and paired aperture summaries at fixed flux."""
from dataclasses import dataclass
import numpy as np
from . import radio_scatter_data as m
from .scatter_regression import grouped

b,d,a,rs=m.b,m.d,m.a,m.rs
REF=(10.,20.)
BRIGHT=(50.,200.)
SCALE=np.log(1.25)
MAPS=['Y','T','CIB','triple']
SLOTS=['on','off','pair']
POST=['n','flux','compact','log_flux','neighbor','cluster','controls']+[
    f'{key}_{band}_{j}' for key in SLOTS for band in MAPS for j in range(len(d.RADII))]
SOURCES=['T','half0','half1','all','abs','small','large','Y','CIB','triple']


def bins(cut):
    lo,hi=cut
    if not (lo in m.FLUX and hi in m.FLUX and hi>lo):
        raise ValueError('bin edges')
    return (m.FLUX[:-1]>=lo)&(m.FLUX[1:]<=hi)


def uniform(t,j,cells):
    out=np.zeros((len(cells),2,2,len(m.SCATTER)))
    for l in range(2):
        i=np.searchsorted(cells,t[f'cell{j}_{l}'])
        out[i,l]=t[f'sites{j}_{l}']
    return out


def amplitude(s,mode):
    if mode not in SOURCES:
        raise ValueError('unknown scatter statistic')
    cut=int(mode!='all')
    kind='abs' if mode=='abs' else 'sq'
    key=dict(Y='y4',CIB='cib4',triple='triple').get(mode,'tsznull')
    j=dict(small=0,large=2).get(mode,1)
    suffix=f'{kind}_{key}_{j}'
    v=s[:,int(mode[-1]),cut] if mode.startswith('half') else s[:,:,cut].sum(axis=1)
    h=v[:,m.SCATTER.index(suffix)]/np.maximum(1.,v[:,0])
    return h if kind=='abs' else np.sqrt(h)


def pre(t,j,cells,stable):
    key=t['group'+str(j)]
    vals=t['exposure'+str(j)]
    ok=(key%2>0) if stable else np.ones(len(key),bool)
    n=len(m.FLUX)-1
    ix=np.searchsorted(cells,key//100)*n+(key%100)//2
    return grouped(vals[ok],ix[ok],n*len(cells)).reshape(len(cells),n,-1)


def post(data,j,cells,variant='main'):
    cut={'six':1,'ten':2}.get(variant,0)
    use,valid=a.selection(data,cut,4 if variant=='all4' else 2)
    if variant=='stable':
        use&=(data['neighbor']>3.)&(data['cluster']>10.)
    if variant=='compact':
        use&=data['compact']>0.
    sky=rs.sky_blocks(data['ra'][use],data['dec'][use],*m.GRIDS[j])
    ix=np.searchsorted(cells,sky)
    np.testing.assert_equal(cells[ix],sky)
    flux=data['flux'][use]
    n=len(m.FLUX)-1
    code=ix*n+np.searchsorted(m.FLUX,flux,side='right')-1
    pair=a.matched(data['field'][use],valid[use])
    features=np.column_stack([np.ones(len(flux)),flux,data['compact'][use],np.log(flux),
                     data['neighbor'][use]<=3.,data['cluster'][use]<=10.,
                     valid[use].sum(axis=1),pair.reshape(len(pair),-1)])
    x=grouped(features,code,n*len(cells)).reshape(len(cells),n,-1)
    np.testing.assert_equal(x.shape[2],len(POST))
    return x


def longitude(cells,j):
    width,offset=m.GRIDS[j]
    dec=(cells//1000+.5)*width-90.+offset
    div=np.maximum(1,np.rint(360./width*np.cos(np.deg2rad(dec))))
    return ((cells%1000+.5)*360./div+offset)%360.


@dataclass
class Sample:
    grid: int
    cells: np.ndarray
    sky: np.ndarray
    pre: np.ndarray
    post: np.ndarray

    def support(self,min_sky=50,min_radio=10):
        ok=self.sky[:,:,1,0].min(axis=1)>=min_sky
        for cut in (REF,BRIGHT):
            ok&=self.pre[:,bins(cut),0].sum(axis=1)>=min_radio
        return ok

    def values(self,mask,band):
        base=self.pre if mask else self.post
        return base[:,bins(band)].sum(axis=1)


def collect(t,data,variant='main',j=0):
    cells=np.unique(np.r_[t['group'+str(j)]//100,t[f'cell{j}_0'],t[f'cell{j}_1']])
    sky=uniform(t,j,cells)
    x=pre(t,j,cells,variant=='stable')
    q=post(data,j,cells,variant)
    cut={'six':1,'ten':2}.get(variant,0)
    if (q[:,:,0]>x[:,:,m.COUNT.index('both'+str(cut))]).any():
        raise ValueError('exceeds eligible')
    for k in [0,1]:
        if (sky[:,k,0,0]<sky[:,k,1,0]).any():
            raise ValueError('sky count')
    ra=longitude(cells,j)
    dec=(cells//1000+.5)*6.-90.+m.GRIDS[j][1]
    np.testing.assert_array_equal(rs.sky_blocks(ra,dec,*m.GRIDS[j]),cells)
    return Sample(j,cells,sky,x,q)
