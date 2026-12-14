"""Z75c. Competing ACT S exclusions via deletion in an exact pixel cover."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import radio_spectral_sites as h

e,f,s,a,q,o=h.e,h.f,h.s,h.a,h.q,h.o
CASES=['main','larger','ninety','wide','native','retain','island','unambiguous']
R=3.7
H=2.97


def raster(x,y,ra,dec,check=False):
    """Pairwise claim of an overlap from a failed native pixel, including seams."""
    shape=x.shape
    if shape!=y.shape or shape!=ra.shape or shape!=dec.shape or x.ndim!=1:
        raise ValueError('pair vectors')
    dx=np.arange(-18,19)[None,None,:]
    dy=np.arange(-6,7)[None,:,None]
    x,y,ra,dec=[v[:,None,None] for v in (x,y,ra,dec)]
    lat=(y-7560.)*e.STEP
    ang=np.deg2rad(dec)
    u=(21600.-x)*e.STEP-np.deg2rad(ra)
    pixel=lat+dy*e.STEP
    def hit(a,b,diff,radius,strict):
        v=np.sin((a-b)*.5)**2+np.cos(a)*np.cos(b)*np.sin(diff*.5)**2
        t=np.sin(radius*o.geo.ARCMIN*.5)**2
        return v<t if strict else v<=t
    site=hit(lat,pixel,dx*e.STEP,H,True)
    aperture=hit(ang,pixel,u-dx*e.STEP,R,False)
    if site[:,:,[0,-1]].any() or site[:,[0,-1]].any():
        raise ArithmeticError('disk clipped')
    if check:
        # Independently evaluate all pixel distances, using atan2 on the sphere.
        px=((21600.-x-dx)/120.)%360.
        py=(y+dy-7560.)/120.
        d=abs(o.geo.vector((21600.-x)/120.,(y-7560.)/120.,px,py))
        v=abs(o.geo.vector(ra,dec,px,py))
        np.testing.assert_equal(site,d<H)
        np.testing.assert_equal(aperture,v<=R)
    return (site&aperture).any(axis=(1,2))


@dataclass
class Hits:
    position: np.ndarray
    component: np.ndarray
    native: np.ndarray
    translated: np.ndarray
    required: np.ndarray
    ambiguous: np.ndarray
    size: int
    candidates: int

    def any(self,use):
        n=np.bincount(self.position[use],minlength=self.size)
        return n>0


def incidences(tab,ra,dec):
    x,y=tab.x.to_numpy(),tab.y.to_numpy()
    u=((21600.-x)/120.)%360.
    v=(y-7560.)/120.
    t=cKDTree(o.rb.xyz(u,v))
    edges=t.query_ball_point(o.rb.xyz(ra,dec),2.*np.sin((R+H+1.e-7)*o.geo.ARCMIN*.5),
                             workers=3,return_sorted=True)
    i=np.repeat(np.arange(len(ra)),list(map(len,edges)))
    j=np.concatenate(edges).astype(int)
    keep=np.zeros(len(i),bool)
    for start in range(0,len(i),512):
        k=slice(start,start+512)
        keep[k]=raster(x[j[k]],y[j[k]],ra[i[k]],dec[i[k]],True)
    i,j=i[keep],j[keep]
    rho=60.*abs(o.geo.vector(ra[i],dec[i],u[j],v[j]))
    d=60.*abs(o.geo.vector(ra[i],dec[i],u[j]-.5/120.,v[j]+.5/120.))
    if np.any(rho>60.*(R+H)+1.e-7):
        raise ArithmeticError('outside disk')
    ambiguous=tab.component.isin(tab.component[~tab.required]).to_numpy()
    return Hits(i,tab.component.to_numpy()[j],rho,d,tab.required.to_numpy()[j],
                ambiguous[j],len(ra),len(keep))


def parts(hit,case):
    """M identifies the near-center disk and B the remaining rejection."""
    r={'larger':60.,'ninety':90.,'wide':120.}.get(case,40.)
    close=(hit.native if case=='native' else hit.translated)<=r
    if case=='retain':
        close&=hit.required
    omit=close
    if case=='island':
        code=hit.position*(1+hit.component.max(initial=0))+hit.component
        omit=np.isin(code,code[close])
    m=hit.any(close)
    b=hit.any(~omit)
    fail=hit.any(slice(None))
    np.testing.assert_equal(fail,m|b)
    return dict(fail=fail,found=m,background=b,overlap=m&b,unique=m&~b,rest=b&~m,
                ambiguous=hit.any(hit.ambiguous))


def chance(m,fail,valid):
    """M times the proportion of the other local control positions that pass."""
    n=valid[:,1:].sum(axis=1)
    if not valid[:,0].all() or np.any(n<2):
        raise ValueError('insufficient positions')
    clear=(valid&~fail).astype(float)
    clear[:,0]=0.
    g=valid.astype(float)
    g[:,0]=0.
    return m*(clear.sum(axis=1,keepdims=True)-clear)/(n[:,None]-g)


def values(v,flags,valid):
    maps={k:z.reshape(valid.shape)&valid for k,z in v.items()}
    np.testing.assert_equal(maps['fail'],valid&(flags&4==0))
    maps['chance']=chance(maps['found'],maps['fail'],valid)
    maps['residual']=maps['unique']-maps['chance']
    y=h.collapse(maps,valid)
    return y,maps


def assess(tab,z,row,meta,out):
    ra,dec,flags,valid=h.queries(z,row.index)
    hit=incidences(tab,ra.ravel(),dec.ravel())
    for case in CASES:
        y,maps=values(parts(hit,case),flags,valid)
        keep=~maps['ambiguous'].any(axis=1) if case=='unambiguous' else np.ones(len(ra),bool)
        np.testing.assert_allclose(y['fail'],-row.y[:,row.names.index('S_gap')],atol=1.e-14)
        base=dict(**meta,case=case,n=keep.sum())
        if case=='main':
            match=h.query(tab,ra,dec,.5,False)
            np.testing.assert_equal(maps['found'],valid&(match['distance']<=40.))
            stats=dict(**base,slots=valid.sum(),candidates=hit.candidates,pixel_pairs=len(hit.position),
                       ambiguous=maps['ambiguous'].any(axis=1).sum())
            for k in ['found','background','overlap','unique','rest','fail']:
                stats[k]=maps[k][:,0].sum()
                stats[k+'_off']=maps[k][:,1:].sum()
            out['cover'].append(stats)
        terms=list(y)
        response=np.column_stack(list(y.values()))[keep]
        for scale in a.GRID if case=='main' else a.GRID[:1]:
            fit=q.regression(row.x[keep],response,row.strata[keep],s.region(row.ra[keep],*scale))
            z0=np.vstack([fit.value,fit.delete])
            for total,x,b in [('fail','unique','background'),('fail','found','rest'),
                              ('found','unique','overlap'),('background','rest','overlap'),
                              ('unique','chance','residual')]:
                j,k,l=[terms.index(t) for t in [total,x,b]]
                np.testing.assert_allclose(z0[:,j],z0[:,k]+z0[:,l],atol=1.e-10)
            for i,k in enumerate(terms):
                detail=dict(**base,term=k,value=fit.value[i],se=fit.se[i],
                     min_delete=fit.delete[:,i].min(),max_delete=fit.delete[:,i].max())
                if scale==a.GRID[0]:
                    out['overlap'].append(dict(**detail,mean=response[:,i].mean()))
                if case=='main' and '_' not in k:
                    out['overlap_grid'].append(dict(**detail,width=scale[0],offset=scale[1],
                                             regions=len(fit.parent)))


def run():
    tab=h.centers()['S']
    out={k:[] for k in ['overlap','overlap_grid','cover']}
    for area in h.d.AREAS:
        z,raw=h.d.collect(area)
        for band in ['original','faint']:
            row=(s.rows(z,raw,'main','mask') if band=='original' else
                 f.rows(z,raw,band,'main','mask'))
            assess(tab,z,row,dict(area=area,band=band),out)
    print(pd.DataFrame(out['cover']).to_string(index=False),flush=True)
    for key,rows in out.items():
        f.write(key,rows)


if __name__=='__main__':
    run()
