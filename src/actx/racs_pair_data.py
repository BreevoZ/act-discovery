"""Z105. Disjoint pair astrometry in the tangent plane of RACS-low1."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import racs_at20_sample as m
from .compact import ROOT,write_csv

d,u=m.d,m.u


def write(key,rows):
    write_csv(ROOT/'results'/('racs_pair_'+key+'.csv'),pd.DataFrame(rows))


def vector(ra,dec,x,y):
    """Arcseconds. North + i East, so astronomical PA increases in argument."""
    val=-60.j*u.o.geo.vector(ra,dec,x,y)
    p=u.o.SkyCoord(ra,dec,unit='deg')
    q=u.o.SkyCoord(x,y,unit='deg')
    check=p.separation(q).arcsec*np.exp(1.j*p.position_angle(q).rad)
    np.testing.assert_allclose(val,check,rtol=1.e-9,atol=1.e-7)
    return val


def components(a,b,angle):
    """Real projections in a major and minor basis oriented eastwards from north."""
    h=np.exp(-1.j*np.deg2rad(angle))
    x=a*h
    y=b*h
    along=x.real*y.real
    across=x.imag*y.imag
    return dict(q=along-across,along=along,across=across,dot=along+across,
                q45=(x*y).imag,turn=(x.conj()*y).imag,
                ea=(x*x).real,eb=(y*y).real,aa=abs(a)**2,bb=abs(b)**2)


def sky(w):
    x=u.b.matched()
    i=w['index'].values
    np.testing.assert_array_equal(x['id'][i],w.r1)
    np.testing.assert_array_equal(x['p_id'][i],w.r2)
    w=w.copy()
    for k in ['major','minor','pa','p_ra','p_dec','p_native','p_axis']:
        w[k]=x[k][i]
    mid=d.mid.collect().set_index('id').loc[w.mid_id]
    np.testing.assert_allclose(mid.total_flux,w.mid_flux,atol=1.e-10)
    w['mid_ra']=mid.ra.values
    w['mid_dec']=mid.dec_corr.values
    w['elong']=np.log(w.major/w.minor)
    if (w.elong<0).any() or not np.isfinite(w[['pa','elong']].values).all():
        raise ValueError('fitted axis')
    for key,a,b,r in [('low2','p_ra','p_dec','sep'),('mid','mid_ra','mid_dec','mid_sep'),
                    ('native','p_ra','p_native',None)]:
        val=vector(w.ra.values,w.dec.values,w[a].values,w[b].values)
        if r:
            np.testing.assert_allclose(abs(val),w[r],atol=1.e-7)
        w['z_'+key]=val
    return w


def median(z,axis=None):
    return np.nanmedian(z.real,axis=axis)+1.j*np.nanmedian(z.imag,axis=axis)


def neighbors(w,g,valid,count=100):
    if len(valid)!=len(w) or (valid&g).any():
        raise ValueError('calibration overlap')
    pos=u.o.rb.xyz(w.ra.values,w.dec.values)
    index=np.flatnonzero(valid)
    if len(index)<count:
        raise ValueError('candidate count')
    dist,j=cKDTree(pos[index]).query(pos[g],k=count,workers=3)
    return u.b.d.arcsec(dist)/3600.,index[j]


def local(arr,i,dist,number=50,minimum=20,radius=5.):
    if not 0<minimum<=number<=i.shape[1]:
        raise ValueError('local support parameters')
    valid=dist[:,:number]<=radius
    n=valid.sum(axis=1)
    keep=n>=minimum
    out=np.full(len(n),np.nan+1.j*np.nan)
    if keep.any():
        used=arr[i[keep,:number]]
        out[keep]=median(np.where(valid[keep],used,np.nan+1.j*np.nan),axis=1)
    return out,n


def group_center(z,labels,valid,g,minimum=20):
    values=np.full(len(z),np.nan+1.j*np.nan)
    for label in np.unique(labels[g]):
        ok=labels==label
        if (ok&valid).sum()>=minimum:
            values[ok]=median(z[ok&valid])
    return values[g]


def targets(w):
    g=w.at20.values
    t=w[g].copy().reset_index(drop=True)
    z=m.a.collect().iloc[t.at_row]
    np.testing.assert_array_equal(z.name,t.at_name)
    t['z_at']=vector(t.ra.values,t.dec.values,z.ra.values,z.dec.values)
    np.testing.assert_allclose(abs(t.z_at),t.at_sep,atol=1.e-7)
    t['a']=t.z_at-t.z_low2
    s=u.o.SkyCoord(t.p_ra,t.p_dec,unit='deg').separation(u.o.SkyCoord(z.ra,z.dec,unit='deg')).arcsec
    np.testing.assert_allclose(s,abs(t.a),atol=1.e-7,rtol=1.e-8)
    dist,i=neighbors(w,g,~g)
    if not (dist[:,1:]>=dist[:,:-1]).all():
        raise ArithmeticError('calibration order')
    diff=w.z_mid.values
    for k in [25,50,100]:
        center,n=local(diff,i,dist,k)
        t['n'+str(k)]=n
        t['c'+str(k)]=center
    t['b']=t.z_mid-t.c50
    t['d50']=dist[np.arange(len(t)),np.maximum(0,t.n50.values-1)]
    t['c2']=local(w.z_low2.values,i,dist)[0]
    t['ctile']=group_center(diff,w.tile.values,~g,g)
    t['cfield']=group_center(diff,w.p_field.values,~g,g)
    for j in range(2):
        tmp,n=local(diff,i[:,j::2],dist[:,j::2],25,10)
        t['cpart'+str(j)]=tmp
    if (len(t),(t.compact&(t.resolved==1)).sum())!=(430,200):
        raise ValueError('Z104 membership')
    return t


def collect():
    return targets(sky(m.collect()[0]))


def run():
    t=collect()
    audit=[]
    chk=t[['r1','at_name','resolved','compact','n50','d50','pa','major','minor','elong']].copy()
    for key in ['z_low2','z_mid','z_at','c50','ctile','cfield','a','b']:
        v=t[key].values
        chk[key+'_north']=v.real
        chk[key+'_east']=v.imag
        for tag,ok in [('all',np.ones(len(t),bool)),('main',t.compact.values&(t.resolved.values==1))]:
            x=v[ok]
            z=x[np.isfinite(x)]
            a=median(z)
            audit.append(dict(key=key,group=tag,total=len(x),retained=len(z),
                median_n=a.real,median_e=a.imag,mean_n=z.real.mean(),mean_e=z.imag.mean(),
                rms=np.mean(abs(z)**2)**.5,median=np.median(abs(z)),maximum=max(abs(z))))
    write('offsets',chk)
    write('audit',audit)
    print('calibration',t.n50.describe().to_dict())
    print(pd.DataFrame(audit).query("group=='main'").to_string(index=False))


if __name__=='__main__':
    run()
