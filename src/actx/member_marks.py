"""Z34. Source-level completeness, selection and close spectroscopic companions."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import member_shells as sh,dipole_marks as dm,cylinder as c
from .measure import sky_blocks
from .geometry import ARCMIN
from .compact import signature,write_csv

OUT=c.OUT
PERMUTATION=804983
CHECK=614329
INNER=3.
CAP=3
COMPONENTS=['D','I','Z','L']
LABELS=COMPONENTS+['U','shuffle','cap','N','F','H','binary','product']
WINDOWS=[(0.,24.),(84.,108.),(108.,np.inf)]
CLOSE=['N','F','H']
SIZE=2138627
CHUNK=32000


def stamp():
    return signature(Path(__file__),Path(dm.__file__),Path(sky_blocks.__code__.co_filename),
        c.key('lrg'),sh.stamp(),INNER,CAP,PERMUTATION,CHECK,WINDOWS,LABELS)


def labels(tab):
    keys=[sky_blocks(tab.ra.values,tab.dec.values),tab.north.values,tab.ntile.values,
          tab.fraction.values,np.floor(10*tab.z.values).astype(int)]
    return pd.DataFrame(dict(enumerate(keys))).groupby(list(range(len(keys))),sort=False).ngroup().values


def relative(x,group):
    mean=(np.bincount(group,weights=x)/np.bincount(group))[group]
    y=x/mean-1.
    np.testing.assert_allclose(np.bincount(group,weights=y),0.,atol=1.e-8)
    return y,mean


def factors(tab,group):
    """A product expansion of W - 1. Restore local completeness last."""
    R,C,I,Z=[tab[t].to_numpy() for t in ['R','C','I','Z']]
    u,avg=relative(C,group)
    reduced,_=relative(np.minimum(C,2.),group)
    y=R*avg
    out=dict(D=y-1.,I=y*(I-1.),Z=y*I*(Z-1.),L=R*I*Z*(C-avg))
    np.testing.assert_allclose(1.+sum(out.values()),tab.weight.values,atol=1.e-13,rtol=1.e-13)
    target=np.argsort(group,kind='stable')
    donor=np.lexsort((np.random.default_rng(PERMUTATION).random(len(group)),group))
    np.testing.assert_array_equal(group[target],group[donor])
    perm=np.empty_like(u)
    perm[target]=u[donor]
    np.testing.assert_allclose(np.bincount(group,weights=perm),0.,atol=1.e-8)
    return {**out,'U':u,'shuffle':perm,'cap':reduced}


def counts(v,chi,chunk=CHUNK):
    """Each unordered pair contributes once to each member. Self identity is a row index."""
    if len(chi)!=len(v) or not np.isfinite(chi).all() or (chi<=0.).any():
        raise ValueError('spectral position')
    tree=cKDTree(v)
    chord=2.*np.sin(.5*INNER*ARCMIN)
    n=len(chi)
    total=np.zeros((n,len(WINDOWS)),np.int32)
    for begin in range(0,n,chunk):
        j=np.arange(begin,min(begin+chunk,n))
        near=tree.query_ball_point(v[j],chord+1.e-10,workers=3,return_sorted=True)
        i1=np.repeat(j,list(map(len,near)))
        i2=np.concatenate(near).astype(int)
        take=i1<i2
        p,q=i1[take],i2[take]
        sep=v[p]-v[q]
        valid=np.einsum('ij,ij->i',sep,sep)<chord**2
        dist=abs(chi[p]-chi[q])
        for h,(a,b) in enumerate(WINDOWS):
            ok=valid&(dist>=a)&(dist<b)
            np.add.at(total[:,h],p[ok],1)
            np.add.at(total[:,h],q[ok],1)
    if (total.sum(axis=0)%2).any() or (total<0).any():
        raise ArithmeticError('pair conservation')
    return total


def direct(tab,indices):
    """Independent declination ranges and haversine distance. No reuse of Cartesian coordinates."""
    y,x,r=tab.dec.values,tab.ra.values,tab.chi.values
    key=np.argsort(y)
    yy=y[key]
    ans=[]
    for j in indices:
        a,b=np.searchsorted(yy,y[j]+np.array([-.051,.051]))
        k=key[a:b]
        lat=np.deg2rad(y[k])
        now=np.deg2rad(y[j])
        hav=np.sin(.5*(now-lat))**2+np.cos(now)*np.cos(lat)*np.sin(np.deg2rad((x[k]-x[j])*.5))**2
        sep=2*np.arcsin(np.sqrt(np.clip(hav,0.,1.)))
        h=k[(k!=j)&(sep<INNER*ARCMIN)]
        d=np.abs(r[h]-r[j])
        ans.append([np.count_nonzero(d<24.),np.count_nonzero((d>=84.)&(d<108.)),np.count_nonzero(d>=108.)])
    return np.array(ans)


def companion(x,u):
    n,f,h=np.minimum(x,CAP).astype(float).T
    return dict(N=n,F=f,H=h,binary=(n>0.).astype(float),product=n*u)

def partitions(tab):
    yield 'all',np.ones(len(tab),bool)
    yield 'ngc',tab.north.values
    yield 'sgc',~tab.north.values
    for k in np.unique(tab.ntile):
        yield 'tile'+str(k),tab.ntile.values==k
    for i,(lo,hi) in enumerate(zip(sh.ZEDGES,sh.ZEDGES[1:])):
        yield 'z'+str(i),(tab.z.values>=lo)&(tab.z.values<hi)
    for window in (24.,108.):
        full=c.clearance(tab,'lrg',window)
        yield 'full'+str(int(window)),full
        yield 'edge'+str(int(window)),~full


def audit(tab,group,unclipped,marks,ncheck):
    n=np.bincount(group)
    var=np.bincount(group,marks['U']**2)
    peak=np.max(abs(np.bincount(group,marks['U'])))
    for key,sel in partitions(tab):
        local=group[sel]
        u=marks['U'][sel]
        row=dict(sample=key,n=len(local),strata=len(np.unique(local)),single=(n[local]==1).sum(),
             variable=(var[local]>1.e-12).sum(),mean_weight=tab.weight.values[sel].mean(),
             min_C=tab.C.values[sel].min(),max_C=tab.C.values[sel].max(),
             share_cap=(tab.C.values[sel]>2.).mean(),peak_imbalance=peak,checked_all=ncheck)
        for j,name in enumerate(CLOSE):
            v=unclipped[sel,j]
            row.update({name+'_raw':v.mean(),name+'_nonzero':(v>0).mean(),
                      name+'_tail':(v>CAP).mean(),name+'_max':v.max()})
        for key,v in marks.items():
            q=v[sel]
            row[key+'_mean']=np.mean(q)
            row[key+'_sd']=np.std(q)
            row[key+'_u']=np.corrcoef(q,u)[0,1] if np.std(q)*np.std(u)>0. else 0.
        yield row


def prepare():
    tag='lrg'
    tab=c.sources(tag)
    if len(tab)!=SIZE or not tab.id.is_unique or tag not in dm.r.TAGS[:2]:
        raise ValueError('input rows')
    tab['tracer']=dm.r.TAGS.index(tag)
    enriched=dm.enrich(tab)
    g=enriched.groupby(['north','ntile']).R.agg(['min','max'])
    if (g['max']-g['min']).max()>1.e-12:
        raise ValueError('tile scale')
    group=labels(enriched)
    marks=factors(enriched,group)
    raw=counts(c.points(tab.ra.values,tab.dec.values),tab.chi.values)
    check=np.unique(np.r_[np.random.default_rng(CHECK).choice(len(tab),512,replace=False),
          np.argmax(raw,axis=0),np.argmax(enriched.C.values),np.argmin(tab.ra.values),
          np.argmax(tab.ra.values),np.argmin(tab.dec.values),np.argmax(tab.dec.values)])
    np.testing.assert_array_equal(direct(tab,check),raw[check])
    marks.update(companion(raw,marks['U']))
    if list(marks)!=LABELS:
        raise ArithmeticError('attribute order')
    info=pd.DataFrame(audit(enriched,group,raw,marks,len(check)))
    v=np.column_stack(list(marks.values()))
    if not np.isfinite(v).all() or not np.isfinite(info.iloc[:,1:].to_numpy()).all():
        raise ArithmeticError('nonfinite marks')
    info['digest']=signature(tab.id.values,v)
    info['version']=stamp()
    return tab,v,info


def checked():
    tab,v,info=prepare()
    ref=pd.read_csv(OUT/'member_marks.csv')
    for key in info:
        if key in ['sample','digest','version']:
            np.testing.assert_array_equal(info[key],ref[key])
        else:
            np.testing.assert_allclose(info[key],ref[key],rtol=1.e-9,atol=1.e-11)
    return tab,v


if __name__=='__main__':
    _,_,result=prepare()
    print(result[['sample','n','strata','variable','share_cap','N_raw','F_raw','H_raw','N_u','F_u','H_u']].to_string(index=False))
    write_csv(OUT/'member_marks.csv',result)
