"""Z84. Radio-only calibration with withheld sectors and positional margins."""
from dataclasses import dataclass
import numpy as np
from . import radio_act_phase as m

b=m.b
s,d,r=b.s,b.d,b.r
EDGES=np.array([40.,55.,80.,120.,180.,300.])
FOLDS=5
MARGIN=.1


def bins(ra,flux):
    j=np.searchsorted(EDGES,flux,side='right')-1
    if np.any((j<0)|(j>=len(EDGES)-1)):
        raise ValueError('radio support')
    return s.region(ra)*len(EDGES)+j


def fold(ra):
    return s.region(ra)%FOLDS


def trim(ra,which,step=None):
    """Remove a whole fold or one deletion region and both margins."""
    if which is None:
        return np.ones(len(ra),bool)
    def label(u):
        return fold(u) if step is None else s.region(u,*step)
    return np.logical_and.reduce([label((ra+j)%360.)!=which for j in [-MARGIN,0.,MARGIN]])


@dataclass
class Calibration:
    ra: np.ndarray
    sector: np.ndarray
    x: np.ndarray
    y: np.ndarray
    row: np.ndarray
    names: list
    keep: dict


def calibrators(tag):
    v=r.collect(tag)
    j=r.primary(v,'S1' if tag=='sumss' else 'N')
    south,north=[(v['dec'][j]>=lo)&(v['dec'][j]<hi) for lo,hi in d.LIMITS.values()]
    return {k:z[j[south|north]] for k,z in v.items()},north[south|north]


def inputs():
    u,north=calibrators('sumss')
    v,north2=calibrators('nvss')
    keys=np.union1d(u['ref_id'],v['ref_id'])
    if len(keys)<1000:
        raise ValueError('radio counts')
    i,j=(np.searchsorted(keys,w['ref_id']) for w in [u,v])
    same,ia,ib=np.intersect1d(u['ref_id'],v['ref_id'],return_indices=True)
    for field in ['flux','ra','dec']:
        np.testing.assert_array_equal(u[field][ia],v[field][ib])
    np.testing.assert_equal(north[ia],north2[ib])
    if len(same)==0 or len(np.unique(i))!=len(i) or len(np.unique(j))!=len(j):
        raise ValueError('RACS association')
    ra,fr,strip=np.empty((3,len(keys)))
    row=np.full((len(keys),2),-1,dtype='i8')
    for z,a,idx,c in [(u,north,i,0),(v,north2,j,1)]:
        ra[idx]=z['ra']
        fr[idx]=z['flux']
        strip[idx]=a
        row[idx,c]=z['row']
        if np.any(z['p_flux']<=0.) or np.any(z['peak']<=0.):
            raise ValueError('flux domain')
    y=np.full((len(keys),5),np.nan)
    y[i,0]=np.log(u['p_flux']/u['flux'])
    y[i,1]=np.log(u['p_peak']/u['flux'])
    y[j,2]=np.log(v['p_flux']/v['flux'])
    y[:,3]=y[:,0]-y[:,1]
    y[:,4]=y[:,0]-y[:,2]
    names=['sumss','peak','nvss','size','paired']
    keep=dict(sumss=(i,[0,1,3]),nvss=(j,[2]),paired=(i[ia],[4]),
             compact=(i[(u['p_compact']>0.)&(u['flux']/u['peak']<1.1)],[0]),
             bright=(i[u['flux']>=80.],[0]))
    return Calibration(ra,bins(ra,fr),np.c_[strip,np.log(fr/80.)],y,row,names,keep)


def contrast(x,y,k):
    """Recenter the two strips and the continuous term in every surviving cell."""
    if len(x)<100 or not np.isfinite(y).all():
        raise ValueError('insufficient calibration')
    levels,i=np.unique(k,return_inverse=True)
    south,north=np.bincount(2*i+x[:,0].astype(int),minlength=2*len(levels)).reshape(-1,2).T
    counts=south+north
    w=south*north/counts
    z=np.column_stack([x,y])
    mu=np.column_stack([np.bincount(i,u)/counts for u in z.T])
    h=z-mu[i]
    pack=h[:,:2].T@h
    info=pack[:,:2]
    if w.sum()<=10. or np.linalg.cond(info)>1.e6 or abs(info[0,0]-w.sum())>1.e-9:
        raise ValueError('calibration rank')
    fit=np.linalg.solve(info,pack[:,2:])
    return fit[0],dict(n=len(x),north=north.sum(),south=south.sum(),
          shared=(w>0.).sum(),supported=counts[w>0.].sum(),mass=w.sum())


def estimate(c,valid,records=None,fold_id=-1):
    vals={}
    for key,(idx,cols) in c.keep.items():
        ii=idx[valid[idx]]
        delta,stats=contrast(c.x[ii],c.y[ii][:,cols],c.sector[ii])
        for j,x in zip(cols,delta,strict=True):
            name=c.names[j] if key=='sumss' else key
            vals[name]=x
            if records is not None:
                records.append(dict(fold=fold_id,term=name,value=x,**stats))
    if abs(vals['peak']+vals['size']-vals['sumss'])>1.e-10:
        raise ArithmeticError('log ratio decomposition')
    vals['difference']=vals['sumss']-vals['nvss']
    return vals


def verify_ids(c,valid,v):
    for j,name in enumerate(['sumss','nvss']):
        if np.intersect1d(c.row[valid,j],v[name].values).size:
            raise ValueError('held source leaked into '+name)


def splits(v,c):
    groups=fold(v.ra.values)
    if not np.array_equal(np.unique(groups),np.arange(FOLDS)):
        raise ValueError('held fold support')
    masks=[]
    for k in range(FOLDS):
        valid=trim(c.ra,k)
        verify_ids(c,valid,v[groups==k])
        masks.append(valid)
    return groups,masks


def cross(c,masks,valid,records=None):
    estimates=[estimate(c,m&valid,records,k) for k,m in enumerate(masks)]
    return {key:np.array([x[key] for x in estimates]) for key in estimates[0]}
