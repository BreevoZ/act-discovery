"""Z117. Finite beam and offset responses at the actual held-out directions."""
import numpy as np
from scipy.special import i0e
from . import act_filter as f

a=f.a
K=a.K
NAMES=f.NAMES+['white']
WIDTHS=[.7,.8,.9,.95,.99,1.,1.01,1.05,1.1,1.2,1.25,1.4,1.5,2.,2.5,3.,4.,5.]
SHIFTS=[.05,.1,.25,.5,.75,1.,1.5,2.,3.]
DIRECTIONS=8


def sky_xy(ra,dec,col,row,r):
    """True angular radius and tangent-plane direction, east and north, in arcmin."""
    lat=(row-7559.5)*a.im.STEP
    dec0=np.deg2rad(dec)[:,None]
    lon=(21600.-col)*a.im.STEP-np.deg2rad(ra)[:,None]
    east=np.cos(lat)*np.sin(lon)
    north=np.cos(dec0)*np.sin(lat)-np.sin(dec0)*np.cos(lat)*np.cos(lon)
    scale=np.hypot(east,north)
    ratio=np.divide(r,scale,out=np.zeros_like(r),where=scale>1.e-15)
    return east*ratio,north*ratio


def profiles(r,east,north):
    """Flux-conserving Gaussian and tangent-plane displacements."""
    x=.5*(r/a.SIGMA)**2
    layer=np.exp(-x)
    seq={('derivative',1.):2.*(x-1.)*layer,('second',1.):4.*((x-1.)**2-x)*layer}
    for u in WIDTHS:
        seq['width',u]=np.exp(-x/u**2)/u**2
    for d in SHIFTS:
        seq['circle',d]=np.exp(-.5*((r-d)/a.SIGMA)**2)*i0e(r*d/a.SIGMA**2)
    for d in [.25,.5]:
        for j in range(DIRECTIONS):
            phi=2.*np.pi*j/DIRECTIONS
            loc=(east-d*np.sin(phi))**2+(north-d*np.cos(phi))**2
            seq[f'pa{j*45:03}',d]=np.exp(-.5*loc/a.SIGMA**2)
    return list(seq),np.stack(list(seq.values()),axis=-1)


def white(w,area,d):
    """Analytic white lower bound with a constant nuisance and specified d."""
    noise=(w/(.25*area[:,None,:]))@w.swapaxes(1,2)
    basis,quad,free,minimum=f.profile(noise[:,:K,:K])
    vec=basis[:,:,0]+basis[:,:,1]*d[:,None]
    floor=minimum+quad[:,1,1]*(d-free)**2
    return noise,vec,floor


def weights(dual,free,d,shared):
    """All filters in the same native dual basis, including area-white optimum."""
    n=len(d)
    w=np.zeros((n,len(NAMES),a.M))
    w[:,:3,K:]=np.eye(3)
    slopes=np.column_stack([d,np.zeros(n),free,-np.ones(n),-2.*np.ones(n)])
    w[:,3:-1,:K]=dual[:,None,:,0]+dual[:,None,:,1]*slopes[:,:,None]
    w[:,-1,:K]=shared
    return w


def trainers(data,area):
    fits=[]
    for j in range(len(a.MAPS)):
        v=f.panel(data,area,j)
        tab=f.sufficient(v)
        q=f.rowsum(tab,v.fold(),f.FOLDS)
        _,_,b,d=f.powers(q[None])
        fits.append((b[0],d[0]))
    return fits


def batch(ra,dec):
    col,row,r,area=a.layout(ra,dec)
    w,_,d,*_=a.kernels(r,area)
    east,north=sky_xy(ra,dec,col,row,r)
    tags,templates=profiles(r,east,north)
    z=w@templates
    noise,shared,floor=white(w,area,d[:,1])
    return tags,z,d,noise,shared,floor


def evaluate(tags,z,d,noise,shared,floor,dual,free):
    w=weights(dual,free,d,shared)
    resp=w@z
    power=np.sum((w@noise)*w,axis=2)
    np.testing.assert_allclose(power[:,-1],floor,rtol=2.e-12)
    if np.any(power[:,[1,f.J]]<floor[:,None]-1.e-9):
        raise ArithmeticError('infeasible white power')
    np.testing.assert_allclose(resp[:,:,tags.index(('width',1.))],1.,atol=2.e-10,rtol=0.)
    slope=resp[:,:,tags.index(('derivative',1.))]
    np.testing.assert_allclose(slope[:,[1,f.J,-1]],d[:,[1,1,1]],atol=2.e-10)
    return np.concatenate([resp,power[:,:,None],(power/floor[:,None])[:,:,None]],axis=2)


def baseline(data,area,layer,vector):
    v=f.panel(data,area,layer)
    test=v.test
    u=np.zeros((*test.shape,K))
    u[test]=vector
    white_y=(v.x[:,:,:K]*u).sum(axis=2)
    per=(white_y**2).sum(axis=1)/test.sum(axis=1)
    assert v.held.all()
    tab,fold,q,p,raw,*_=f.estimate(v)
    stats=[]
    for width,phase in f.s.GRID:
        reg=f.s.s.region(v.ra,width,phase)
        ids,_,val=f.deletions(tab,fold,q,reg)
        jj=np.searchsorted(ids,reg)
        def remaining(x):
            return x.sum()-np.bincount(jj,weights=x)
        ratio=remaining(per)/remaining(raw[:,1])
        trials=np.column_stack([np.log(ratio),val[:,f.J]-np.log(ratio)])
        span=np.sqrt(len(ids)-1)*trials.std(axis=0)*f.t.isf(.00625,len(ids)-1)
        stats.append(span)
    rows=[]
    for i,(key,top,bot) in enumerate([('white_ap21',per.mean(),p[1]),
                                     ('match21_white',p[f.J],per.mean())]):
        d=np.array(stats)[:,i].max()
        rows.append(dict(area=area,layer=a.MAPS[layer],comparison=key,n=len(v.ra),
                     power=top,baseline=bot,ratio=top/bot,low=top/bot*np.exp(-d),high=top/bot*np.exp(d)))
    return rows


def analyze(data,area):
    w,t,g,rec=data
    choose=g.copy()
    choose[:,4:]=False
    choose&=a.sample.sky(w,area)[:,None]
    ids,slot=np.nonzero(choose)
    counts=choose.sum(axis=1)
    omega=1./(counts[ids]*np.sum(counts>0))
    fold=f.s.s.region(w.ra.values[ids],18)%f.FOLDS
    ra,dec=a.z.directions(w)
    ra,dec=ra[ids,slot+1],dec[ids,slot+1]
    centers=rec['slope'][choose[g]]
    fits=trainers(data,area)
    shared=np.empty((len(ids),K))
    total=None
    for start in range(0,len(ids),128):
        i=slice(start,start+128)
        tags,z,d,noise,shared[i],floor=batch(ra[i],dec[i])
        np.testing.assert_allclose(d,centers[i],rtol=0.,atol=1.e-13)
        values=np.stack([evaluate(tags,z,d,noise,shared[i],floor,b[fold[i]],free[fold[i]])
                         for b,free in fits],axis=1)
        if total is None:
            total=np.zeros((4,*values.shape[1:]))
        near=values-values[:,:,[1],:]
        for j,x in enumerate([values,values**2,near,near**2]):
            total[j]+=np.einsum('n,nijk->ijk',omega[i],x)
    assert abs(omega.sum()-1.)<1.e-11
    summary=[]
    base=[]
    tags.extend([('white_power',0.),('white_relative',0.)])
    for j,layer in enumerate(a.MAPS):
        for i,name in enumerate(NAMES):
            for k,(kind,param) in enumerate(tags):
                mean,rms,delta,square=total[:,j,i,k]
                summary.append(dict(area=area,layer=layer,method=name,kind=kind,param=param,
                     mean=mean,rms=np.sqrt(rms),difference=delta,rmse=np.sqrt(square)))
        base+=baseline(data,area,j,shared)
    return summary,base


def run():
    data=a.collect()
    out,comparison=[],[]
    for area in f.AREAS:
        rows,base=analyze(data,area)
        out+=rows
        comparison+=base
        print(f.pd.DataFrame(base).round(5).to_string(index=False),flush=True)
    a.write('response',out)
    a.write('white',comparison)


if __name__=='__main__':
    run()
