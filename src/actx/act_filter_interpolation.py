"""Z124c. Uniform row errors and inverse tests for a measured phase fraction."""
from math import factorial
import numpy as np
from . import act_filter_robust_signal as r

s,t,f,a=r.t,r.t.t,r.f,r.a
MASKS=('matched','disk','robust')
TARGETS=(.5,.05,.05)


def geometry_error(ell,n):
    """Maximum Lagrange remainder in units of a band's sup norm, and Lebesgue constant."""
    if not (0<=ell<=21600 and 2<=n<=32 and n%2==0):
        raise ValueError('row interpolation order or degree')
    m=n//2
    j=np.arange(m)
    factors=(j+.5)**2
    product=np.prod(factors)
    total=sum((2*k+1)*product/factors[k]/(factorial(m-1-k)*factorial(m+k))
              for k in range(m))
    return (ell*np.pi/21600.)**n*product/factorial(n),total


def mode_checks():
    shifts=np.linspace(0.,1.,1025)
    rows=[]
    for n in (12,16,24):
        offsets=np.arange(1-n//2,1+n//2)
        lag=t.lagrange(shifts,n)
        for ell in (2000,4000,5000,6000,11000,17000):
            band,l=geometry_error(ell,n)
            np.testing.assert_allclose(abs(lag).sum(axis=1).max(),l,rtol=3.e-14,atol=1.e-15)
            rate=ell*np.pi/21600.
            err=abs(lag@np.exp(1j*rate*offsets)-np.exp(1j*rate*shifts)).max()
            if err>band+2.e-14:
                raise ArithmeticError('mode error')
            rows.append(dict(order=n,ell=ell,leb=l,band=band,measured=err))
    return rows


def moment(y,g):
    return (1.-g)*(y*y).mean(axis=-1)-y.mean(axis=-1)**2


def check(y,h,g):
    if (y.shape!=h.shape or y.ndim!=2 or not 2<=y.shape[1]<=8 or not 0.<g<1.
            or not np.isfinite(y).all() or not np.isfinite(h).all() or np.any(h<0.)):
        raise ValueError('interval inputs')


def minimizing(y,h,g):
    """Find per-site minimizers via a scalar quadratic on ordered intervals."""
    check(y,h,g)
    n=y.shape[-1]
    lo,hi=y-h,y+h
    edge=np.hstack([lo,hi])
    order=np.argsort(edge,axis=1,kind='stable')
    z=np.take_along_axis(edge,order,axis=1)
    # Half-lines below lo/above hi contribute (u-endpoint)^2 to the distance.
    step=np.where(order<n,-1.,1.)
    def initial(x):
        return x.sum(axis=1,keepdims=True)
    def poly(left,x):
        return np.hstack([initial(left),x*step]).cumsum(axis=1)
    freq=np.hstack([np.full((len(z),1),n),step]).cumsum(axis=1)
    linear=poly(lo,z)
    constant=poly(lo*lo,z*z)
    curv=freq-n*g
    point=np.divide(linear,curv,out=np.zeros_like(linear),where=curv>0.)
    # At least one minimizer lies in the closure of a strictly convex piece.
    # Check endpoints too so a rounded stationary point cannot miss its segment.
    point[:,1:]=np.maximum(point[:,1:],z)
    point[:,:-1]=np.minimum(point[:,:-1],z)
    cost=np.where(curv>0.,constant+point*(curv*point-2.*linear),np.inf)
    u=np.take_along_axis(point,cost.argmin(axis=1)[:,None],axis=1)
    return np.clip(u,lo,hi)


def maximizing(y,h,g):
    """Convex in each single coordinate, hence there is a maximizing vertex."""
    check(y,h,g)
    n=y.shape[-1]
    if 1.-g<1./n:
        raise ValueError('vertex condition')
    signs=1.-2.*((np.arange(2**n)[:,None]>>np.arange(n))&1)
    # Drop terms constant at all corners. The remaining coefficients are exact.
    linear=(2.*(1.-g)/n)*(y*h)@signs.T
    mean=y.mean(axis=1,keepdims=True)+(h/n)@signs.T
    vertex=(linear-mean**2).argmax(axis=1)
    return y+h*signs[vertex]


def norms(y,w):
    phase=y-y.mean(axis=1,keepdims=True)
    norm=np.sqrt(w@(y*y).mean(axis=1))
    if norm<=0.:
        raise ArithmeticError('null data vector')
    return norm,(w@(phase*phase).mean(axis=1))/norm**2


def threshold(y,l1,w,g):
    """Weighted RMS angle bound and exact crossing in a product of intervals."""
    if (len(y)!=len(w) or not np.isclose(w.sum(),1.) or not (w>0.).all()
            or not (l1>0.).all()):
        raise ValueError('weights')
    check(y,l1,g)
    norm,share=norms(y,w)
    low=share>g
    solve=minimizing if low else maximizing
    gain=np.sqrt(w@(l1*l1).mean(axis=1))
    angular=norm*abs(np.sqrt(share*(1.-g))-np.sqrt((1.-share)*g))/gain
    def crossing(e):
        z=solve(y,e*l1,g)
        return w@moment(z,g),z
    sign=1. if low else -1.
    left,right=0.,angular*2.
    if not (angular>0. and crossing(0.)[0]*sign>0.):
        raise ValueError('original fraction at target')
    for _ in range(32):
        if crossing(right)[0]*sign<0.:
            break
        right*=2.
    else:
        raise ArithmeticError('no upper bracket')
    for _ in range(35):
        mid=.5*(left+right)
        if crossing(mid)[0]*sign>0.:
            left=mid
        else:
            right=mid
    below,_=crossing(left)
    above,z=crossing(right)
    n2,ratio=norms(z,w)
    if (angular>right*(1.+1.e-10) or below*sign<0. or above*sign>0.
        or abs(ratio-g)>3.e-9 or np.any(abs(z-y)>l1*right+1.e-11)):
        raise ArithmeticError('crossing check')
    return dict(power=norm**2,observed=share,target=g,gain=gain,maximum=l1.max(),
                angle=angular,lower=left,upper=right,attained=ratio,witness_n=n2)


def coefficients(trial,area):
    v,raw,slope=trial
    idx=np.nonzero(v.test)[0]
    idxfold=v.fold()[idx]
    w=1./(len(v.ra)*v.test.sum(axis=1)[idx])
    train=s.sufficient(v,*s.augmented(raw,slope,'main'))[:,:a.K**2]
    train=f.rowsum(train,v.fold(),f.FOLDS).reshape(f.FOLDS,a.K,a.K)
    basis=f.profile(train.sum(axis=0)-train)[0][idxfold]
    co=r.tables(area,t.SOURCE)[0][idxfold,0]
    shape=(len(raw),s.M,len(MASKS),a.K+1)
    out=np.zeros(shape)
    d=slope[:,:s.M]
    out[:,:,0,:a.K]=basis[:,None,:,0]+d[:,:,None]*basis[:,None,:,1]
    out[:,:,1,-1]=1.
    out[:,:,2,0]=co[:,1:2]
    out[:,:,2,1]=co[:,1:2]*d
    out[:,:,2,2:5]=co[:,None,2:5]
    out[:,:,2,5]=1.-co[:,1:2]
    return out,w


def amplification(ra,dec,co,slope):
    """Recompute all 127816 measured kernels with the realized new pixel areas."""
    x=(21600.-120.*ra)%t.im.NX
    y=7559.5+120.*dec
    cols=np.floor(x+.5).astype(int)[:,None]+np.arange(-13,14)
    output=np.zeros(co.shape[:-1])
    for j,phase in enumerate(t.PHASE):
        for start in range(0,len(ra),200):
            z=slice(start,start+200)
            row=y[z,None]-phase+np.arange(-7,8)
            dist,area=t.geometry(x[z],y[z],cols[z],row)
            w,_,d,*_=a.kernels(dist.reshape(len(row),-1),area.reshape(len(row),-1))
            np.testing.assert_allclose(d[:,1],slope[z,j],rtol=2.e-10,atol=1.e-12)
            weights=co[z,j]@w[:,t.USE]
            np.testing.assert_allclose(weights.sum(axis=2),0.,atol=5.e-10)
            beam=np.exp(-.5*(dist.reshape(len(row),-1)/a.SIGMA)**2)
            np.testing.assert_allclose(np.einsum('nkj,nj->nk',weights,beam),1.,atol=2.e-10)
            output[z,j]=abs(weights).sum(axis=2)
    return output


def get(area,name):
    if name=='robust':
        tab=f.pd.read_csv(a.ROOT/'results/act_filter_robust_phase.csv')
        row=tab[(tab.area==area)&(tab.taps==16)&(tab.method==name)].iloc[0]
        return [row.power,row.fraction]
    tab=f.pd.read_csv(a.ROOT/'results/act_filter_translate_main.csv')
    t0=tab[(tab.area==area)&(tab['case']=='main')&(tab.method==name)]
    return [t0[t0.term==term].value.item() for term in ('power','fraction')]


def run():
    trials,_=t.collect()
    data=a.collect()
    rows=[]
    limits=[]
    check_rows=mode_checks()
    for trial,area in zip(trials,f.AREAS,strict=True):
        v,raw,slope=trial
        base,ra,dec=t.observed(data,area)
        np.testing.assert_array_equal(v.test,base.test)
        np.testing.assert_array_equal(v.ra,base.ra)
        co,w=coefficients(trial,area)
        y=co@raw[:,:s.M,:,:2]
        norm=amplification(ra,dec,co,slope)
        for j,(name,target) in enumerate(zip(MASKS,TARGETS,strict=True)):
            obs,short=np.moveaxis(y[:,:,j,:],2,0)
            res=threshold(obs,norm[:,:,j],w,target)
            np.testing.assert_allclose([res['power'],res['observed']],get(area,name),
                                       rtol=1.e-9,atol=1.e-11)
            key=dict(area=area,method=name)
            delta=short-obs
            peak=abs(delta/norm[:,:,j]).max()
            rms=np.sqrt(w@(delta**2).mean(axis=1))
            row=dict(**key,sites=len(ra),**res,rms_change=rms,matched=peak,
                     short=norms(short,w)[1],ratio=res['lower']/peak)
            rows.append(row)
            print(row,flush=True)
            for upper in check_rows:
                if upper['order']!=16:
                    continue
                # Input and output errors both in 1e-6 y. Illustrative band cap is 1e-3 y.
                e=upper['band']
                leb=upper['leb']
                rem=(res['lower']-1000.*e)/(1.+leb)
                limits.append(dict(**key,ell=upper['ell'],threshold=res['lower'],Bmax=res['lower']/e,
                      band_error=1000.*e,leb=leb,headroom=rem,passband=int(rem>0.)))
    a.write('interpolation_modes',check_rows)
    a.write('interpolation_main',rows)
    a.write('interpolation_limit',limits)


if __name__=='__main__':
    run()
