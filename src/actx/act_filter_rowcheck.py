"""Z124d. Withheld native rows and translations on two disjoint subgrids."""
from contextlib import ExitStack
from math import factorial
import numpy as np
from astropy.io import fits
from . import act_filter_interpolation as u
a,f,s,t,im=u.a,u.f,u.s,u.t,u.t.im
WIDTH=19
HEIGHT=2*WIDTH+1
CENTER=np.arange(-7,8)
GAPS={'gap16':np.r_[-8:0,1:9],'gap24':np.r_[-12:0,1:13],'skip':np.arange(-11,12,2)}
SHIFT=('tap24','even','odd')
LABELS=(tuple(GAPS),SHIFT)


def hold_weights(offset):
    """Lagrange prediction at missing 0. No touching the central sample."""
    x=np.asarray(offset,float)
    if (x.ndim!=1 or (x==0.).any() or len(x)!=len(np.unique(x)) or
        not (1<=len(x)<=24) or np.max(abs(x))>12.):
        raise ValueError('offsets')
    d=x[:,None]-x[None,:]
    return np.divide(-x[None,:],d,out=np.ones_like(d),where=d!=0.).prod(axis=1)


def bounds(name,ell=4000):
    offset=GAPS[name]
    w=hold_weights(offset)
    n=len(w)
    remainder=(ell*np.pi/21600.)**n*np.prod(abs(offset.astype(float)))/factorial(n)
    return remainder,abs(w).sum()


def native(data):
    """Unchanged native target followed by two gapped and one sparser reconstruction."""
    out=[data[:,CENTER+WIDTH]]
    for x in GAPS.values():
        y=sum(w*data[:,WIDTH+i+ CENTER] for w,i in zip(hold_weights(x),x,strict=True))
        out.append(y)
    return np.stack(out,axis=-1)


def interlace(data,own,shift):
    """One fractional row displacement per patch. Global even and odd row sets."""
    if data.shape[1]!=HEIGHT or np.any(abs(shift)>=1.):
        raise ValueError('row range')
    k=np.floor(shift).astype(int)
    frac=shift-k
    # All four formulas use subsets of the 24 inputs from -11 through 12.
    weights=np.zeros((len(shift),4,24))
    weights[:,0,4:20]=t.lagrange(frac,16)
    weights[:,1]=t.lagrange(frac,24)
    weights[:,2,1::2]=t.lagrange(frac*.5,12)
    weights[:,3,::2]=t.lagrange((frac+1.)*.5,12)
    windows=np.lib.stride_tricks.sliding_window_view(data,24,axis=1)
    out=np.empty((len(shift),15,data.shape[2],4))
    for step in (-1,0):
        sel=k==step
        if np.any(sel):
            start=WIDTH+step-7-11
            out[sel]=np.einsum('nrci,nfi->nrcf',windows[sel,start:start+15],weights[sel])
    reverse=(own[:,None]+CENTER+k[:,None])%2==1
    out[reverse, :,2:]=out[reverse, :,3:1:-1]
    return out


def patch(ra,dec,layer,masks):
    x=(21600.-120.*ra)%im.NX
    y=7559.5+120.*dec
    own=np.floor(y+.5).astype(int)
    col=np.floor(x+.5).astype(int)[:,None]+np.arange(-13,14)
    row=own[:,None]+np.arange(-WIDTH,WIDTH+1)
    r,_=t.geometry(x,y,col,row)
    valid=r<=a.CAP+6.+1.e-8
    i,j,k=np.nonzero(valid)
    ix=row[i,j],col[i,k]%im.NX
    if not im.masks_at(masks,ix[1],ix[0])[1].all():
        raise ValueError('wider interpolation halo failed')
    data=np.zeros_like(r)
    data[valid]=layer[ix].astype(float)*1.e6
    return x,y,own,col,data,valid


def predict(ra,dec,layer,masks,expected,d0,thresholds):
    x,y,own,cols,data,valid=patch(ra,dec,layer,masks)
    n=len(ra)
    stats=np.zeros((2,3,5))
    out=np.zeros((n,s.N,6,4))
    for j,phase in enumerate([*t.PHASE,None]):
        test=int(phase is not None)
        shift=y-own-phase if test else np.zeros(n)
        row=(own+shift)[:,None]+CENTER
        dist,area=t.geometry(x,y,cols,row)
        z=interlace(data,own,shift) if test else native(data)
        active=dist<=a.CAP
        # For an actual target also check its complete stencil in the loaded patch.
        windows=np.lib.stride_tricks.sliding_window_view(valid,24 if test else 25,axis=1)
        start=WIDTH+np.floor(shift).astype(int)-(11 if test else 12)
        ok=windows[np.arange(n)[:,None],start[:,None]+CENTER].all(axis=-1)
        if not ok[active].all() or not np.isfinite(z[active]).all():
            raise ValueError('missing tap')
        diff=np.abs(z[active,1:]-z[active,0:1])
        stats[test,:,0]+=len(diff)
        stats[test,:,1]+=(diff**2).sum(axis=0)
        stats[test,:,2]=np.maximum(stats[test,:,2],diff.max(axis=0))
        stats[test,:,3]+=(diff>=thresholds[0]).sum(axis=0)
        stats[test,:,4]+=(diff>=thresholds[1]).sum(axis=0)
        h,_,d,*_=a.kernels(dist.reshape(n,-1),area.reshape(n,-1))
        np.testing.assert_allclose(d[:,1],d0[:,j],rtol=1.e-10,atol=1.e-12)
        out[:,j]=h[:,t.USE]@z.reshape(n,-1,4)
    change=abs(out[:,:,:,0]-expected)
    if change.max()>5.e-10:
        raise ArithmeticError('raw coordinates')
    return out,stats,change.max()


def analyze(data,trial,area,layer,masks,previous):
    v,raw,d0=trial
    base,ra,dec=t.observed(data,area)
    np.testing.assert_array_equal(v.ra,base.ra)
    sel=previous[previous.method=='matched']
    limits=[sel[sel.area==area].lower.item(),sel.lower.min()]
    order=np.argsort(dec,kind='stable')
    pred=np.empty((len(ra),s.N,6,4))
    stats=[]
    err=[]
    for lo in range(0,len(ra),96):
        i=order[lo:lo+96]
        pred[i],value,check=predict(ra[i],dec[i],layer,masks,raw[i,:,:,0],d0[i],limits)
        stats.append(value)
        err.append(check)
    tab=np.sum(stats,axis=0)
    tab[:,:,2]=np.max(stats,axis=0)[:,:,2]
    kernels,w=u.coefficients(trial,area)
    # Include the unshifted native d in the same fixed linear combinations.
    d=d0.copy()
    d[:,0]=d[:,-1]
    original=u.coefficients((v,raw,d),area)[0][:,:1]
    co=np.concatenate([kernels,original],axis=1)
    y=co@pred
    pixels=[]
    outputs=[]
    for test,names in enumerate(LABELS):
        kind='shifted' if test else 'native'
        for i,name in enumerate(names):
            n,ss,peak,bad,worst=tab[test,i]
            bound,leb=(np.nan,np.nan) if test else bounds(name)
            residual=np.nan if test else max(peak-1000.*bound,0.)/(1.+leb)
            key=dict(area=area,grid=kind,case=name)
            pixels.append(dict(**key,sites=len(ra),pixels=int(n),rms=np.sqrt(ss/n),peak=peak,
                        above=int(bad),strict=int(worst),limit=limits[0],ratio=peak/limits[0],
                        band=bound,l1=leb,residual=residual,reference=max(err)))
            for j,label in enumerate(u.MASKS):
                if test:
                    p=y[:,:s.M,j]
                    rms,frac=u.norms(p[:,:,i+1],w)
                    ref_rms,ref_frac=u.norms(p[:,:,0],w)
                    np.testing.assert_allclose([ref_rms**2,ref_frac],u.get(area,label),
                                               rtol=1.e-9,atol=1.e-11)
                else:
                    p=y[:,s.M:,j]
                    frac,ref_frac=np.nan,np.nan
                    rms=np.sqrt(w@p[:,0,i+1]**2)
                    ref_rms=np.sqrt(w@p[:,0,0]**2)
                delta=p[:,:,i+1]-p[:,:,0]
                outputs.append(dict(**key,method=label,base=ref_rms,scale=rms,
                              rms=np.sqrt(w@(delta**2).mean(axis=1)),peak=abs(delta).max(),
                              initial=ref_frac,fraction=frac,change=frac-ref_frac))
    return pixels,outputs


def run():
    a.pr.check_inputs(a.z.a.e.FILES+[t.SOURCE])
    data=a.collect()
    trials,_=t.collect()
    prior=f.pd.read_csv(a.ROOT/'results/act_filter_interpolation_main.csv')
    pixels=[]
    outputs=[]
    with ExitStack() as stack:
        _,masks=im.x.load(stack)
        image=stack.enter_context(fits.open(im.x.raw(t.SOURCE),memmap=True))[0]
        im.grid(image.header,t.SOURCE)
        for area,trial in zip(f.AREAS,trials,strict=True):
            p,v=analyze(data,trial,area,image.data,masks,prior)
            print(area,'maximum changes by method',[(x['case'],x['peak']) for x in p],flush=True)
            pixels+=p
            outputs+=v
    a.write('rowcheck_pixels',pixels)
    a.write('rowcheck_outputs',outputs)


if __name__=='__main__':
    run()
