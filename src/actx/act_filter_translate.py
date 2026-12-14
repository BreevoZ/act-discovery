"""Z119. Same physical positions on eight translated CAR lattices, triple y only."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from astropy.io import fits
from . import act_filter_alias_power as c,act_filter_band_kernel as b

a,f,im=c.a,c.f,c.a.im
PHASE=np.arange(8)/8.-.5
SOURCE='triple'
LAYER=a.MAPS.index(SOURCE)
PATH=a.z.PATH.with_name('act_row_translation.npz')
USE=[0,1,2,3,4,a.K+1]
TAPS=16
FULL=7+TAPS//2


def lagrange(frac,count):
    """Weights on indices 1-count/2 through count/2 around floor(position)."""
    if count%2 or np.any((frac<0.)|(frac>1.)):
        raise ValueError('stencil')
    u=np.arange(1-count//2,1+count//2,dtype=float)
    d=u[:,None]-u[None]
    mat=frac[:,None,None]-u[None,None]
    t=np.divide(mat,d,out=np.ones((len(frac),count,count)),where=d!=0.)
    return t.prod(axis=2)


def translate(image,shift,count):
    """Interpolate vertically in a 31-row patch. Native column sampling is fixed."""
    if image.shape[1]!=2*FULL+1 or np.max(abs(shift))>=1. or count>TAPS:
        raise ValueError('range')
    k=np.floor(shift).astype(int)
    w=lagrange(shift-k,count)
    stack=np.lib.stride_tricks.sliding_window_view(image,count,axis=1)
    out=np.empty((len(w),15,image.shape[2]))
    for step in [-1,0]:
        first=FULL+step-7+1-count//2
        j=k==step
        out[j]=np.einsum('ni,nrci->nrc',w[j],stack[j,first:first+15,:,:])
    return out


def modes():
    delta=np.linspace(-.999,.999,117)
    x=np.arange(-FULL,FULL+1,dtype=float)
    rows=[]
    for ell in [2000,4000,5000,6000,11000,17000]:
        rate=ell*im.STEP
        grid=np.exp(1j*rate*x)
        field=np.broadcast_to(np.stack([grid.real,grid.imag],axis=1),(len(delta),len(x),2))
        true=np.exp(1j*rate*(delta[:,None]+np.arange(-7,8)))
        for count in [12,16]:
            z=translate(field,delta,count)
            diff=abs(z[:,:,0]+1j*z[:,:,1]-true)
            rows.append(dict(ell=ell,n=count,max=diff.max(),left=diff[delta<0.].max(),
                        right=diff[delta>0.].max(),rms=np.sqrt(np.mean(diff**2))))
            if ell<=4000 and count==16 and diff.max()>1.e-8:
                raise ArithmeticError('interpolation frequency')
    return rows


def geometry(x,y,col,row):
    lat=(row-7559.5)*im.STEP
    area=np.cos(lat)
    h=np.sin(.5*(row-y[:,None])*im.STEP)**2
    lon=np.sin(.5*(col-x[:,None])*im.STEP)**2
    c=np.cos((y-7559.5)*im.STEP)[:,None]
    dist=2.*np.arcsin(np.sqrt(h[:,:,None]+(c*area)[:,:,None]*lon[:,None,:]))/im.ARCMIN
    return dist,np.broadcast_to(area[:,:,None],dist.shape)


def patch(ra,dec,layer,masks):
    x=(21600.-120.*ra)%im.NX
    y=7559.5+120.*dec
    col=np.floor(x+.5).astype(int)[:,None]+np.arange(-13,14)
    own=np.floor(y+.5).astype(int)
    row=own[:,None]+np.arange(-FULL,FULL+1)
    r,_=geometry(x,y,col,row)
    # No used tap can be farther than the aperture plus eight row steps.
    valid=r<=a.CAP+4.+1.e-8
    i,j,k=np.nonzero(valid)
    pix=row[i,j],col[i,k]%im.NX
    if not im.masks_at(masks,pix[1],pix[0])[1].all():
        raise ValueError('interpolation halo')
    data=np.zeros_like(r)
    data[valid]=layer[pix].astype(float)*1.e6
    return x,y,col,own,data,valid

def observed(data,area):
    w,t,g,rec=data
    v=f.panel(data,area,LAYER,'clear10')
    clear=a.z.d.clear(t['flags'],2)
    active=g&clear[:,1:]
    use=clear[:,0]&(active[:,:4].sum(axis=1)>=2)&(active[:,4:].sum(axis=1)>=2)
    use&=a.sample.sky(w,area)
    ra,dec=a.z.directions(w[use].reset_index(drop=True))
    np.testing.assert_array_equal(v.ra,ra[:,0])
    return v,ra[:,1:][v.test],dec[:,1:][v.test]


def evaluate(ra,dec,layer,masks,rep):
    x,y,col,own,data,valid=patch(ra,dec,layer,masks)
    n=len(x)
    native=y-own
    output=np.empty((n,len(PHASE)+1,6,3))
    slope=np.empty((n,len(PHASE)+1))
    pad=np.lib.stride_tricks.sliding_window_view(valid,TAPS,axis=1).all(axis=3)
    for j,phase in enumerate([*PHASE,native]):
        shift=native-phase
        row=(own+shift)[:,None]+np.arange(-7,8)
        dist,area=geometry(x,y,col,row)
        selected=dist<=a.CAP
        # Validate the actual stencil of every selected output pixel.
        good=pad[np.arange(n)[:,None],(1+np.floor(shift).astype(int))[:,None]+np.arange(15)]
        if not good[selected].all():
            raise ArithmeticError('tap outside halo')
        r=dist.reshape(n,-1)
        w,_,d,*_=a.kernels(r,area.reshape(n,-1))
        inject=b.polys(r)@rep
        vals=np.stack([translate(data,shift,t).reshape(n,-1) for t in [16,12]]+[inject],axis=-1)
        output[:,j]=w[:,USE]@vals
        slope[:,j]=d[:,1]
    return output,slope

def build(sky):
    a.pr.check_inputs(a.z.a.e.FILES+[SOURCE])
    ra=np.concatenate([d[1] for d in sky])
    dec=np.concatenate([d[2] for d in sky])
    expected=np.concatenate([v.x[v.test][:,USE] for v,_,_ in sky])
    slope0=np.concatenate([v.d[v.test][:,1] for v,_,_ in sky])
    order=np.argsort(dec,kind='stable')
    n=len(order)
    raw=np.empty((n,len(PHASE)+1,6,3))
    slope=np.empty(raw.shape[:2])
    rep=b.representation([(4000,0.)])[:,0]
    with ExitStack() as stack:
        _,masks=im.x.load(stack)
        image=stack.enter_context(fits.open(im.x.raw(SOURCE),memmap=True))[0]
        im.grid(image.header,SOURCE)
        for start in range(0,n,128):
            i=order[start:start+128]
            raw[i],slope[i]=evaluate(ra[i],dec[i],image.data,masks,rep)
            if start%4096==0:
                print('translate',start+len(i),n,flush=True)
    np.testing.assert_allclose(raw[:,-1,:,0],expected,rtol=0.,atol=2.e-9)
    np.testing.assert_allclose(slope[:,-1],slope0,rtol=0.,atol=1.e-12)
    if not np.isfinite(raw).all():
        raise ArithmeticError('translated images')
    return dict(raw=raw,slope=slope,native=abs(raw[:,-1,:,0]-expected).max(),
                count=np.array([len(x[1]) for x in sky]))


def collect(create=False,rebuild=False):
    data=a.collect()
    sky=[observed(data,area) for area in f.AREAS]
    if not create and not PATH.exists():
        raise ValueError('run act_filter_translate')
    key=a.signature(Path(__file__),*[Path(m.__file__) for m in [a,b,f,im]],a.z.version(),
                *[u for (_,x,y) in sky for u in [x,y]])
    rec=a.pr.cached(PATH,key,lambda:build(sky))
    if rebuild:
        fresh=build(sky)
        for k in fresh:
            np.testing.assert_array_equal(rec[k],fresh[k])
        print('rebuild',a.signature(*rec.values()),flush=True)
    bounds=np.r_[0,np.cumsum(rec['count'])]
    out=[]
    for i,(v,ra,dec) in enumerate(sky):
        start,end=bounds[i:i+2]
        if end-start!=len(ra):
            raise ValueError('slot count')
        raw=rec['raw'][start:end]
        slope=rec['slope'][start:end]
        np.testing.assert_allclose(raw[:,-1,:,0],v.x[v.test][:,USE],atol=2.e-9,rtol=0.)
        out.append((v,raw,slope))
    return out,rec


def run(rebuild=False):
    test=modes()
    data,rec=collect(True,rebuild)
    if rebuild:
        return
    checks=[]
    for area,(v,raw,slope) in zip(f.AREAS,data,strict=True):
        error=raw[:,:-1,:,0]-raw[:,:-1,:,1]
        checks.append(dict(area=area,n=len(v.ra),sites=len(raw),phases=len(PHASE),
                    native=float(rec['native']),max_change=abs(error).max(),
                    rms_change=np.sqrt(np.mean(error**2)),bytes=PATH.stat().st_size))
    print(checks,test[3])
    a.write('translate_modes',test)
    a.write('translate_precision',checks)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in [[],['--rebuild']]:
        raise SystemExit('optional --rebuild only')
    run(bool(sys.argv[1:]))
