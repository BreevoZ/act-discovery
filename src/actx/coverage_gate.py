"""Z38. Separate simultaneous mask failures on the original ACT science lattice."""
from dataclasses import replace
import numpy as np
from . import radius_cells as c

BITS=['F','S','I']
SETS=['main','F','S','FS','I','FI','SI','strict']
STANDARD=['cell','cell_z','compose','fine','separate']
DESIGNS=SETS+STANDARD+['parent']
FRACTIONS=['F','S','FS','I','FI','SI','union']
EPS=3.e-12


def failures(masks,y0,y1,x0,x1):
    """A failed pixel in either bracketing mask row vetoes the science pixel."""
    flags=[]
    for i,im in enumerate(masks):
        v=c.cut(im,y0,y1+1,x0,x1)
        good=v>.99 if i==0 else v==128
        flags.append(~(good[:-1]&good[1:]))
    if len(flags)!=3:
        raise ValueError('three masks required')
    return flags


def encode(patch,masks):
    y,x=patch.origin
    n,m=patch.flag.shape
    f,s,i=failures(masks,y,y+n,x,x+m)
    np.testing.assert_array_equal(f|s|i,patch.flag==0)
    # Count all science pixels. Reuse the second prefix as the indicator of F.
    label=np.uint8(1)+f.astype(np.uint8)
    maps=np.stack([s,i,s&i,s|i,f|s|i],axis=-1).astype(float)
    return replace(patch,flag=label,values=maps)


def unions(m,science):
    """Return fractional lost area for each nonempty subset, indexed by mask bits."""
    full,kept,f,s,i,both,si,total,fs,fi,triple,fsi,again=np.moveaxis(m,-1,0)
    np.testing.assert_array_equal(full,kept)
    np.testing.assert_array_equal(full,science[...,0])
    if (full<=0.).any():
        raise ArithmeticError('empty pixel band')
    err=np.max(np.abs(np.stack([f-again,s+i-both-si,fs+fi-triple-fsi,
                        f+si-fsi-total,total+science[...,1]-full]))/full)
    if err>EPS:
        raise ArithmeticError(('mask identities',err))
    loss=np.stack([f,s,f+s-fs,i,f+i-fi,si,total],axis=-1)/full[...,None]
    if loss.min() < -EPS or loss.max() > 1.+EPS:
        raise ArithmeticError('mask range')
    return loss,err


def gates(loss,science):
    lost=loss.max(axis=(1,2))
    used=(science[...,1]/science[...,0]).min(axis=(1,2))
    keep=used>=.8
    strict=used>=.95
    if np.max(abs(lost[:,-1]+used-1.))>EPS:
        raise ArithmeticError('inconsistent support')
    flags=np.column_stack([keep,keep[:,None]&(lost<=.05)])
    # The Z31 science-area calculation resolves floating-point ties.
    flags[:,7]=strict
    ties=np.abs(lost-.05)<=EPS
    for m in range(7,0,-1):
        for b in (1,2,4):
            if (m&b)==0:
                continue
            idx=m-b
            flip=flags[:,m]&~flags[:,idx]
            if flip.any():
                if idx==0 or not ties[flip,idx-1].all():
                    raise ArithmeticError('nonmonotone mask selection')
                flags[flip,idx]=True
    return flags,ties.sum(axis=0)


def balance(meta,flags,west):
    """Within a single native cell. Return [row,design] selection weights."""
    n=len(meta)
    q=meta.q.values
    kind=meta.kind.values%10>=3
    z=meta.z.values
    lab=meta.list_id.values
    result=np.zeros((n,len(DESIGNS)))
    if flags.shape!=(n,8) or west.shape!=(n,) or not np.isfinite(q+z).all() or (q<=0.).any():
        raise ValueError('anchor inputs')
    result[:,:8]=west[:,None]&flags
    result[:,-1]=west
    main=result[:,0]
    strict=result[:,7]
    if (strict>main).any():
        raise ArithmeticError('selection')
    def scale(idx,ref):
        after=np.bincount(idx,strict*q*ref)
        before=np.bincount(idx,main*q*ref)
        if (after>before+1.e-9).any():
            raise ArithmeticError('normalization')
        return np.divide(after,before,out=np.zeros_like(after),where=before>0.)[idx]
    for name in STANDARD:
        step=40. if name=='fine' else 20.
        key=np.floor(z*step).astype(int)
        if name=='cell':
            key=np.zeros(n,int)
        elif name!='cell_z':
            key=2*key+kind
        if name=='separate':
            frac=scale(3*key+lab,np.ones(n))
        else:
            frac=scale(key,lab>0)
        w=main*frac
        ref=lab>0
        np.testing.assert_allclose(np.bincount(key,q*ref*w),np.bincount(key,q*ref*strict),
                                   rtol=1.e-11,atol=1.e-9)
        result[:,DESIGNS.index(name)]=w
    if not np.isfinite(result).all() or result.min()<0. or result.max()>1.+EPS:
        raise ArithmeticError('unexpected design weights')
    return result


def proximity(h,masks,xy,radius=5.):
    """Tag detections within radius arcmin of a source veto on the available belt."""
    if not 0.<radius<=20.:
        raise ValueError('tag radius')
    x,y=xy
    out=np.zeros((len(x),3),bool)
    step=c.STEP
    dr=radius*c.ARCMIN/step
    threshold=np.sin(radius*c.ARCMIN/2.)**2
    for j,(a,b) in enumerate(zip(x,y)):
        lo=max(0,int(np.floor(b-dr)))
        hi=min(h['NAXIS2'],int(np.ceil(b+dr))+1)
        out[j,2]=b-dr<0 or b+dr>h['NAXIS2']-1
        if hi<=lo:
            continue
        dec=(b+1.-h['CRPIX2'])*step
        w=dr/np.cos(abs(dec)+dr*step)
        left=int(np.floor(a-w))
        right=int(np.ceil(a+w))+1
        v=np.arange(lo,hi)[:,None]-b
        u=np.arange(left,right)-a
        dist=np.sin(v*step/2.)**2+np.cos(dec)*np.cos(dec+v*step)*np.sin(u*step/2.)**2
        inside=dist<=threshold
        f,s,i=failures(masks,lo,hi,left,right)
        out[j,:2]=[(inside&s).any(),(inside&i).any()]
    return out
