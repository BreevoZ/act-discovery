"""Z41. Evaluate new tag displacements without moving the mask used for selection."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from . import bearing_extract as x
from .compact import signature

m,t,ex,e,p,g=x.m,x.t,x.ex,x.e,x.p,x.g
BASE=p.survey.BASE/'tag_sweep'
BATCH=3
ORIGINAL=60*m.OFFSETS
STEPS=np.arange(3,60,6)
SWEEP=np.array([u+sign*d for u in ORIGINAL[1:] for d in STEPS for sign in [-1,1]])
CENTRAL=np.array([sign*d for d in range(1,61) for sign in [-1,1]])
ARC=np.r_[ORIGINAL,SWEEP,CENTRAL].astype(int)
PIXELS=-2*ARC
MARGIN=int(max(abs(PIXELS)))
DISTANCE=abs(SWEEP[:,None]-ORIGINAL[None,1:])
FRESH=np.min(DISTANCE,axis=1)>=33
K=len(ARC)
assert len(set(ARC))==K==247 and FRESH.sum()==60


def envelope(bad,margin):
    """Union of footprint failures for all integer translations in the interval."""
    n=bad.shape[1]-2*margin
    if n<1:
        raise ValueError('clipped footprint')
    ref=np.zeros((len(bad),1+bad.shape[1]),np.int32)
    np.cumsum(bad,axis=1,dtype=np.int32,out=ref[:,1:])
    return (ref[:,2*margin+1:]>ref[:,:n]).astype(np.uint8)


def masks(h,raw,tab,pos,shape):
    ny,nx=shape
    x,y=g.mt.c.car_xy(h,tab.ra.values[0],tab.dec.values[0])
    x0=int(np.rint(x-pos[0,0]))
    y0=int(np.rint(y-pos[0,1]))
    y1,y2=max(y0,0),min(y0+ny,h['NAXIS2'])
    f,s,i=g.mt.gate.failures(raw,y1,y2,x0-MARGIN,x0+nx+MARGIN)
    frame=np.zeros((ny,nx+2*MARGIN),np.uint8)
    frame[y1-y0:y2-y0]=s|i
    survey=np.ones((ny,nx),np.uint8)
    survey[y1-y0:y2-y0]=envelope(f,MARGIN)
    return frame,survey


def pack(frame,delta):
    n=frame.shape[1]-2*MARGIN
    mask=np.zeros((len(frame),n),np.uint8)
    for j,dx in enumerate(delta):
        start=MARGIN+dx
        mask|=frame[:,start:start+n]*g.BITS[j]
    return mask


def weights(a,main,strict,ref):
    w=np.stack([ex.weight(a,where,main,strict)[:,0] for where in
               [np.ones(len(a),bool),e.west.west(a)]],axis=1)
    w*=a.q.values[:,None,None]
    q=np.einsum('n,nak->ak',.5*(a.list_id.values!=0.),w)
    optical=np.concatenate([e.optical(a.iloc[j:j+ex.CHUNK],ref)[0]
                          for j in range(0,len(a),ex.CHUNK)])
    h=np.einsum('nak,nwi->akwi',w,optical,optimize=True)
    return w,q,h,optical@t.al.TRACE


def integrate(frame,footprint,dec0,circles,origin,block):
    n=len(circles)
    b=np.zeros((n,K,2))
    err=0.
    tested=0
    for j in range(0,K,x.S):
        delta=PIXELS[j:j+x.S]
        mask=pack(frame,delta)
        if j==0:
            np.testing.assert_array_equal(mask,origin)
        prob,hit=g.integrate(mask,dec0,circles)
        b[:,j:j+len(delta),0]=hit[:,:len(delta)]
        b[:,j:j+len(delta),1]=prob[:,:len(delta)]
        if n and j//x.S==block%((K+x.S-1)//x.S):
            k=int(np.argmax((prob*(1.-prob)).sum(axis=1)))
            val,observed=g.reference(mask,dec0,circles[k])
            np.testing.assert_array_equal(observed,hit[k])
            err=max(err,abs(val-prob[k]).max())
            tested+=1
    fp,_=g.integrate(footprint,dec0,circles)
    if len(circles):
        k=block%n
        value=g.reference(footprint,dec0,circles[k])[0]
        err=max(err,abs(value-fp[k]).max())
    if err>1.e-9:
        raise ArithmeticError('cap fraction')
    return b,fp[:,0]>1.e-13,err,tested


def region(inputs,ref,source,anchors,index,block):
    tab=anchors.iloc[index[block]]
    pos,d,origin,test=g.patch(inputs[0],inputs[3],tab)
    _,_,main,strict=ex.rules(test)
    use=main[:,1]
    if not use.any():
        raise ValueError('no main anchors')
    a=tab.loc[use]
    w,q,h,opt=weights(a,main[use,1:2],strict[use,1:2],ref)
    frame,footprint=masks(inputs[0],inputs[3],tab,pos,origin.shape)
    i,j,band,coeff,circles,cuts=x.ragged(a,pos[use],source)
    valid=cuts[0]
    i,j,coeff,circles=i[valid],j[valid],coeff[valid],circles[valid]
    tags,lost,err,checked=integrate(frame,footprint,d,circles,origin,block)
    np.testing.assert_array_equal(tags[:,:x.S,0],source.tags[j,1:])
    # Last column is the angular residual on pairs whose whole ring clears
    # the footprint test through every integer column displacement.
    z=np.empty((len(i),K,3))
    z[:,:,:2]=tags
    z[:,:,2]=(tags[:,:,0]-tags[:,:,1])*(~lost[:,None])
    v=np.column_stack([coeff*(.5*(a.list_id.values[i]!=0.))[:,None],
                         np.einsum('nwi,ni->nw',opt[i],coeff)])
    out=np.zeros((2,3,2,5,K,3))
    pair=np.zeros((2,2,3),int)
    for f,eligible in enumerate([np.ones(len(j),bool),source.clean[j]]):
        design=w[i]*eligible[:,None,None]
        combined=(design[:,:,:,None]*v[:,None,None,:]).reshape(len(i),30)
        out[:,:,f]=(combined.T@z.reshape(len(i),3*K)).reshape(2,3,5,K,3)
        for k in range(2):
            keep=design[:,k,0]>0.
            pair[k,f]=[keep.sum(),np.sum(keep&lost),np.sum(keep&(design[:,k,2]>0.))]
    return dict(block=block,table=out,pairs=pair,q=q,h=h,err=err,checked=checked)


def verify(z,old,model):
    np.testing.assert_array_equal(z['block'],old['block'])
    if not all(np.isfinite(x0).all() for x0 in z.values()):
        raise ArithmeticError('nonfinite')
    l=np.swapaxes(old['l'][:,:,1,:,:2,1:],-1,-2)
    prod=np.moveaxis(old['x'][:,:,1,:,:,:2,1:],-3,-2)
    expect=np.concatenate([l,prod],axis=-2)
    checks=[]
    for before,after in [(.5*old['q'][:,:,1,:,1:].sum(axis=-1),z['q']),
                    (old['t'][:,:,1],z['h']),(expect,z['table'][...,:x.S,0]),
                    (model[:,:,0,:,:2],z['table'][...,:x.S,1])]:
        np.testing.assert_allclose(before,after,rtol=1.e-10,atol=1.e-8)
        checks.append(abs(before-after).max())
    return np.array(checks)


def collect(read_only=False):
    start=monotonic()
    z,original=x.collect(read_only=True)
    blocks=z['block']
    cat=p.d.cp.Catalogs.read()
    stamp=signature(Path(__file__),Path(x.__file__),Path(g.__file__),
           Path(g.__file__).with_suffix('.cpp'),Path(m.__file__),
           ex.version(cat,e.collect(read_only=True)[0]['block']),blocks,ARC,BATCH)
    paths=[BASE/f'{i:04d}.npz' for i in range(0,len(blocks),BATCH)]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('run sweep_extract first')
        p.survey.pr.check_inputs(['mask4','sources4','inpaint4'])
        g.native()
        g.mt.native()
        p.grid.native()
    data=None
    parts=[]
    with p.s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=BATCH) as pool:
        for j,path in enumerate(paths):
            sl=slice(j*BATCH,(j+1)*BATCH)
            group=blocks[sl]
            def build():
                nonlocal data
                if data is None:
                    old,_=e.collect(read_only=True)
                    a,idx,ref=t.assemble(inputs[0],old)
                    data=ref,next(t.detections(inputs,cat)),a,idx
                    print('prepared',round(monotonic()-start,1),flush=True)
                def job(block):
                    return region(inputs,*data,block)
                val=p.stack(list(pool.map(job,group)))
                err=verify(val,{k:v[sl] for k,v in original.items()},z['model'][sl])
                print('sweep',sl.stop,len(blocks),round(monotonic()-start,1),
                    val['pairs'][:,0,0].sum(axis=0),'old',err[-2:].max(),flush=True)
                return val
            parts.append(p.cached(path,signature(stamp,group),build))
    ans={k:np.concatenate([part[k] for part in parts]) for k in parts[0]}
    check=verify(ans,original,z['model'])
    return ans,original,check


if __name__=='__main__':
    ans,_,check=collect()
    print('checks',check,'direct',ans['err'].max(),'trials',ans['checked'].sum(),
          'pairs',ans['pairs'].sum(axis=0))
