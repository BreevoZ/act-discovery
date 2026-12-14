"""Z43. Rotate displaced tags through 48 map directions at 24 nominal radii."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.ndimage import maximum_filter
from . import detector_model as b
from .compact import signature

d=b.d
p,t,e,ex,g,x=d.p,d.t,d.e,d.ex,d.g,d.x
BASE=p.survey.BASE/'direction'
BATCH=3
RADII=np.arange(5,29)*.25
AXES=np.arange(48)*3.75
UNIT=np.column_stack([-np.cos(np.deg2rad(AXES)),np.sin(np.deg2rad(AXES))])
STEP=np.rint((120.*RADII)[:,None,None]*UNIT).astype(int)
SHIFT=np.vstack([np.zeros((1,2),int),np.stack([-STEP,STEP],axis=2).reshape(-1,2)])
MARGIN=840
K=len(SHIFT)
N=d.N
assert np.max(abs(SHIFT))==MARGIN and len(np.unique(SHIFT,axis=0))==K==2305
ORIGINAL=np.array([int(np.flatnonzero((SHIFT==[v,0]).all(axis=1))[0]) for v in g.mt.PIXELS])


def envelope(f,m):
    # A square around each pixel spanning every requested displacement.
    if min(f.shape)<=2*m or m<1:
        raise ValueError('margin')
    return maximum_filter(f,size=2*m+1,mode='constant',cval=1)[m:-m,m:-m].copy()


def prepare(h,raw,tab,pos,shape):
    nx=shape[1]
    x0,y0=np.rint(np.array(g.mt.c.car_xy(h,tab.ra.values[0],tab.dec.values[0]))-pos[0]).astype(int)
    yl,yr=y0-MARGIN,y0+shape[0]+MARGIN
    y1,y2=max(0,yl),min(yr,h['NAXIS2'])
    f,s,i=g.mt.gate.failures(raw,y1,y2,x0-MARGIN,x0+nx+MARGIN)
    masks=np.zeros((yr-yl,nx+2*MARGIN),np.uint8)
    masks[y1-yl:y2-yl]=s|i
    footprint=np.ones_like(masks)
    footprint[y1-yl:y2-yl]=f
    return masks,envelope(footprint,MARGIN)


def pack(frame,delta,m=MARGIN):
    shape=tuple(n-2*m for n in frame.shape)
    out=np.zeros(shape,np.uint8)
    if len(delta)>N or np.abs(delta).max()>m:
        raise ValueError('shift range')
    for k,(dx,dy) in enumerate(delta):
        x0,y0=m+dx,m+dy
        out|=frame[y0:y0+shape[0],x0:x0+shape[1]]*g.BITS[k]
    return out


def integrals(frame,footprint,dec,circles,matrix,block):
    n=len(circles)
    fp,_=g.integrate(footprint,dec,circles)
    flag=fp[:,0]>1.e-13
    err=0.
    count=0
    out=np.zeros((15,K,3))
    if n:
        k=int(np.argmax(fp[:,0]*(1.-fp[:,0])))
        val=g.reference(footprint,dec,circles[k])[0]
        err=abs(val-fp[k]).max()
    for start in range(0,K,N):
        delta=SHIFT[start:start+N]
        size=len(delta)
        mask=pack(frame,delta)
        prob,hit=g.integrate(mask,dec,circles)
        if n and start//N==(37*int(block))%((K+N-1)//N):
            index=int(np.argmax((prob*(1.-prob)).sum(axis=-1)))
            val,actual=g.reference(mask,dec,circles[index])
            err=max(err,abs(val-prob[index]).max())
            np.testing.assert_array_equal(actual,hit[index])
            count+=1
        z=np.stack([hit,prob,(hit-prob)*(~flag[:,None])],axis=-1)
        out[:,start:start+size]=(matrix.T@z.reshape(n,3*N)).reshape(15,N,3)[:,:size]
    if err>1.e-9:
        raise ArithmeticError('direct angular integral')
    return out.reshape(3,5,K,3),flag,err,count


def region(inputs,ref,source,anchors,index,block):
    tab=anchors.iloc[index[block]]
    pos,dec,origin,test=g.patch(inputs[0],inputs[3],tab)
    _,_,main,strict=ex.rules(test)
    use=main[:,0]&e.west.west(tab)
    a=tab.loc[use]
    w=ex.weight(a,np.ones(len(a),bool),main[use,:1],strict[use,:1])[:,0]
    w*=a.q.values[:,None]
    q=np.einsum('n,nk->k',.5*(a.list_id.values!=0),w)
    opt=np.concatenate([e.optical(a.iloc[k:k+ex.CHUNK],ref)[0]
                        for k in range(0,len(a),ex.CHUNK)])
    h=np.einsum('nk,nwi->kwi',w,opt,optimize=True)
    i,j,_,coeff,circles,cuts=x.x.ragged(a,pos[use],source)
    keep=cuts[1]
    i,j,coeff,circles=i[keep],j[keep],coeff[keep],circles[keep]
    product=np.einsum('nwi,ni->nw',opt[i]@t.al.TRACE,coeff)
    v=np.column_stack([coeff*(.5*(a.list_id.values[i]!=0.))[:,None],product])
    matrix=(w[i,:,None]*v[:,None,:]).reshape(len(i),15)
    frame,footprint=prepare(inputs[0],inputs[3],tab,pos,origin.shape)
    np.testing.assert_array_equal(pack(frame,SHIFT[ORIGINAL]),origin)
    table,edge,err,count=integrals(frame,footprint,dec,circles,matrix,block)
    return dict(block=block,table=table,q=q,h=h,pairs=len(j),lost=edge.sum(),
        strict=(w[i,2]>0.).sum(),strict_lost=(edge&(w[i,2]>0.)).sum(),err=err,count=count)


def expected(data):
    meta=b.info(data,'clean')
    def by_area(vec):
        return b.sum_by(vec,meta['cell'],len(data['q']))
    obs=by_area(b.make(data,meta,'observed')[:,:,:,0])
    pred=by_area(b.make(data,meta,'predicted')[:,:,:,0])
    a=np.stack([obs,pred],axis=-1)
    pairs=by_area(data['pairs'][meta['where']]).astype(int)
    return dict(block=data['block'],table=np.concatenate([a[:,:,:3],a[:,:,3:5]+a[:,:,5:]],axis=2),
                q=data['q'],h=data['h'],pairs=pairs[:,0],strict=pairs[:,2])


def verify(z,target):
    for name in ['block','pairs','strict']:
        np.testing.assert_array_equal(z[name],target[name])
    if not all(np.isfinite(y).all() for y in z.values()):
        raise ArithmeticError('nonfinite')
    err=[]
    for name in ['q','h','table']:
        y=z[name] if name!='table' else np.take(z[name],ORIGINAL,axis=-2)[...,:2]
        np.testing.assert_allclose(y,target[name],rtol=1.e-10,atol=1.e-8)
        err.append(np.max(abs(y-target[name])))
    return np.array(err)


def collect(read_only=False):
    start=monotonic()
    z,prior=d.collect(read_only=True)
    target=expected(b.cells(z,prior,'west','D'))
    blocks=target['block']
    cat=p.d.cp.Catalogs.read()
    stamp=signature(Path(__file__),Path(b.__file__),Path(d.__file__),
        Path(x.__file__),Path(x.x.__file__),Path(g.__file__),Path(g.__file__).with_suffix('.cpp'),
        ex.version(cat,prior['block']),blocks,SHIFT,BATCH)
    paths=[BASE/f'{i:04d}.npz' for i in range(0,len(blocks),BATCH)]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('run direction_extract first')
        p.survey.pr.check_inputs(['mask4','sources4','inpaint4','act'])
        g.native()
        g.mt.native()
        p.grid.native()
    del z,prior
    data=None
    parts=[]
    with p.s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=BATCH) as pool:
        for j,path in enumerate(paths):
            sl=slice(j*BATCH,(j+1)*BATCH)
            group=blocks[sl]
            def build():
                nonlocal data
                if data is None:
                    a,idx,ref=t.assemble(inputs[0],e.collect(read_only=True)[0])
                    data=ref,d.detections(inputs,cat),a,idx
                    print('prepared',round(monotonic()-start,1),flush=True)
                def job(block):
                    return region(inputs,*data,block)
                part=p.stack(list(pool.map(job,group)))
                err=verify(part,{k:v[sl] for k,v in target.items()})
                print('directions',j+1,len(paths),round(monotonic()-start,1),
                   'pairs',part['pairs'].sum(),'lost',part['lost'].sum(),
                   'err',err.max(),flush=True)
                return part
            parts.append(p.cached(path,signature(stamp,group),build))
    ans=d.join(parts)
    return ans,verify(ans,target)


if __name__=='__main__':
    z,err=collect()
    print('old',err,'direct',z['err'].max(),'count',z['count'].sum(),
          'pairs',z['pairs'].sum(),'lost',z['lost'].sum(),
          'strict',z['strict'].sum(),'strict_lost',z['strict_lost'].sum())
