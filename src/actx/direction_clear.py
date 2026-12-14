"""Z43b. Clear the two actual translations and the 4-degree orbit separately."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from . import direction_stats as a
from .compact import signature

x,b=a.x,a.b
p,g,t,e,d=x.p,x.g,x.t,x.e,x.d
M=a.M
N=x.N
BASE=p.survey.BASE/'direction_clear'
BATCH=x.BATCH
FOCUS=a.FOCUS[0]
DELTA=x.STEP[FOCUS]
MARGIN=int(np.max(abs(DELTA)))
RULES=['all','axis','orbit']
POSITIONS=np.arange(x.K)[1:].reshape(a.N,M,2)[FOCUS]


def images(h,raw,tab,pos,shape):
    nx=shape[1]
    x0,y0=np.rint(np.array(g.mt.c.car_xy(h,tab.ra.values[0],tab.dec.values[0]))-pos[0]).astype(int)
    yl,yr=y0-MARGIN,y0+shape[0]+MARGIN
    y1,y2=max(0,yl),min(yr,h['NAXIS2'])
    f,s,i=g.mt.gate.failures(raw,y1,y2,x0-MARGIN,x0+nx+MARGIN)
    mask=np.zeros((yr-yl,nx+2*MARGIN),np.uint8)
    mask[y1-yl:y2-yl]=s|i
    footprint=np.ones_like(mask)
    footprint[y1-yl:y2-yl]=f
    return mask,footprint


def evaluate(mask,footprint,dec,circles,block):
    n=len(circles)
    diff=np.empty((n,M))
    clear=np.empty((n,M),bool)
    err=0.
    discord=0
    check=0
    for start in range(0,M,N):
        delta=DELTA[start:start+N]
        m=len(delta)
        cols=slice(start,start+m)
        frame=x.pack(footprint,delta,MARGIN)|x.pack(footprint,-delta,MARGIN)
        q,hit=g.integrate(frame,dec,circles)
        clean=q[:,:m]<=1.e-13
        discord+=np.sum(clean&hit[:,:m])
        clear[:,cols]=clean&~hit[:,:m]
        if n and start//N==int(block)%((M+N-1)//N):
            pos=int(np.argmax((q*(1.-q)).sum(axis=1)))
            truth,flags=g.reference(frame,dec,circles[pos])
            np.testing.assert_array_equal(flags,hit[pos])
            err=max(err,abs(truth-q[pos]).max())
            check+=1
        diff[:,cols]=0.
        for shift in [delta,-delta]:
            pred,obs=g.integrate(x.pack(mask,shift,MARGIN),dec,circles)
            diff[:,cols]+=.5*(obs[:,:m]-pred[:,:m])
    if err>1.e-9 or discord:
        raise ArithmeticError((err,discord))
    return diff,clear,err,check


def region(inputs,ref,source,anchors,index,block):
    tab=anchors.iloc[index[block]]
    pos,dec,origin,test=g.patch(inputs[0],inputs[3],tab)
    _,_,main,strict=x.ex.rules(test)
    use=main[:,0]&e.west.west(tab)
    tab_use=tab.loc[use]
    w=x.ex.weight(tab_use,np.ones(len(tab_use),bool),main[use,:1],strict[use,:1])[:,0]
    w*=tab_use.q.values[:,None]
    i,j,_,coeff,circles,cuts=x.x.x.ragged(tab_use,pos[use],source)
    keep=cuts[1]
    i,coeff,circles=i[keep],coeff[keep],circles[keep]
    # Only anchors entering an eligible pair need an optical vector.
    v=np.zeros((len(i),2))
    if len(i):
        key,idx=np.unique(i,return_inverse=True)
        opt=e.optical(tab_use.iloc[key],ref)[0]@t.al.TRACE
        v=np.einsum('nwi,ni->nw',opt[idx],coeff)
    design=np.column_stack([coeff*(.5*(tab_use.list_id.values[i]!=0.))[:,None],v])
    matrix=(w[i,:,None]*design[:,None,:]).reshape(len(i),15)
    frames=images(inputs[0],inputs[3],tab,pos,origin.shape)
    residual,ok,err,count=evaluate(*frames,dec,circles,block)
    orbit=np.broadcast_to(ok.all(axis=1)[:,None],ok.shape)
    if (orbit&~ok).any():
        raise ArithmeticError('support')
    valid=np.stack([np.ones_like(ok),ok,orbit],axis=-1)
    raw=matrix.T@(residual[:,:,None]*valid).reshape(len(i),3*M)
    return dict(block=block,table=raw.reshape(3,5,M,3),count=count,err=err,
        pairs=valid.sum(axis=0),strict=valid[w[i,2]>0.].sum(axis=0))


def check(z,prior):
    np.testing.assert_array_equal(z['block'],prior['block'])
    for name in ['pairs','strict']:
        np.testing.assert_array_equal(z[name][:,:,0],np.broadcast_to(prior[name][:,None],z[name][:,:,0].shape))
        if (np.diff(z[name],axis=-1)>0).any():
            raise ValueError('non-nested clearance')
    ref=prior['table']
    expected=np.take(ref[...,0]-ref[...,1],POSITIONS,axis=-1).mean(axis=-1)
    np.testing.assert_allclose(z['table'][...,0],expected,atol=1.e-8,rtol=1.e-10)
    return abs(z['table'][...,0]-expected).max()


def collect(read_only=False):
    start=monotonic()
    prior=x.collect(read_only=True)[0]
    blocks=prior['block']
    cat=p.d.cp.Catalogs.read()
    stamp=signature(Path(__file__),Path(x.__file__),Path(a.__file__),Path(d.__file__),
        Path(x.x.x.__file__),Path(g.__file__),Path(g.__file__).with_suffix('.cpp'),
        x.ex.version(cat,e.collect(read_only=True)[0]['block']),blocks,DELTA,BATCH)
    paths=[BASE/f'{k:04d}.npz' for k in range(0,len(blocks),BATCH)]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('run direction_clear first')
        p.survey.pr.check_inputs(['mask4','sources4','inpaint4','act'])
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
                    tab,idx,ref=t.assemble(inputs[0],e.collect(read_only=True)[0])
                    data=ref,d.detections(inputs,cat),tab,idx
                    print('prepared',round(monotonic()-start,1),flush=True)
                def job(block):
                    return region(inputs,*data,block)
                part=p.stack(list(pool.map(job,group)))
                err=check(part,{k:v[sl] for k,v in prior.items()})
                print('clearance',j+1,len(paths),round(monotonic()-start,1),
                   'pairs',part['pairs'][:,0].sum(axis=0),'err',err,flush=True)
                return part
            parts.append(p.cached(path,signature(stamp,group),build))
    z=d.join(parts)
    return z,prior,check(z,prior)


if __name__=='__main__':
    z,_,err=collect()
    print('max',err,z['err'].max(),'pairs',z['pairs'][:,0].sum(axis=0))
