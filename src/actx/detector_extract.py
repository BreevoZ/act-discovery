"""Z42. Compact per-detection ACT moments at the seven original tag positions."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
from . import sweep_extract as x
from .compact import signature

g,t,p,e,ex,m=x.g,x.t,x.p,x.e,x.ex,x.m
BASE=p.survey.BASE/'detector'
BATCH=3
N=len(m.OFFSETS)
GATES=['common','fixed']
SCREENS=['union','subtraction','inpainting']
K=len(SCREENS)


def split(h,raw,tab,pos,mask):
    """Align two separately packed failure masks with the verified union."""
    nx=mask.shape[1]
    x0,y0=np.rint(np.array(g.mt.c.car_xy(h,tab.ra.values[0],tab.dec.values[0]))-pos[0]).astype(int)
    y1,y2=max(0,y0),min(y0+len(mask),h['NAXIS2'])
    part=np.zeros((2,)+mask.shape,np.uint8)
    for k,dx in enumerate(g.mt.PIXELS):
        _,s,i=g.mt.gate.failures(raw,y1,y2,x0+dx,x0+dx+nx)
        part[0,y1-y0:y2-y0]|=g.BITS[k]*s
        part[1,y1-y0:y2-y0]|=g.BITS[k]*i
    np.testing.assert_array_equal(part[0]|part[1],mask)
    return (mask,part[0],part[1])


def detections(inputs,cat):
    h=inputs[0]
    with e.catalog.table('act') as data:
        np.testing.assert_array_equal(data['redshift'].astype(float),cat.z)
        np.testing.assert_allclose(ex.c.points(data['RADeg'],data['decDeg']),cat.xy,atol=1.e-12)
        clean=data['flags']==0
        np.testing.assert_equal(clean.sum(),8943)
    u,v=g.mt.c.cluster_xy(h,cat.xy)
    tags=np.zeros((len(cat.xy),K,N),bool)
    for k,dx in enumerate(g.mt.PIXELS):
        fl=g.mt.gate.proximity(h,inputs[3],(u+dx,v))
        tags[:,1:,k]=fl[:,:2]
    tags[:,0]=tags[:,1:].any(axis=1)
    return t.Detections(cKDTree(cat.xy),cat.z,tags,clean,0)


def probabilities(masks,dec,circles,truth):
    out=np.empty((len(circles),K,N))
    err=0.
    for k,mask in enumerate(masks):
        b,hit=g.integrate(mask,dec,circles)
        np.testing.assert_array_equal(hit,truth[:,k])
        out[:,k]=b
        if len(circles):
            pick=int(np.argmax((b*(1.-b)).sum(axis=1)))
            val,flag=g.reference(mask,dec,circles[pick])
            np.testing.assert_array_equal(flag,hit[pick])
            err=max(err,abs(val-b[pick]).max())
    if err>1.e-9 or (out[:,0]+1.e-11<out[:,1:].max(axis=1)).any() or (
               out[:,0]>out[:,1:].sum(axis=1)+1.e-11).any():
        raise ArithmeticError('invalid union')
    return out,err


def inputs_for(a,main,strict,ref):
    # [anchor, footprint, sky, design]. A single optical vector per anchor.
    w=np.stack([ex.weight(a,where,main,strict) for where in
                [np.ones(len(a),bool),e.west.west(a)]],axis=2)
    ids=a.list_id.values
    n=np.einsum('ngak,nl->gakl',(w>0.).astype(int),(ids[:,None]==np.arange(3)).astype(int))
    w*=a.q.values[:,None,None,None]
    q=np.einsum('n,ngak->gak',.5*(ids!=0),w)
    opt=np.concatenate([e.optical(a.iloc[k:k+ex.CHUNK],ref)[0]
                        for k in range(0,len(a),ex.CHUNK)])
    h=np.einsum('ngak,nwi->gakwi',w,opt,optimize=True)
    return w,n,q,h,opt@t.al.TRACE


def groups(j):
    idx,inverse=np.unique(j,return_inverse=True)
    indices=np.arange(len(j))
    return idx,csr_matrix((np.ones(len(j)),(inverse,indices)),shape=(len(idx),len(j)))


def aggregate(mat,w,v,prob):
    """One untagged and 21 predicted responses. Actual tags factor by detection."""
    n=mat.shape[0]
    out=np.empty((n,)+w.shape[1:]+(v.shape[1],1+K*N))
    z=np.column_stack([np.ones(len(w)),prob.reshape(len(w),K*N)])
    # Sum in small columns so the large outer product is never materialized.
    for h in range(v.shape[1]):
        u=w.reshape(len(w),12)*v[:,h,None]
        y=(mat@(u[:,:,None]*z[:,None,:]).reshape(len(w),12*(1+K*N)))
        out[...,h,:]=y.reshape((n,)+w.shape[1:]+(1+K*N,))
    return out


def region(inputs,ref,source,anchors,index,block):
    tab=anchors.iloc[index[block]]
    pos,d,mask,test=g.patch(inputs[0],inputs[3],tab)
    _,_,main,strict=ex.rules(test)
    main,strict=main[:,[1,0]],strict[:,[1,0]]
    if ((main[:,0]&~main[:,1])|(strict[:,0]&~strict[:,1])).any():
        raise ValueError('footprint nesting')
    use=main[:,1].copy()
    if not use.any():
        use[0]=True
        main[0]=False
    a=tab.loc[use]
    w,n,q,h,opt=inputs_for(a,main[use],strict[use],ref)
    i,j,_,coeff,circles,cuts=x.x.ragged(a,pos[use],source)
    ok=cuts[0]&(w[i,1,0,0]>0.)
    i,j,coeff,circles=i[ok],j[ok],coeff[ok],circles[ok]
    idx,mat=groups(j)
    masks=split(inputs[0],inputs[3],tab,pos,mask)
    b,err=probabilities(masks,d,circles,source.tags[j])
    random=a.list_id.values[i]!=0
    product=np.einsum('nwi,ni->nw',opt[i],coeff)
    v=np.column_stack([coeff*(.5*random)[:,None],product*(~random)[:,None],
                       product*random[:,None]])
    pair=w[i]>0.
    z=aggregate(mat,w[i],v,b)
    cnt=(mat@pair.reshape(len(i),12).astype(float)).astype(int).reshape(len(idx),2,2,3)
    return dict(block=np.array([block]),n=n[None],q=q[None],h=h[None],
        error=np.array([err]),cell=np.full(len(idx),block),det=idx,
        clean=source.clean[idx],hit=source.tags[idx],pairs=cnt,table=z)


def join(parts):
    return {k:np.concatenate([part[k] for part in parts]) for k in parts[0]}


def check(z,old,prior):
    blocks=z['block']
    prev=x.x.restrict(prior,blocks)
    np.testing.assert_array_equal(z['n'][:,0],prev['n'][:,:,1])
    if (z['n'][:,1,:,::2,:]<prev['n'][:,:,0,::2,:]).any():
        raise ValueError('historical nesting')
    errors=np.zeros((len(blocks),5))
    def compare(k,i,a,b):
        np.testing.assert_allclose(a,b,rtol=1.e-10,atol=1.e-8)
        errors[k,i]=abs(a-b).max()
    for k,block in enumerate(blocks):
        compare(k,0,z['q'][k,0],.5*prev['q'][k,:,1,:,1:].sum(axis=-1))
        compare(k,1,z['h'][k,0],prev['t'][k,:,1])
        j=int(np.searchsorted(old['block'],block))
        for f,clean in enumerate([True,z['clean']]):
            rows=(z['cell']==block)&clean
            raw=z['table'][rows,0]
            r=np.concatenate([raw[...,:3,:],raw[...,3:5,:]+raw[...,5:,:]],axis=-2)
            obs=np.einsum('nakv,nu->akvu',r[...,0],z['hit'][rows,0])
            untagged=r[...,0].sum(axis=0)
            abc=np.concatenate([prev['l'][k,:,1,:,f,0],prev['x'][k,:,1,:,:,f,0]],axis=-1)
            compare(k,2+f,untagged,abc)
            if j<len(old['block']) and old['block'][j]==block:
                pred=r[...,1:N+1].sum(axis=0)
                exp=old['table'][j,:,:,f,:,:N,:2]
                before=np.stack([obs,pred],axis=-1)
                compare(k,4,before,exp)
                errors[k,2+f]=max(errors[k,2+f],errors[k,4])
                count=z['pairs'][rows,0].sum(axis=0)
                np.testing.assert_array_equal(count[:,[0,2]],old['pairs'][j,:,f][:,[0,2]])
        errors[k,4]=z['error'][k]
    return errors


def collect(read_only=False):
    start=monotonic()
    prior,_=ex.collect(read_only=True)
    old=x.collect(read_only=True)[0]
    blocks=prior['block']
    cat=p.d.cp.Catalogs.read()
    stamp=signature(Path(__file__),Path(x.__file__),Path(x.x.__file__),Path(g.__file__),
        Path(g.__file__).with_suffix('.cpp'),Path(m.__file__),ex.version(cat,blocks),
        blocks,SCREENS,GATES,BATCH)
    paths=[BASE/f'{j:04d}.npz' for j in range(0,len(blocks),BATCH)]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('run detector_extract first')
        p.survey.pr.check_inputs(['mask4','sources4','inpaint4','act'])
        g.native()
        g.mt.native()
        p.grid.native()
    data=None
    parts=[]
    with p.s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=BATCH) as pool:
        for j,path in enumerate(paths):
            group=blocks[j*BATCH:(j+1)*BATCH]
            def build():
                nonlocal data
                if data is None:
                    a,idx,ref=t.assemble(inputs[0],e.collect(read_only=True)[0])
                    data=ref,detections(inputs,cat),a,idx
                    print('prepared',round(monotonic()-start,1),flush=True)
                def job(block):
                    return region(inputs,*data,block)
                ans=join(list(pool.map(job,group)))
                err=check(ans,old,prior)
                print('detectors',j+1,len(paths),round(monotonic()-start,1),
                      'rows',len(ans['det']),'err',err.max(),flush=True)
                return ans
            parts.append(p.cached(path,signature(stamp,group),build))
    z=join(parts)
    np.testing.assert_array_equal(z['block'],blocks)
    z['checks']=check(z,old,prior)
    idx,first,inverse=np.unique(z['det'],return_index=True,return_inverse=True)
    for key in ['hit','clean']:
        np.testing.assert_array_equal(z[key][first][inverse],z[key])
    if not all(np.isfinite(u).all() for u in z.values()):
        raise ArithmeticError('nonfinite')
    return z,prior


if __name__=='__main__':
    z,_=collect()
    print('rows',len(z['det']),'unique',len(np.unique(z['det'])),
          'pairs',z['pairs'].sum(axis=0),'max',z['checks'].max(axis=0))
