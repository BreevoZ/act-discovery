"""Z51. Can one translation explain the signed microwave gradients?"""
import numpy as np
import pandas as pd
from . import microwave_shift_stats as st

a=st.a
s=a.s
T=a.m.MAPS.index('tsznull')
MAIN='B_miss'


def crossing(out,key,point,se,loo,boot=None):
    n,x=st.roots(point)
    nl,xl=st.roots(loo)
    row=dict(**key,zeros=int(n),root=float(x),regions=len(loo),leave_ok=int((nl==1).sum()))
    if np.isfinite(x) and np.isfinite(xl).all():
        row.update(deletion=xl.std()*np.sqrt(len(loo)-1.))
    if boot is not None:
        nb,xb=st.roots(boot)
        keep=xb[np.isfinite(xb)]
        row.update(draws=len(xb),unique=len(keep),missing=(nb==0).sum(),multiple=(nb>=2).sum())
        if len(keep)>=.95*len(xb):
            lo,hi=np.percentile(keep,[2.5,97.5])
            row.update(lo95=lo,hi95=hi)
    out['shift_roots'].append(row)


def primary(out,tag,code,w,f,point,se,boot):
    # Axis by radius by shift, d=0, +3, +7.5 at 2' for the six tests.
    r=1
    z=f[:,:,r,:,T]
    picked=(z/w.sum(axis=0)[None,:,None]).mean(axis=1)[:,st.PICK]
    np.testing.assert_allclose(picked.sum(axis=0),point[2,r,st.PICK],atol=1.e-11)
    p=s.rs.sign(picked/np.linalg.norm(picked,axis=0),n=s.SIGNS)
    for k,prob in zip(st.PICK,p):
        lo,hi=np.percentile(boot[:,2,r,k],[2.5,97.5])
        out['shift_test'].append(dict(tag=tag,map=a.m.MAPS[T],area=MAIN,blocks=len(code),
          radius=a.RADII[r],trial=a.SHIFTS[k],value=point[2,r,k],se=se[2,r,k],lo95=lo,hi95=hi,
          draws=len(boot),signs=s.SIGNS,p=prob))
        for i,b in enumerate(code):
            out['shift_blocks'].append(dict(tag=tag,trial=a.SHIFTS[k],block=b,
              w0=w[i,0],w1=w[i,1],west=z[i,0,k],north=z[i,1,k]))
    # Bonferroni across surveys. Dependence within each grid and axes is retained.
    c,low,high=st.simultaneous(point,se,boot,.975)
    for j,shift in enumerate(a.SHIFTS):
        for ax in range(3):
            for i,radius in enumerate(a.RADII):
                out['shift_bands'].append(dict(tag=tag,axis=st.AXES[ax],radius=radius,
                    trial=shift,value=point[ax,i,j],se=se[ax,i,j],critical=c,
                    lower=low[ax,i,j],upper=high[ax,i,j],
                    allowed=int(low[ax,i,j]<=0.<=high[ax,i,j])))
    return c


def curves(out,tag,d):
    primary_curves=None
    for area in st.AREAS:
        sel=st.include(d['group'],area)
        base=dict(tag=tag,area=area,fields=d['n'][sel].sum())
        cache={}
        for what in ['parallel','perp','level']:
            code,w,f=st.spatial(d,sel,what)
            point,se,loo=st.estimates(w,f)
            cache[what]=(point,se)
            if what!='parallel':
                continue
            draws=None
            if area==MAIN:
                draws=st.bootstrap(w,f[:,:,:,:,T],63565 if tag=='nvss' else 73566)
                primary(out,tag,code,w,f,point[...,T],se[...,T],draws)
                primary_curves=(point[...,T],draws)
            for j,mapname in enumerate(a.m.MAPS):
                for ax,label in enumerate(st.AXES):
                    for i,size in enumerate(a.RADII):
                        key=dict(**base,map=mapname,axis=label,radius=size)
                        crossing(out,key,point[ax,i,:,j],se[ax,i,:,j],loo[:,ax,i,:,j],
                           draws[:,ax,i] if draws is not None and j==T else None)
        for j,mapname in enumerate(a.m.MAPS):
            for ax,label in enumerate(st.AXES):
                for i,size in enumerate(a.RADII):
                    if area!=MAIN and ax!=2:
                        continue
                    for k,trial in enumerate(a.SHIFTS):
                        row=dict(**base,map=mapname,axis=label,radius=size,trial=trial)
                        for what,(p,err) in cache.items():
                            row.update({what:p[ax,i,k,j],what+'_se':err[ax,i,k,j]})
                        out['shift_curves'].append(row)
    return primary_curves


def transfer(out,registrations):
    """Apply one combined 2 arcmin root to each other curve. Joint regional draws."""
    for ref,(point,draws) in registrations.items():
        n,x=st.roots(np.concatenate([point[None,2,1,:],draws[:,2,1,:]]))
        for tag,(p,b) in registrations.items():
            for j,label in enumerate(st.AXES):
                for i,radius in enumerate(a.RADII):
                    if ref==tag and (j,i)==(2,1):
                        continue
                    vals=np.concatenate([p[None,j,i,:],b[:,j,i,:]])
                    y=st.interpolate(vals,x)
                    target=st.roots(vals)[1]
                    row=dict(reference=ref,tag=tag,axis=label,radius=radius,
                          ref_root=x[0],test_root=target[0],difference=target[0]-x[0],residual=y[0])
                    for name,w in [('residual',y),('difference',target-x)]:
                        v=w[1:][np.isfinite(w[1:])]
                        row[name+'_valid']=len(v)
                        if np.isfinite(w[0]) and len(v)>=.95*len(b):
                            lo,hi=np.percentile(v,[2.5,97.5])
                            row.update({name+'_se':v.std(ddof=1),name+'_lo':lo,name+'_hi':hi})
                    out['shift_transfer'].append(row)


def run():
    out={k:[] for k in ['shift_roots','shift_curves','shift_test','shift_blocks',
                        'shift_bands','shift_transfer']}
    regs={}
    for tag in a.q.r.rp.TAGS:
        regs[tag]=curves(out,tag,a.collect(tag))
    transfer(out,regs)
    if len(out['shift_test'])!=6:
        raise ArithmeticError('slope family')
    for row,v in zip(out['shift_test'],s.rs.holm([q['p'] for q in out['shift_test']])):
        row['holm']=v
    for k,rows in out.items():
        a.h.write(k,rows)
    print(pd.DataFrame(out['shift_test']).to_string(index=False))
    b=pd.DataFrame(out['shift_roots'])
    print(b[(b.area==MAIN)&(b['map']=='tsznull')][['tag','axis','radius','zeros','root',
           'deletion','unique','lo95','hi95']].to_string(index=False))


if __name__=='__main__':
    run()
