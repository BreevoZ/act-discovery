"""Z56b. Directional signal and prediction from a displaced radial profile."""
import numpy as np
from . import microwave_exterior as x

l,e,p,rs=x.l,x.e,x.p,x.rs
MAPS=l.MAPS+['y4_minus_cib4','y4_minus_triple']
PRIMARY=['tsznull','y4','y4_minus_cib4']
TERMS=['mean','derivative','parallel','prediction','residual','cross','cross_prediction','cross_residual']
AXES=['west','north','both']
SIGNS=99999


def center(z,group):
    _,j,n=np.unique(group,return_inverse=True,return_counts=True)
    total=np.zeros((len(n),z.shape[1]))
    np.add.at(total,j,z)
    return z-total[j]/n[j,None]


def projected(s,z,cos,profile):
    """Per-axis normalization and sums. Profile rows by ring, map and coefficient."""
    b=s*np.column_stack([cos,np.ones_like(cos)])
    w=z*b
    if w.min()< -1.e-12:
        raise ValueError('negative weight')
    level,deriv=profile[:,:,:,0,None],profile[:,:,:,1,None]
    vec=profile[:,:,:,2:]
    theory=-.25*deriv*b[:,None,None,:]
    def rotate(q):
        return q[:,:,:,::-1]*[-1.,1.]
    f=z[:,None,None,:]
    y=w[:,None,None,:]
    v=[level*y,deriv*y]
    for h,k in [(vec,theory),(rotate(vec),rotate(theory))]:
        v.extend([f*h,f*k,f*(h-k)])
    return w,np.stack(v,axis=-1)


def stats(d,profile,axis,sign=False):
    s=p.CLASSES[d['label']]*d['orient']
    z=center(s,x.strata(d))
    w,h=projected(s,z,d['cosine'],profile)
    if axis=='both':
        val,h=w.sum(axis=1),h.sum(axis=-2)
    else:
        k=AXES.index(axis)
        val,h=w[:,k],h[:,:,:,k]
    _,_,wt=rs.counts(d['cell'],val)
    _,_,tot=rs.counts(d['cell'],h)
    take=wt>0
    avg,se,loo=rs.summarize(wt[take],tot[take])
    prob=np.full_like(avg,np.nan)
    if sign:
        rows=tot[take][:,:,[MAPS.index(k) for k in PRIMARY]][:,:,:,[2,4]]
        mat=rows.reshape(len(rows),-1)
        pv=rs.sign(mat/np.linalg.norm(mat,axis=0),n=SIGNS).reshape(rows.shape[1:])
        for j,name in enumerate(PRIMARY):
            prob[:,MAPS.index(name),2]=pv[:,j,0]
            prob[:,MAPS.index(name),4]=pv[:,j,1]
    return dict(weight=wt.sum(),used=(val>0).sum(),cells=take.sum()),avg,se,prob,loo


def beyond(z):
    return np.concatenate([z,z[:,:,0:1]-z[:,:,[2,3]]],axis=2)


def evaluate(out,tag,data,low,high,flag):
    sel=data['valid'][:,low-4:high-4].all(axis=1)
    if flag!='all':
        sel&=data['hit']==(flag=='hit')
    d=x.select(data,low,high,sel)
    v=beyond(data['profile'][sel,low-4:high-4])
    for axis in AXES:
        active=flag=='all' and axis=='both' and low==4 and high==8
        support,mean,se,prob,loo=stats(d,v,axis,active)
        for h in range(high-low):
            for j,name in enumerate(MAPS):
                row=dict(tag=tag,status=flag,selection=str(low)+'to'+str(high),axis=axis,
                   low=low+h,map=name,fields=len(v),**support)
                vals={}
                for k,key in enumerate(TERMS):
                    vals[key]=mean[h,j,k]
                    vals[key+'_se']=se[h,j,k]
                    if np.isfinite(prob[h,j,k]):
                        out['test'].append(dict(**row,term=key,value=mean[h,j,k],
                           se=se[h,j,k],min_delete=loo[:,h,j,k].min(),max_delete=loo[:,h,j,k].max(),
                           signs=SIGNS,p=prob[h,j,k]))
                out['profile'].append(dict(**row,**vals))


def run():
    out=dict(test=[],profile=[])
    for tag in p.q.rp.TAGS:
        d=e.collect(tag)
        for low,high in [(4,8),(8,12),(4,12)]:
            for flag in ['all','miss','hit']:
                evaluate(out,tag,d,low,high,flag)
    assert len(out['test'])==48
    for row,v in zip(out['test'],rs.holm([r['p'] for r in out['test']]),strict=True):
        row['holm']=v
    for key,rows in out.items():
        name='profile_test' if key=='test' else key
        p.a.h.write('exterior_'+name,rows)


if __name__=='__main__':
    run()
