"""Z57c. Reflected differences conditional on measured native signs and label group."""
import numpy as np
from . import microwave_reflection_pixel as f

g,p,rs=f.g,f.p,f.g.rs
TERMS=['dipole','temperature','mock','bound','cross']
LABELS=['opposite','common','matching']


def contribution(d,value):
    t=g.axes(d)
    _,group=np.unique(g.strata(t,True),axis=0,return_inverse=True)
    k,axis=t['row'],t['axis']
    q=t['sign']
    z=q-(np.bincount(group,q)/np.bincount(group))[group]
    weight=z*q*t['projection']
    v=value[k,:,:,axis,:4].copy()
    v[:,:,:,3]*=np.sign(z)[:,None,None]
    perp=(2*axis-1)[:,None,None]*value[k,:,:,1-axis,0]
    x=np.concatenate([v,perp[:,:,:,None]],axis=-1)
    return t,weight,z[:,None,None,None]*x


def process(out,tag,kind,d,value):
    t,w,z=contribution(d,value)
    for axis in ['west','north','both']:
        for sub in ['all','miss','hit']:
            use=np.ones(len(w),bool)
            if axis!='both':
                use&=t['axis']==g.AXES.index(axis)
            if sub!='all':
                use&=t['hit']==(sub=='hit')
            region=t['cell'][use]
            _,_,weight=rs.counts(region,w[use])
            _,_,tot=rs.counts(region,z[use])
            eligible=weight>0.
            num=tot[eligible]
            den=weight[eligible]
            avg,err,loo=rs.summarize(den,num)
            diff,se,_=rs.summarize(den,num[:,2]-num[:,1])
            base=dict(tag=tag,group=kind,axis=axis,status=sub,fields=len(np.unique(t['row'][use])),
                  cells=len(den),weights=den.sum(),directions=use.sum())
            for j,name in enumerate(LABELS):
                for k,low in enumerate(f.LOW):
                    row=dict(**base,center=name,low=low)
                    for v,term in enumerate(TERMS):
                        row[term]=avg[j,k,v]
                        row[term+'_se']=err[j,k,v]
                    out['profile'].append(row)
            for k,low in enumerate(f.LOW):
                out['contrast'].append(dict(**base,low=low,difference=diff[k,0],se=se[k,0],
                         mock=diff[k,2],mock_se=se[k,2],temperature=diff[k,1],temperature_se=se[k,1]))
            if sub=='all':
                x=num[:,2,0,0]
                prob=rs.sign(x[:,None]/np.linalg.norm(x),n=g.SIGNS)[0]
                out['test'].append(dict(**base,value=avg[2,0,0],se=err[2,0,0],
                    low_delete=loo[:,2,0,0].min(),high_delete=loo[:,2,0,0].max(),
                    bound=avg[2,0,3],signs=g.SIGNS,p=prob))


def run():
    out=dict(profile=[],contrast=[],test=[])
    for tag in p.q.rp.TAGS:
        for kind in ['A','B']:
            d,value=f.collect(tag,kind)
            process(out,tag,kind,d,value)
    test=out['test']
    assert len(test)==12
    for row,holm in zip(test,rs.holm([v['p'] for v in test]),strict=True):
        row['holm']=holm
    for name,rows in out.items():
        f.a.h.write('reflection_'+name,rows)


if __name__=='__main__':
    run()
