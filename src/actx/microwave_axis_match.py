"""Z57b. Compare one-axis A sites with two-axis B sites on common support."""
import numpy as np
from . import microwave_axis as m

e,h,c,l,p,rs=m.e,m.h,m.c,m.l,m.p,m.rs
NAMES=['dipole','score','cross','perpendicular']
AXES=['west','north']
SIGNS=99999


def inputs(tag,kind):
    if kind=='A':
        d=h.select(h.collect(tag))
        v=np.eye(2,dtype=int)[d['axis']]*d['sign'][:,None]
        pos=d['site']
    elif kind=='B':
        d=m.x.select(e.collect(tag))
        v=p.CLASSES[d['label']]*d['orient']
        row,col=np.divmod(d['site'],p.m.NX)
        pos=np.column_stack([col,row]).astype(float)
    else:
        raise KeyError(kind)
    return dict(**d,sgn=v,position=pos)


def weights(d):
    x=c.design(d,'difference_T')[-1]
    return l.fit(x,d['label'])[3:]


def axes(d):
    i,j=np.nonzero(d['sgn'])
    return dict(cell=d['cell'][i],hit=d['hit'][i],axis=j,sign=d['sgn'][i,j],
           orient=d['orient'][i],projection=np.where(j==0,d['cosine'][i],1.),row=i)


def records(d,co):
    a=axes(d)
    delta=d['image'][:,:,0]-d['image'][:,:,2]
    v=np.concatenate([delta/2.,d['image'][:,:,1]/20.],axis=1)
    log=np.einsum('irk,r->ik',v,co)/l.LOG2
    i,j=a['row'],a['axis']
    measure=np.stack([delta[:,0],log],axis=-1)
    z=np.column_stack([measure[i,j],measure[i,1-j]*(2*j-1)[:,None]])
    z[:,[1,3]]*=a['projection'][:,None]
    return dict(**a,value=z)


def combine(blocks):
    return {k:np.concatenate([d[k] for d in blocks]) for k in blocks[0]}


def strata(d,adjust):
    return np.column_stack([d['cell'],d['orient'],d['axis'],
           d['hit'] if adjust else np.zeros_like(d['hit'])])


def balance(a,b,adjust):
    code,j=np.unique(np.vstack([strata(a,adjust),strata(b,adjust)]),axis=0,return_inverse=True)
    def totals(d,group):
        sign=d['sign']
        n=np.bincount(group,minlength=len(code))
        mean=np.bincount(group,sign,minlength=len(code))/np.maximum(n,1)
        z=sign-mean[group]
        w=np.bincount(group,z*sign*d['projection'],minlength=len(code))
        g=np.zeros((len(code),d['value'].shape[1]))
        np.add.at(g,group,z[:,None]*d['value'])
        return w,g
    n=len(a['sign'])
    wa,ga=totals(a,j[:n])
    wb,gb=totals(b,j[n:])
    ok=(wa>0.)&(wb>0.)
    w=wa[ok]*wb[ok]/(wa[ok]+wb[ok])
    return code[ok],w,ga[ok]/wa[ok,None],gb[ok]/wb[ok,None]


def summarize(out,tag,a,b,adjust):
    code,w,x,y=balance(a,b,adjust)
    masks={'adjusted' if adjust else 'unadjusted':np.ones(len(w),bool)}
    if adjust:
        masks.update(miss=code[:,-1]==0,hit=code[:,-1]==1,
                     west=code[:,-2]==0,north=code[:,-2]==1)
    for sample,use in masks.items():
        cell=code[use,0]
        b0,_,weight=rs.counts(cell,w[use])
        vals=np.stack([x[use],y[use],y[use]-x[use]],axis=-1)
        total=rs.counts(cell,w[use,None,None]*vals)[2]
        avg,se,loo=rs.summarize(weight,total)
        prefix=dict(tag=tag,sample=sample,cells=len(b0),strata=use.sum(),weight=weight.sum())
        main=sample in ['adjusted','unadjusted']
        if main:
            t=total[:,:2,2]
            prob=rs.sign(t/np.linalg.norm(t,axis=0),n=SIGNS)
        for j,label in enumerate(NAMES):
            item=dict(**prefix,term=label,A=avg[j,0],A_se=se[j,0],B=avg[j,1],B_se=se[j,1],
                    difference=avg[j,2],se=se[j,2],low=loo[:,j,2].min(),high=loo[:,j,2].max())
            out['matched'].append(item)
            if main and j<2:
                out['matched_test'].append(dict(**item,signs=SIGNS,p=prob[j]))


def run():
    tags=p.q.rp.TAGS
    values=[]
    for i,tag in enumerate(tags):
        co=weights(inputs(tags[1-i],'B'))
        values.append([records(inputs(tag,k),co) for k in ['A','B']])
    out=dict(matched=[],matched_test=[])
    values.append([combine(s) for s in zip(*values,strict=True)])
    for tag,(a,b) in zip([*tags,'pooled'],values,strict=True):
        for adjust in [False,True]:
            summarize(out,tag,a,b,adjust)
    test=out['matched_test']
    assert len(test)==12
    for row,holm in zip(test,rs.holm([v['p'] for v in test]),strict=True):
        row['holm']=holm
    for name,rows in out.items():
        h.a.h.write('axis_'+name,rows)


if __name__=='__main__':
    run()
