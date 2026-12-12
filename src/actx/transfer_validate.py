"""Y1. Joint re-estimation of training and target effects in large and small sky cells."""
from time import monotonic
import numpy as np
import pandas as pd
from .transfer_score import LABELS,METRICS,sample,load,training,build,pair_risk,moments,summary,folds,sky_blocks,OUT
from .balance import features,fit_tilt
from .matched_literal import direct_pairs
from .conditional_checks import merge_blocks


class Perturbation:
    def __init__(self,cal,q,x,y):
        self.cal=cal
        i,j,w=direct_pairs(q.assign(mass=q.logM))
        D,_=features(q,'bcg')
        self.delta=D[i]-D[j]
        self.base=w
        self.b=sky_blocks(q.ra.values,q.dec.values)[i]
        self.fold=folds(self.b)
        self.dx=x[i]-x[j]
        self.dy=y[i]-y[j]
        self.u=fit_tilt(w,self.delta)[0]

    def __call__(self,blocks,eps):
        change=np.isin(self.b,blocks)
        train=np.isin(self.cal.blocks,blocks)
        theta=self.cal.refit(eps*train) if train.any() else self.cal.beta
        if change.any():
            w=self.base*(1.+eps*change)
            take=w>0.
            u=np.zeros_like(w)
            u[take]=fit_tilt(w[take],self.delta[take])[0]
        else:
            u=self.u
        x=(self.dx*theta[self.fold]).sum(axis=1)
        return summary(u@moments(x,self.dy))


def finite(label,r,g,eps=.0005):
    idx=[r.index(k) for k in ['predicted','actual','residual','gain','slope','gain_centered','rms_pred','rms_actual']]
    ids=np.unique(np.concatenate([np.abs(scores[:,idx]).argmax(axis=0) for scores in [r.direct,r.learned,r.scores]]))
    out=[]
    for j in ids:
        b=[r.blocks[j]]
        check=(g(b,eps)-g(b,-eps))/(2.*eps)
        err=(check-r.scores[j])/r.se()
        if abs(err).max()>1.e-6:
            raise ValueError('Failed finite geographic derivative')
        for k,name in enumerate(METRICS):
            out.append(dict(cohort=label,quantity=name,block=b[0],analytic=r.scores[j,k],
                            finite=check[k],eps=eps,relative_to_se=err[k]))
    return out


def leave_out(label,r,g):
    info=[]
    values=[]
    sets=[(6.,0.),(12.,0.),(12.,6.),(18.,0.),(24.,0.),(24.,12.),(36.,0.)]
    for width,offset in sets:
        region=merge_blocks(r.blocks,width,offset)
        groups=np.unique(region)
        m=np.stack([g(r.blocks[region==i],-1.) for i in groups])
        linear=np.stack([r.scores[region==i].sum(axis=0) for i in groups])
        active=np.linalg.norm(linear,axis=1)>0.
        full=len(m)
        se_s=np.linalg.norm(linear,axis=0)*np.sqrt(full/(full-1.))
        se_j=np.linalg.norm(m-m.mean(axis=0),axis=0)*np.sqrt((full-1.)/full)
        sq=linear**2
        ess=sq.sum(axis=0)**2/(sq*sq).sum(axis=0)
        f=dict(cohort=label,width=width,offset=offset)
        for j,key in enumerate(METRICS):
            null=1. if key.startswith('slope') else 0.
            info.append(dict(**f,groups=full,active=active.sum(),quantity=key,value=r.values[j],
                score=se_s[j],jackknife=se_j[j],t_jack=(r.values[j]-null)/se_j[j],
                effective=ess[j],min_leave=m[:,j].min(),max_leave=m[:,j].max(),
                influential=groups[np.argmax(abs(m[:,j]-r.values[j]))]))
        values.append(pd.DataFrame(m,columns=METRICS).assign(**f,group=groups))
    return info,values


def run():
    start=monotonic()
    a,b,u,r=load()
    X,y,fit,diff,cal=training(a,u)
    labels=r.iloc[:len(a)]
    fine=[]
    errors=[]
    table=[]
    for kind in LABELS:
        k=sample(a,labels,kind)
        q=a[k].reset_index(drop=True)
        x=X[:len(a)][k]
        z=labels.MV_long.values[k]
        d=build(q,'logM',retain=True)
        f=pair_risk(cal,d,q,x,z)
        fun=Perturbation(cal,q,x,z)
        np.testing.assert_allclose(fun([],0.),f.values,atol=2.e-11)
        fine.extend(finite(kind,f,fun))
        e,v=leave_out(kind,f,fun)
        errors.extend(e)
        table.extend(v)
        print(kind,round(monotonic()-start,1),flush=True)
    pd.DataFrame(fine).to_csv(OUT/'transfer_derivatives.csv',index=False,float_format='%.12g')
    pd.concat(table,ignore_index=True).to_csv(OUT/'transfer_leave.csv',index=False,float_format='%.12g')
    s=pd.DataFrame(errors)
    s.to_csv(OUT/'transfer_errors.csv',index=False,float_format='%.12g')
    print(s.query('width==6 & quantity in ("predicted","actual","residual","gain","slope")').round(6).to_string(index=False))


if __name__=='__main__':
    run()
