"""Z43b. Restricted angular comparisons with a common optical normalization."""
import numpy as np
from . import direction_clear as c

a,x,b,s=c.a,c.x,c.b,c.a.s


def estimate(z,prior):
    y=z['table']
    full=np.concatenate([y,np.zeros_like(y[:,:,:2])],axis=2)
    def compact(moments):
        net=moments[:,:,0,0]-moments[:,:,0,1]
        return np.einsum('b,nbik->nik',b.m.DESIGN[a.L],net)
    terms,du=[compact(u) for u in b.uncertainty(full,prior['q'],prior['h'])]
    original,score=a.estimate(prior)
    def include_square(got,target):
        before=a.split(target[:,a.L,:,2])[:,c.FOCUS,:,0]
        np.testing.assert_allclose(got[:,:,0],before,atol=1.e-12)
        square=a.split(target[:,a.L,:,3])[:,c.FOCUS,:,0]
        return np.concatenate([got,square[:,:,None]],axis=-1)
    return include_square(terms,original),include_square(du,score)


def detail(terms,scores):
    value=terms.sum()
    ref=s.scale(scores)
    return dict(value=value,se=ref)


def run():
    z,prior,err=c.collect(read_only=True)
    terms,du=estimate(z,prior)
    out=dict(clear=[],clear_scan=[],clear_focus=[])
    counts=[]
    for key in ['pairs','strict']:
        lost=prior['lost' if key=='pairs' else 'strict_lost']
        order=np.stack([prior[key]-lost]*c.M,axis=1)
        if (order>z[key][:,:,2]).any():
            raise ValueError('square not contained in orbit')
        counts.append(np.concatenate([z[key],order[:,:,None]],axis=-1))
    for k,label in enumerate(c.RULES+['square']):
        y=terms[:,:,k]
        u=du[:,:,k]
        info,stat=a.scan(y,285)
        out['clear_scan'].append(dict(rule=label,**stat,error=err,direct=z['err'].max(),
                                      trials=z['count'].sum()))
        for j,angle in enumerate(x.AXES):
            norm,v,p,adj=[w[j] for w in info]
            n=counts[0][:,j,k]
            out['clear'].append(dict(rule=label,axis=angle,cells=np.count_nonzero(n),
                pairs=n.sum(),strict=counts[1][:,j,k].sum(),**detail(y[:,j],u[:,j]),
                norm=norm,u=v,flip=p,adjusted=adj))
        for group,coef in [('ra',np.eye(c.M)[0]),('off_ra',a.OFF_RA/a.OFF_RA.sum())]:
            t=y@coef
            q=u@coef
            change=t-terms[:,:,0]@coef
            v=du[:,:,0]@coef
            gap=q-v
            cov=(gap@v)*len(q)/(len(q)-1.)
            sd=s.scale(gap)*s.scale(v)
            out['clear_focus'].append(dict(rule=label,group=group,**detail(t,q),
                      delta=change.sum(),delta_se=s.scale(gap),covariance=cov,
                      correlation=cov/sd if sd>0. else np.nan))
    print(out['clear_focus'])
    a.finish(out)


if __name__=='__main__':
    run()
