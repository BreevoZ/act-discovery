"""Z23. Exact Gaussian noise propagation on observed pair graphs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student,norm
from . import angular_pair_data as d
from .compact import signature,write_csv
from .pair_reference import cached
from .shell_injection import decisions

DRAWS=16384
SEED=770188
FRACTION=.25
SCENARIOS=['independent','patch','sign','slope','mix','even']


def matrices(e,weights,group):
    """Score covariance factors for independent endpoints and common patch noise."""
    r=np.column_stack([q.r for q in weights])
    f=np.column_stack([q.f for q in weights])
    c=np.zeros((group.max()+1,len(weights)))
    np.add.at(c,group,r)
    return dict(site=r.T@r,patch=c.T@c,edge=2.*(f.T@f),
                across=2.*(f.T@(f*(group[e.i]!=group[e.j])[:,None])))


def build(z):
    tab=d.d.d.vd.sample('lrg')
    q=d.d.d.vp.load('lrg',tab)['score'][:,0]
    t=d.sky_values(tab)[:,[0,2]]
    by=tab.groupby('block').indices
    def region(key):
        ix=by[key]
        ix=ix[q[ix]!=0.]
        a=tab.iloc[ix]
        value=q[ix]
        coords=d.d.k.coords(a)
        lo,hi,gap,eta=d.g.BANDS['primary']
        e=d.g.subset(d.g.candidates(coords,hi),len(ix),lo,hi,gap)
        design,k=d.g.nuisance(a,value)
        w=d.g.optimize(e,value,design,eta,[k,design.shape[1]])
        group,_=d.px.patch(d.px.unit_position(a,key),7.5,0.)
        cov=np.cov(t[ix].T)
        return dict(block=key,map_cov=cov,**matrices(e,w,group))
    with ThreadPoolExecutor(max_workers=3) as pool:
        return d.d.stack(list(pool.map(region,z['block'])))


def prepare():
    z=d.collect()
    key=signature(Path(__file__),Path(d.g.__file__),Path(d.__file__),Path(d.px.__file__),
                  d.d.d.key('lrg'),z['block'],z['info'][:,0])
    u=cached(d.BASE/'noise.npz',key,lambda:build(z))
    np.testing.assert_array_equal(z['block'],u['block'])
    v=dict(zip(d.MOMENTS,z['info'][:,0].transpose(2,0,1)))
    for name,field in [('energy','site'),('independent_edges','edge')]:
        np.testing.assert_allclose(v[name],u[field].diagonal(axis1=1,axis2=2),atol=1.e-7,rtol=1.e-8)
    return u,v


def root(a):
    """Factor a small batch of positive semidefinite covariance matrices."""
    v,w=np.linalg.eigh(a)
    if v.min()<-1.e-9:
        raise ArithmeticError('covariance')
    return w*np.sqrt(np.maximum(v[:,None,:],0.))


def signals(tag,v):
    den=v['exposure']
    zero=den*0.
    if tag in ('independent','patch'):
        signal=zero
    elif tag=='slope':
        signal=.04*den
    elif tag=='sign':
        signal=.05*v['injected_sign']
    elif tag=='mix':
        signal=.025*den+.02*v['injected_sign']
    elif tag=='even':
        signal=-.5*v['injected_even']
    else:
        raise ValueError('scenario')
    return np.repeat(signal[:,:,None],2,axis=2).reshape(-1,4)


def covariance(u,fraction):
    site=u['site']
    graph=(1.-fraction)*site+fraction*u['patch']
    independent=(1.-fraction)*u['edge']+fraction*u['across']
    def cross(a):
        return np.einsum('bij,bkl->bikjl',a,u['map_cov']).reshape(len(a),4,4)
    return cross(graph),cross(site),cross(independent)


def experiment(tag,u,v,draws=DRAWS):
    rng=np.random.default_rng(SEED)
    fraction=0. if tag=='independent' else FRACTION
    cov,vertex,edge=covariance(u,fraction)
    d0=np.repeat(v['exposure'],2,axis=1)
    den=d0.sum(axis=0)
    signal=signals(tag,v)
    truth=signal.sum(axis=0)/den
    n=len(d0)
    actual=root(cov)
    def sd(a):
        return np.sqrt(np.diag(a.sum(axis=0)))/den
    theory=sd(cov)
    se_fixed={'correct':theory,'galaxy':sd(vertex),'edge':sd(edge)}
    records=[]
    for i in range(0,draws,256):
        z=rng.normal(size=(min(draws-i,256),n,4))
        data=np.einsum('bij,rbj->rbi',actual,z)+signal
        value=data.sum(axis=1)/den
        errors=(data-d0*value[:,None])/den
        se=np.sqrt(n/(n-1.))*np.linalg.norm(errors,axis=1)
        records.append((value,se))
    fit,err=[np.concatenate(s) for s in zip(*records)]
    results=[]
    for method,se in [('region',err),*se_fixed.items()]:
        p=student.sf(fit/se,n-1) if method=='region' else norm.sf(fit/se)
        ok=decisions(p)
        for i in range(4):
            power=ok[:,i].mean()
            results.append(dict(scenario=tag,error=method,draws=draws,method=d.METHODS[i//2],
               field=d.FIELDS[i%2],patch_fraction=fraction,truth=truth[i],
               exact_sd=theory[i],mean=fit[:,i].mean(),sd=fit[:,i].std(ddof=1),
               se=np.broadcast_to(se,fit.shape)[:,i].mean(),raw_p05=(p[:,i]<.05).mean(),
               rejection=power,mc=np.sqrt(power*(1.-power)/draws),any_rejection=ok.any(axis=1).mean()))
    return results


def run():
    u,v=prepare()
    t=pd.DataFrame([r for tag in SCENARIOS for r in experiment(tag,u,v)])
    if (abs(t.sd/t.exact_sd-1.)>.04).any() or (abs(t['mean']-t.truth)>5.*t.sd/np.sqrt(DRAWS)).any():
        raise ArithmeticError('injection failed')
    write_csv(d.OUT/'angular_pair_noise.csv',t)
    print(t[(t.field=='B')&((t.method=='radial')|(t.error=='region'))][
         ['scenario','error','method','truth','exact_sd','se','raw_p05','rejection','any_rejection']
         ].round(5).to_string(index=False))


if __name__=='__main__':
    run()
