"""Z10. Loss averaged over thinning, explicit split validation and rank diagnostics."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import thin_sample as ts, cmass_moments as cm
from .compact import write_csv
from .inference import holm
from .ratios import fieller

OUT=ts.OUT
BASIS={'full':np.eye(4),'outer':np.eye(4)[:,1:],'disk':np.array([[1.,1.,0.,0.]]).T}
PATH={'all':1.,'three_quarters':.75,'half':.5,'quarter':.25,'eighth':.125}


def transform(t,field,x):
    a=t['scatter']
    v=a[:,:4,[4,5+field]]
    # Preserve order of mark and convergence columns for the scalar basis, too.
    if v.shape!=(len(a),4,2):
        raise ValueError('bad columns')
    return (x.T@a[:,:4,:4]@x,x.T@t['self_term']@x,x.T@v,x.T@t['naive']@x)


def relative(g,d):
    """Eigenvalues after whitening the full observed covariance."""
    l=np.linalg.cholesky(g)
    u=np.linalg.inv(l)
    return np.linalg.eigvalsh(u@d@u.swapaxes(-1,-2))


def condition(g,d):
    a,b=g.sum(axis=0),d.sum(axis=0)
    if np.linalg.cond(a)>1.e5 or np.linalg.eigvalsh(a-g).min()<=0.:
        raise ValueError('singular templates')
    full=relative(a,b)
    leave=relative(a-g,b-d)
    return dict(min_self=full.min(),max_self=full.max(),min_distinct=1.-full.max(),
                delete_min_distinct=1.-leave.max(),eligible=bool(max(full.max(),leave.max())<.95))


def dot(u,v):
    return np.sum(u*v,axis=-1)


def path(n,g,d,c,naive,limit=False):
    u=c[...,0]
    v=c[...,1]
    solve=lambda h:np.linalg.solve(h,c)
    fitted=solve(g)
    b=fitted[...,0]
    w=fitted[...,1]
    scale=dot(u,b)
    r={}
    for name,p in PATH.items():
        angle=solve(g+(1./p-1.)*d)[...,0]
        r[name]=dot(angle,v)/n
    r['linear_difference']=2.*r['half']-r['all']
    r['loss']=r['all']-r['half']
    r['slope']=dot(w,(d@b[...,None])[...,0])/n
    r['self_along_mark']=dot(b,(d@b[...,None])[...,0])/scale
    r['naive_along_mark']=dot(b,(naive@b[...,None])[...,0])/scale
    r['group_correction']=r['naive_along_mark']-r['self_along_mark']
    if limit:
        r['extrapolation']=dot(solve(g-d)[...,0],v)/n
    return r


def estimate(block,n,g,d,c,naive,limit):
    q=[n,g,d,c,naive]
    t=[v.sum(axis=0,keepdims=True) for v in q]
    stack=lambda z:np.column_stack(list(z.values()))
    result=path(*t,limit)
    h=stack(path(*[v+1j*1.e-20*u for v,u in zip(t,q)],limit)).imag/1.e-20
    j=stack(path(*[v-u for v,u in zip(t,q)],limit))
    np.testing.assert_allclose(h.sum(axis=0),0.,atol=1.e-9)
    ok=np.ones(len(block),bool)
    return cm.Estimate(block,ok,ok,list(result),stack(result)[0],h,j)


def draws(t,field,x,g,d,c):
    """One sign per CMASS row across all arms and positions, complemented for pairing."""
    n=t['n'].sum()
    a,b,h=g.sum(axis=0),d.sum(axis=0),c.sum(axis=0)
    signed=x.T@t['signed'].sum(axis=0)@x
    mix=t['mix'].sum(axis=0)
    z=x.T@mix[:,:,:4]@x
    rotation=z+z.swapaxes(-1,-2)
    joint=x.T@mix[:,:,[4,5+field]]
    cal=np.linalg.solve(a+b,h)[:,0]
    target=dot(cal,h[:,1])/n
    arms=[]
    for sign in [1,-1]:
        mat=a+signed+sign*rotation
        y=h+sign*joint
        beta=np.linalg.solve(mat,y)
        arms.append(dot(beta[:,:,0],y[:,:,1])/n)
    fitted=np.mean(arms,axis=0)
    # Matrix checks are conditional on the fixed observed sky.
    return dict(value=fitted,plus=arms[0],minus=arms[1],target=target,
                gram=a+signed,cross=a-signed,expected=a+b,expected_cross=a-b)


def group_draws(r):
    x=r['value']
    draws=len(x)
    error=x.std(ddof=1)/np.sqrt(draws)
    scale=np.diag(r['expected'])
    den=np.sqrt(scale[:,None]*scale[None,:])
    matrix=r['gram'].mean(axis=0)-r['expected']
    np.testing.assert_allclose(r['cross'].mean(axis=0)-r['expected_cross'],-matrix,
                               atol=1.e-8,rtol=1.e-10)
    rms=r['gram'].std(axis=0,ddof=1)/np.sqrt(draws)
    return dict(draws=draws,nominal=r['target'],refitted=x.mean(),mcse=error,
                z=(x.mean()-r['target'])/error,sd_half=np.std(np.r_[r['plus'],r['minus']],ddof=1),
                gram_relative=np.max(abs(matrix)/den),gram_zmax=np.max(np.abs(matrix)/rms))


def ratio(e,first,second):
    subset=e.subset([first,second])
    cov,regions,df=cm.covariance(subset)
    a,b=subset.value
    kind,x,y=fieller(a,b,cov,df+1)
    return dict(numerator=first,denominator=second,regions=regions,ratio=a/b,kind=kind,lo=x,hi=y)


def analyze(inputs):
    values,rank,simulation,individual,ratios=[],[],[],[],[]
    for (foot,tag),t in inputs.items():
        for basis,x in BASIS.items():
            names=ts.CHANNELS[foot]
            for j,k in enumerate(names):
                field=k.lower()
                g,d,c,v=transform(t,j,x)
                check=condition(g,d)
                meta=dict(footprint=foot,tag=tag,basis=basis,n=t['n'].sum(),field=field)
                e=estimate(t['block'],t['n'],g,d,c,v,check['eligible'])
                if not j:
                    rank.append(dict(**meta,**check))
                for row in cm.describe(e,meta,geo=not j and basis=='full'):
                    if row['width']==6 or row['quantity'] in ['linear_difference','half','extrapolation']:
                        values.append(row)
                s=draws(t,j,x,g,d,c)
                np.testing.assert_allclose(s['target'],e.value[e.names.index('half')],atol=1.e-13)
                simulation.append(dict(**meta,**group_draws(s)))
                if basis=='full':
                    individual.append(pd.DataFrame(dict(plus=s['plus'],minus=s['minus'],
                                     pair=s['value'],draw=np.arange(len(s['value'])))).assign(**meta))
                for name in ['half','extrapolation']:
                    if name in e.names:
                        ratios.append(dict(**meta,**ratio(e,name,'all')))
    r=pd.DataFrame(values)
    ok=((r.width==6)&(r['basis']=='full')&(r.quantity=='linear_difference')&
        (r.field=='mv_low')&(r.tag!='lrg_overlap'))
    if ok.sum()!=4 or not np.isfinite(r.t[ok]).all():
        raise ValueError('thinning family')
    r.loc[ok,'holm']=holm(r.p[ok].values)
    orig=pd.read_csv(OUT/'cmass_sky_positions.csv')
    orig=orig[(orig.optical=='center')&(orig.lensing=='center')&(orig.width==6)&(orig.variant=='main')]
    y=r[(r.width==6)&(r.basis=='full')&(r.quantity=='all')]
    u=orig.merge(y,on=['footprint','tag','field'],validate='one_to_one')
    if len(u)!=len(y):
        raise ValueError('incomplete direct match')
    for k in ('n','value','se'):
        np.testing.assert_allclose(u[k+'_x'],u[k+'_y'],atol=5.e-10)
    return r,pd.DataFrame(rank),pd.DataFrame(simulation),pd.concat(individual,ignore_index=True),pd.DataFrame(ratios)


def main():
    tables=analyze(ts.run())
    for k,d in zip(('path','rank','check','draws','ratios'),tables):
        write_csv(OUT/('thinning_'+k+'.csv'),d)
    v,r,s,_,q=tables
    print(r[['footprint','tag','basis','min_distinct','delete_min_distinct','eligible']].to_string(index=False))
    print(v[v.holm.notna()][['footprint','tag','value','se','t','holm']].to_string(index=False))
    print(v.query("width==6 and basis=='full' and field=='mv_low'").pivot(
        index=['footprint','tag'],columns='quantity',values='value').round(7).to_string())
    print(s.query("basis=='full' and field=='mv_low'").to_string(index=False))


if __name__=='__main__':
    main()
