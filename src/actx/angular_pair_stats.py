"""Z23. Sky responses, graph sensitivity, naive errors and common-sign controls."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import angular_pair_data as d
from .cmass_moments import GEO,merge_blocks
from .inference import group_sum,holm
from .compact import write_csv

OUT=d.OUT
MODELS=['raw','radial','sign','radial_minus_raw','sign_minus_raw','sign_minus_radial']
HYPOTHESES=MODELS[1:3]


def estimate(x,u):
    if (x< -1.e-7).any() or not x.sum()>0.:
        raise ValueError('zero exposure')
    a=u.sum(axis=0)/x.sum()
    influence=(u-x[:,None]*a)/x.sum()
    np.testing.assert_allclose(influence.sum(axis=0),0.,atol=1.e-10)
    return a,influence


def combined(z,j):
    if d.CASES[j]=='strict':
        ref=d.d.d.load('lrg')
        np.testing.assert_array_equal(ref['block'],z['block'])
        obs=ref['sums'][1,:,1,:,:2]
        raw=np.concatenate([obs,obs[:,0:1]-obs[:,1:2]],axis=1).reshape(len(obs),-1)
        norm=ref['gram'][1,:,1,1]
    else:
        raw=z['original']
        norm=z['norm']
    pieces=[estimate(norm,raw)]
    for i in range(2):
        pieces.append(estimate(z['info'][:,j,i,d.MOMENTS.index('exposure')],z['total'][:,j,i]))
    w=np.array([[1.,0.,0.],[0.,1.,0.],[0.,0.,1.],[-1.,1.,0.],[-1.,0.,1.],[0.,-1.,1.]])
    a=np.einsum('ij,jf->if',w,np.stack([x for x,g in pieces]))
    x=np.einsum('ij,rjf->rif',w,np.stack([g for x,g in pieces],axis=1))
    return a,x


def optimistic(errors,fit,den):
    """Pseudo-independent row variance. The assumed independence is generally false."""
    first,mid,last=errors.transpose(1,0,2)
    v=first-2.*fit*mid+fit*fit*last
    if (v< -1.e-6).any():
        raise ArithmeticError('independent variance')
    return np.sqrt(np.maximum(0.,v))/den


def describe(z,j,i,tables):
    tag=d.CASES[j]
    model=d.METHODS[i]
    meta=dict(case=tag,method=model)
    q=z['info'][:,j,i]
    u=dict(zip(d.MOMENTS,q.sum(axis=0)))
    per=dict(zip(d.MOMENTS,q.T))
    n=u['n']
    den=u['exposure']
    ok=per['exposure']>1.e-9
    eff=den**2/u['energy']
    angular=u['angular']/den
    l2=np.sqrt(u['edge_cost']*u['angular_weight'])/den
    if angular>l2+1.e-9:
        raise ArithmeticError('angular bound')
    lo,hi,gap,eta=d.g.BANDS['primary' if tag=='strict' else tag]
    np.testing.assert_allclose(den,u['edge_cost']+eta*u['energy'],atol=1.e-6,rtol=1.e-8)
    np.testing.assert_allclose(u['injected_linear'],den,atol=1.e-6,rtol=1.e-8)
    if model=='sign' and abs(u['injected_sign']/den)>1.e-8:
        raise ArithmeticError('sign response')
    tables['support'].append(dict(**meta,lo=lo,hi=hi,gap=gap,eta=eta,n=int(n),
         sites=int(u['sites']),pairs=int(u['pairs']),regions=ok.sum(),isolated=(n-u['sites'])/n,
         degree=2*u['pairs']/u['sites'],largest_degree=int(per['max_degree'].max()),
         mean_theta=u['mean_theta']/u['pairs'],mean_gap=u['mean_gap']/u['pairs'],
         cos=u['pair_product']/u['pair_power'],exposure=den,rank=u['rank'],
         effective=eff,share=eff/n,peak=per['exposure'].max()/den,
         absolute_edge=u['edge_l1']/den,absolute_galaxy=u['galaxy_l1']/den,
         max_absolute=per['largest'].max()/den,kish=u['energy']**2/u['fourth'],
         angular=angular,angular_upper=l2,square_angle=u['angular_quadratic']/den,
         edge_noise_ratio=np.sqrt(u['independent_edges']/u['energy'])))
    for key in ['linear','sign','abs','z','degree','even']:
        value=per['injected_'+key]
        fit=value.sum()/den
        influence=(value-fit*per['exposure'])/den
        se=np.linalg.norm(influence)*np.sqrt(ok.sum()/(ok.sum()-1))
        tables['injections'].append(dict(**meta,variable=key,gain=fit,se=se))
    if tag=='primary':
        for k,b in enumerate(z['block']):
            row=dict(**meta,block=b)
            row.update({field:v[k] for field,v in per.items()})
            for f,field in enumerate(['B','T']):
                row['score_'+field]=z['total'][k,j,i,2*f]
            tables['regions'].append(row)
    modes=z['wave'][:,j,i].sum(axis=0)/den
    response=np.linalg.norm(modes,axis=-1)
    rms=np.sqrt(np.mean(response**2,axis=-1))
    for k,wave in enumerate(d.px.WAVE):
        row=dict(**meta,wavelength=wave,rms=rms[k],peak=np.sqrt(2.)*response[k].max(),
                 mean_power=rms[k]**2,direction_mc=(response[k]**2).std(ddof=1)/np.sqrt(d.px.DIRECTIONS))
        tables['wave'].append(row)
    return den,angular


def primary_sign(y,observed,draws,seed):
    rng=np.random.default_rng(seed)
    up=np.zeros_like(observed,dtype=int)
    two=np.zeros_like(up)
    # Shared regional signs on paired centered influences with finite-area scaling.
    a=y.reshape(len(y),-1)*np.sqrt(len(y)/(len(y)-1))
    for first in range(0,draws,1024):
        signs=2.*rng.integers(0,2,(min(draws-first,1024),len(y)))-1.
        sim=(signs@a).reshape(len(signs),*observed.shape)
        up+=np.sum(sim>=observed,axis=0)
        two+=np.sum(abs(sim)>=abs(observed),axis=0)
    return (1.+up)/(draws+1.),(1.+two)/(draws+1.)


def evaluate(z,j,tables):
    name=d.CASES[j]
    value,influence=combined(z,j)
    faux={}
    for i in range(2):
        den,theta=describe(z,j,i,tables)
        approx=optimistic(z['errors'][:,j,i].sum(axis=0),value[i+1],den)
        faux[i+1]=approx,theta
    for width,off in (GEO if name=='primary' else [GEO[0],(18.,0.)]):
        h=merge_blocks(z['block'],width,off)
        y=group_sum(influence,h)
        m=len(y)
        se=np.linalg.norm(y,axis=0)*np.sqrt(m/(m-1.))
        if (se<=0.).any() or not np.isfinite(se).all():
            raise ArithmeticError('paired variance')
        t=value/se
        p=student.sf(t,m-1)
        p2=2.*student.sf(abs(t),m-1)
        if name=='primary':
            sp,sp2=primary_sign(y[:,:,[0,2]],value[:,[0,2]],65535 if width==6 else 16383,973302)
        for i,method in enumerate(MODELS):
            for f,field in enumerate(d.FIELDS):
                for k,rad in enumerate(d.RADII):
                    if width!=6 and (k>0 or f>1):
                        continue
                    a=2*f+k
                    row=dict(case=name,method=method,field=field,radius=rad,width=width,offset=off,
                         regions=m,value=value[i,a],se=se[i,a],t=t[i,a],upper=p[i,a],p=p2[i,a])
                    if name=='primary' and f<2 and k==0:
                        row.update(sign_upper=sp[i,f],sign=sp2[i,f])
                    if i in faux and width==6.:
                        alt,angular=faux[i]
                        row.update(galaxy_se=alt[0,a],edge_se=alt[1,a],
                                   angular_floor=abs(value[i,a])/angular)
                    tables['estimates'].append(row)


def adjust(t):
    ok=(t.radius==1.5)&t.field.isin(['B','T'])&t.method.isin(HYPOTHESES)
    for _,g in t[ok].groupby(['case','width','offset']):
        if len(g)!=4:
            raise ValueError('tests')
        t.loc[g.index,'diagnostic']=holm(g.upper.values)
        if g.case.iloc[0]=='primary':
            t.loc[g.index,'adjusted']=holm(g.upper.values)
            t.loc[g.index,'sign_adjusted']=holm(g.sign_upper.values)


def run():
    z=d.collect()
    tables={k:[] for k in ['estimates','regions','support','injections','wave']}
    for j in range(len(d.CASES)):
        evaluate(z,j,tables)
    t=pd.DataFrame(tables['estimates'])
    adjust(t)
    ref=pd.read_csv(OUT/'velocity_shape_profiles.csv')
    prev=ref[(ref.tag=='lrg')&(ref.part=='all')&(ref.proxy=='primary')&(ref.radius<=2.1)].copy()
    prev.field=prev.field.replace({'difference':'B_minus_T'})
    now=t[(t.case=='primary')&(t.method=='raw')&(t.width==6)]
    both=now.merge(prev,on=['field','radius'],suffixes=('','_old'),validate='one_to_one')
    if len(both)!=6:
        raise ValueError('old fits')
    for key in ['value','se']:
        np.testing.assert_allclose(both[key],both[key+'_old'],atol=1.e-11,rtol=1.e-9)
    tables['estimates']=t
    for key,rows in tables.items():
        write_csv(OUT/f'angular_pair_{key}.csv',pd.DataFrame(rows))
    print(t[(t.case=='primary')&(t.width==6)&t.field.isin(['B','T'])&(t.radius==1.5)][
        ['method','field','value','se','edge_se','galaxy_se','t','p','adjusted','sign_adjusted']
        ].round(6).to_string(index=False))
    a=pd.DataFrame(tables['support'])
    print(a[['case','method','sites','pairs','effective','share','angular','edge_noise_ratio']].round(4).to_string(index=False))


if __name__=='__main__':
    run()
