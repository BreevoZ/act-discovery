"""Cross-survey width diagnostics and two latent-cause counterexamples."""
from math import comb
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import width_union as u,companion
from .inference import holm
from .compact import write_csv

cm,OUT=u.cm,u.OUT


def family(place,variant,level,field):
    if place=='act' and variant=='main':
        if level in ('original','projected') and field=='B_close':
            return 'extra'
        if level=='close' and field in ('y4','act'):
            return 'residual'
    return 'explore'


def report(results):
    totals,rows,cells,geo,pairs=[],[],[],[],[]
    for (tag,place,variant,level),(e,n,sign,meta) in results.items():
        keys=dict(tag=tag,place=place,variant=variant,level=level)
        totals.append(dict(**keys,regions=len(n),**meta))
        for row in cm.describe(e,keys):
            name=row['quantity']
            i=e.names.index(name)
            row.update(family=family(place,variant,level,name),sign_p=sign[i])
            rows.append(row)
            if variant=='main' and name in ('B_close','B_wing','act','y4'):
                geo.extend(cm.describe(e.subset([name]),keys,True))
                for j,b in enumerate(e.block):
                    cells.append(dict(**keys,field=name,block=b,n=int(n[j]),
                                  influence=e.score[j,i],deleted=e.deleted[j,i]))
        if level in ('close','both','projected') and place=='act':
            base=results[tag,place,variant,'original'][0]
            for name in ['act','act_best','y4','cib4','temp']:
                r=companion.diff(e.subset([name]),base.subset([name]))
                pairs.extend(cm.describe(r,dict(**keys,field=name)))
    a=pd.DataFrame(rows)
    for k in ['extra','residual']:
        j=a.family==k
        if j.sum()!=4 or not np.isfinite(a.loc[j,'p']).all():
            raise ValueError('primary comparisons')
        p=student.sf(a.loc[j,'t'],a.loc[j,'df'])
        a.loc[j,'positive_p']=p
        a.loc[j,'adjusted']=holm(p)
    for name,v in [('counts',totals),('values',a),('differences',pairs),('geography',geo),('regions',cells)]:
        write_csv(OUT/f'width_union_{name}.csv',pd.DataFrame(v))
    print(a.loc[a.adjusted.notna(),['tag','level','quantity','value','se','t','adjusted',
                                 'sign_p','jack_se']].to_string(index=False))


def target(p0,p1,adjust):
    """Exact limiting partial slope of H on F at fixed k_A=1. H and F are binary."""
    counts=[np.zeros((2,2)) for _ in range(4)]
    for h,prior,pf,pb in [(0,.65,.16,p0),(1,.35,.34,p1)]:
        for f in (0,1):
            for j in range(4):
                counts[j if adjust else 0][h,f]+=(
                   prior*(pf if f else 1.-pf)*comb(3,j)*pb**j*(1.-pb)**(3-j))
    num=den=0.
    for g in counts:
        if g.sum()>0:
            num+=(g[0,0]*g[1,1]-g[0,1]*g[1,0])/g.sum()
            den+=g[:,1].sum()*g[:,0].sum()/g.sum()
    return num/den


def slope(f,y,k=None):
    """For multiple realizations of the unit-noise binary mixture."""
    n=f.shape[-1]
    numer=(f*y).sum(axis=1,dtype=float)
    denom=f.sum(axis=1,dtype=float)
    for m in [np.ones_like(f,bool)] if k is None else [k==j for j in range(4)]:
        freq=np.maximum(m.sum(axis=1),1)
        a=(f*m).sum(axis=1)/freq
        numer-=a*(y*m).sum(axis=1)
        denom-=a**2*freq
    return numer/denom


def shared_target():
    """Condition on the velocity of the central object and integrate over it."""
    from scipy.integrate import quad
    from scipy.special import ndtr
    def p(v,r):
        return ndtr(v+r/600.)-ndtr(v-r/600.)
    def mean(kind):
        def integral(both):
            def joint(v):
                total=p(v,1500.)
                core=p(v,750.)
                wing=total-core
                return (wing if kind else core)*(wing if both else total)*np.exp(-.5*v*v)
            return quad(joint,-10,10,epsabs=1.e-13,epsrel=1.e-12)[0]
        return integral(True)/integral(False)
    return mean(True)-mean(False)


def simulation(draws=1024,n=4096,seed=51789):
    rng=np.random.default_rng(seed)
    values={}
    shared=shared_target()
    truth={}
    for start in range(0,draws,64):
        shape=(min(64,draws-start),n)
        h=rng.random(shape)<.35
        f=rng.random(shape)<np.where(h,.34,.16)
        y=h+rng.normal(size=shape)
        for role,p0,p1 in [('unadjusted',.12,.52),('uninformative',.25,.25),
                            ('noisy',.12,.52),('exact',0.,1.)]:
            k=rng.binomial(3,np.where(h,p1,p0)) if role!='unadjusted' else None
            truth[role]=target(p0,p1,k is not None)
            values.setdefault(role,[]).extend(slope(f,y,k))
        # Identical dispersions in every halo. Only the central velocity is shared.
        center,alternate,a,b=600.*rng.normal(size=(4,*shape))
        da=np.abs(a-center)
        for role,db in [('shared',np.abs(b-center)),('independent',np.abs(b-alternate))]:
            good=(da<1500.)&(db<1500.)
            wing=(da>=750.)
            high=good&wing
            low=good&~wing
            w=(db>=750.)
            v=(high&w).sum(axis=1)/high.sum(axis=1)-(low&w).sum(axis=1)/low.sum(axis=1)
            values.setdefault(role,[]).extend(v)
            truth[role]=0. if role=='independent' else shared
    result=[]
    for role,v in values.items():
        if not np.isfinite(v).all():
            raise ValueError('simulation support')
        result.append(dict(model=role,draws=draws,n=n,seed=seed,population=truth[role],
             average=np.mean(v),mcse=np.std(v,ddof=1)/np.sqrt(draws),sd=np.std(v,ddof=1)))
    return pd.DataFrame(result)


if __name__=='__main__':
    report(u.run())
    t=simulation()
    print(t.to_string(index=False))
    write_csv(OUT/'width_union_simulation.csv',t)
