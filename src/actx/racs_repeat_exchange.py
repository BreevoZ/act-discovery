"""Z109. Exchange counterpart directions within disjoint pairs and perturb the reported PA."""
import numpy as np
import pandas as pd
from . import racs_repeat_axes as r

a=r.a
SEED=4102683
REPS=16383


def pairing(p,ok,n):
    """Greedy nearest-first using only positions and selection attributes."""
    use=np.flatnonzero(ok)
    order=use[np.lexsort((p.j[use],p.i[use],p.sep[use]))]
    used=np.zeros(n,bool)
    selected=[]
    for k in order:
        i,j=p.i[k],p.j[k]
        if not used[i] and not used[j]:
            used[i]=used[j]=True
            selected.append(k)
    q=p.subset(np.asarray(selected,dtype=int))
    if 2*len(selected)!=np.unique(np.r_[q.i,q.j]).size:
        raise ValueError('reused pair')
    return q


def exchange(x,y,p):
    f=p.frame()
    alt=y.copy()
    alt[p.i]=f*y[p.j]
    alt[p.j]=f.conj()*y[p.i]
    s,n,v=r.differences(p,x,y)
    c,d,t=r.differences(p,x,alt)
    np.testing.assert_allclose(c,n,atol=1.e-12)
    np.testing.assert_allclose(d,s,atol=1.e-12)
    np.testing.assert_allclose(t,-v,atol=1.e-12)
    return s,n,v


def flips(v,rng,reps=REPS):
    obs=np.empty((reps,v.shape[1]))
    for i in range(0,reps,128):
        z=obs[i:i+128]
        signs=2.*rng.integers(2,size=(len(z),len(v)),dtype=np.int8)-1.
        z[:]=signs@v/len(v)
    return obs


def stress(w,p,meta,out,rng):
    i,j=p.i,p.j
    x,y=a.unit(w.e1.values),a.unit(w.e2.values)
    same=r.select(w,p,'same_group')
    gap=abs(np.log(w.F.values[i]/w.F.values[j]))
    close=gap<.25
    for name,sel in [('main',r.select(w,p,'base')),('same',same),('matched',same&close),
                     ('tight',same&close&(p.sep<1.))]:
        q=pairing(p,sel,len(w))
        if len(q.i)<3:
            raise ValueError('unsupported exchange')
        s,n,d=exchange(x,y,q)
        _,_,e=exchange(w.e1.values,w.e2.values,q)
        v=np.column_stack((d.real,d.imag,e.real))
        h=flips(v,rng)
        for k,term in enumerate(['excess','imag','weighted']):
            obs=v[:,k].mean()
            data=h[:,k]
            exceed=(abs(data)>=abs(obs)-1.e-14).sum()
            rec=dict(**meta,mode=name,term=term,seed=SEED,pairs=len(v),reps=REPS,
                  distance=np.median(q.sep),max_sep=q.sep.max(),same=s.real.mean(),near=n.real.mean(),
                  value=obs,low=np.quantile(data,.025),high=np.quantile(data,.975),
                  sd=data.std(ddof=1),expected=np.linalg.norm(v[:,k])/len(v),
                  exceed=exceed,rank=(1+exceed)/(REPS+1))
            if not .95<rec['sd']/rec['expected']<1.05:
                raise ArithmeticError('exchange variance')
            out.append(rec)


def angles(w,p,meta,out):
    """Perturb all measured PAs before beam removal, keeping sky and groups fixed."""
    x=a.unit(w.e1.values)
    y=w.raw2.values
    b=w.beam.values
    g=r.select(w,p,'base')
    q=p.subset(g)
    for delta in [-1.,-.5,0.,.5,1.]:
        shifted=y*np.exp(2.j*np.deg2rad(delta))-b
        z=a.unit(shifted)
        s,n,v=r.differences(q,x,z)
        alpha=abs(np.angle(z*a.unit(w.e2.values).conj()))*90./np.pi
        out.append(dict(**meta,delta=delta,n=len(w),integer1=(w.pa%1==0).sum(),
             integer2=(w.pa2%1==0).sum(),zero=(w.pa2==0.).sum(),max_pa=w.pa2.max(),
             median_change=np.median(alpha),q95_change=np.quantile(alpha,.95),
             same=s.real.mean(),near=n.real.mean(),value=v.real.mean(),imag=v.imag.mean()))


def run():
    w=a.collect()
    rng=np.random.default_rng(SEED)
    results=[]
    tests=[]
    for meta,g in a.strata(w):
        if meta['structure']!='both':
            continue
        v=w[g].reset_index(drop=True)
        p=a.t.d.pairs(v,.05,2.)
        stress(v,p,meta,results,rng)
        angles(v,p,meta,tests)
    a.write('exchange',results)
    a.write('angles',tests)
    tab=pd.DataFrame(results)
    print(tab[tab.term=='excess'][['flag','band','mode','pairs','distance','value','low','high','exceed']].
          round(4).to_string(index=False))


if __name__=='__main__':
    run()
