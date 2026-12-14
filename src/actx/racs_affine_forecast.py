"""Z116. Compare forecasts fitted inside the new radio selection."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from . import racs_affine as z,racs_peak_bands as b

a=z.a
TERMS=dict(peak=dict(TT=1.,PP=-1.),color=dict(TT=1.,K=-1.),
           excess=dict(PP=1.,high=-1.),diff=dict(PP=1.,K=-1.),
           low=dict(PP=1.,width=-1.),mid=dict(PP=1.,second=-1.),
           free=dict(PP=1.,both=-1.),free_low=dict(second=1.,both=-1.),
           low_first=dict(TT=1.,PT=-1.))


def designs(v,linear=False):
    t,p,m,q=v.t1.values,v.p1.values,v.mid_flux.values,v.mid_peak.values
    at,ap,k,h=b.a.measurements(t,m,p,q)
    low=np.log(t/p)
    mid=np.log(m/q)
    def base(x,c):
        if linear:
            return np.column_stack([np.ones(len(x)),np.log(x/50.),c+.7])
        return b.a.base(x,c)
    def add(val,mat):
        return val[:,None]/.05 if linear else b.a.addition(val,mat)
    tt=base(t,at)
    pp=base(p,ap)
    r=add(low,pp)
    s=add(mid,pp)
    high=p*np.exp(-.5*low)
    return dict(TT=tt,PP=pp,K=np.c_[tt,add(k,tt)],
             high=base(high,np.log(q/high)/b.a.L),width=np.c_[pp,r],second=np.c_[pp,s],
             both=np.c_[pp,r,s],PT=base(p,np.log(m/p)/b.a.L))


def analyze(w,tag,case):
    mask=w.found
    if case=='component':
        mask=w.back&(w.sep<=10.)
    v=w[mask].copy()
    y=(v.off>0.).values if case=='offset' else v.act.values
    out=b.analyze(v,y.astype(float),dict(area=tag,case=case),designs(v,case=='linear'),TERMS)
    print(tag,case,'n',len(v),'events',y.sum(),{r['term']:round(r['value'],4)
          for r in out['main'] if r['score']=='log'},flush=True)
    return out


def run():
    w,*_=a.collect()
    tasks=[(tag,case) for case in ['main','linear','component','offset'] for tag in z.PRIMARY]
    with ThreadPoolExecutor(max_workers=2) as pool:
        out=list(pool.map(lambda arg:analyze(w[w[arg[0]]],*arg),tasks))
    b.save('affine_cv',out)


if __name__=='__main__':
    run()
