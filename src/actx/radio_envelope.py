"""Z67b. Simultaneous intervals with a fixed mean across competing sky partitions."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_parent as p
from .compact import write_csv

d=p.d
LEVEL=.05/p.P
GRIDS=p.r.GRID[1:]
POWERS=[.5,.25,.75,1.]


def write(key,rows):
    write_csv(p.r.s.o.ROOT/'results'/('radio_envelope_'+key+'.csv'),pd.DataFrame(rows))


class OriginalMean:
    """Use within-parent residuals independent of the original total."""
    def __init__(self,parent,mass,power=.5):
        self.u=mass**power
        self.c=mass/self.u
        self.count=mass.sum()
        h=d.grouping(parent)
        self.group=h
        self.b=h/np.sqrt(h.sum(axis=1,keepdims=True))
        self.A=self.u@self.u
        self.B=np.sum((h@self.u)**2)
        # Orthogonalize within-parent residuals against model and statistic.
        z=np.column_stack([self.u,self.c])
        v,s,_=np.linalg.svd(self.within(z),full_matrices=False)
        self.w=v[:,s>1.e-10*np.linalg.norm(z)]
        self.df=len(self.u)-len(h)-self.w.shape[1]
        if self.df<1:
            raise ValueError('too few deviations')

    def within(self,x):
        return x-self.b.T@(self.b@x)

    def variance(self,total):
        z=self.within(total/self.u[:,None])
        z-=self.w@(self.w.T@z)
        return np.sum(z**2,axis=0)/self.df

    def scale(self,tau2,rho):
        return np.sqrt(tau2*(self.A+(rho/(1.-rho))*self.B))/self.count


def radius(parent,mass,total,power=.5,level=LEVEL):
    model=OriginalMean(parent,mass,power)
    fit=d.Coherence(parent,mass,total,power)
    rho=fit.inverse(.5*level)
    scale=model.variance(total)
    if power==.5:
        np.testing.assert_allclose(scale,fit.var,rtol=1.e-10)
    se=model.scale(scale,rho)
    q=t.isf(level/4.,model.df)
    return dict(df=model.df,parents=len(model.group),A=model.A,B=model.B,
                rho=rho,tau2=scale,width=q*se,zero=q*model.scale(scale,0.))


def evaluate(out,name,cut,dataset):
    cells,m,x=dataset
    total=p.dif(x)
    mean=total.sum(axis=0)/m.sum()
    meta=dict(sample=name,cut=cut,components=int(m.sum()),cells=len(m))
    tests=[]
    for power in POWERS:
        for scale in GRIDS:
            par=p.group(cells,scale)
            est=radius(par,m,total,power)
            w=est['width']
            spec=dict(grid=scale[0],offset=scale[1],power=power)
            tag='%d_%d_%s'%(*scale,power)
            tests.append((tag,w))
            out['main'].append(p.bounds(dict(**meta,**spec,model=tag),mean,mean-w,mean+w))
            if cut=='paired':
                out['grid'].extend(dict(**meta,**spec,model=tag,i=i,j=j,value=mean[k],
                     **{key:a if np.isscalar(a) else a[k] for key,a in est.items()})
                     for k,(i,j) in enumerate(zip(p.I,p.J,strict=True)))
    for case,n in [('grids',len(GRIDS)),('all',len(tests))]:
        labels,w=zip(*tests[:n],strict=True)
        lim=np.max(w,axis=0)
        wmax=np.array(labels)[np.argmax(w,axis=0)]
        out['main'].append(p.bounds(dict(**meta,model=case,grid=0,offset=0,power=-1),
                                               mean,mean-lim,mean+lim))
        out['pairs'].extend(dict(**meta,model=case,i=i,j=j,value=mu,lower=mu-k,
                      upper=mu+k,widest=worst) for i,j,mu,k,worst in zip(
                          p.I,p.J,mean,lim,wmax,strict=True))


def run():
    out={k:[] for k in ['main','grid','pairs']}
    for tag,cut,t in p.data():
        evaluate(out,tag,cut,t)
    for k,v in out.items():
        write(k,v)
    df=pd.DataFrame(out['main'])
    print(df[(df.cut=='paired')&df.model.isin(['18_0_0.5','grids','all'])][
          ['sample','model','depth','lo_depth','hi_depth','lo_distance']].to_string(index=False))


if __name__=='__main__':
    run()
