"""Z67b. Calibrate the fixed-statistic envelope without thousands of root fits per sky."""
import numpy as np
from scipy.stats import f,t
from . import radio_envelope as e,radio_parent_calibration as c

p,b=e.p,c.b
AMPLITUDE=[0.,1.,2.]
MODELS=c.MODELS+[('large',.4,(36,0),.5)]
R=2048


def energy(x):
    """Sums of squares of every difference from the ten nonzero coordinates."""
    cov=x.transpose(0,2,1)@x
    y=np.pad(cov,((0,0),(1,0),(1,0)))
    i,j=p.I,p.J
    return y[:,i,i]+y[:,j,j]-2.*y[:,i,j]


def contrast(x):
    q=np.pad(x,((0,0),(1,0)))
    return p.dif(q)


class Threshold:
    """Reject zero only when the required shared variance exceeds its upper limit."""
    def __init__(self,parent,mass,power,level=e.LEVEL):
        a=self.a=e.OriginalMean(parent,mass,power)
        self.k=a.group.sum(axis=1)
        self.bd=a.b@a.c
        self.df=len(self.k)-1
        d=a.within(a.c)
        self.df0=len(parent)-len(self.k)
        self.cc=np.zeros_like(d)
        if np.linalg.norm(d)>1.e-10*np.linalg.norm(a.c):
            self.df0-=1
            self.cc=d/np.linalg.norm(d)
        self.flim=f.ppf(level*.5,self.df,self.df0)
        self.crit=t.isf(level*.25,a.df)

    def check(self,total,obs,prior):
        """total = realizations × cells × coordinates (relative to first annulus)."""
        a=self.a
        x=total/a.u[None,:,None]
        by=a.b@x
        sw=energy(x)-energy(by)
        if a.w.shape[1]:
            tau=(sw-energy(a.w.T@x))/a.df
        else:
            tau=sw/a.df
        var=(sw-contrast(self.cc@x)**2)/self.df0
        if np.min(var)<=0. or np.min(tau)<=0.:
            raise ArithmeticError('variance')
        req=((obs*a.count/self.crit)**2/tau[None,:,:]-a.A)/a.B
        out=prior&(req>0.)
        d,u,h=np.nonzero(out)
        if len(h):
            v=np.pad(by,((0,0),(0,0),(1,0))).transpose(0,2,1)
            y=v[u,p.J[h]]-v[u,p.I[h]]
            w=1./(1.+req[d,u,h,None]*self.k)
            slope=((y*w)@self.bd)/(w@(self.bd**2))
            rss=(w*(y-slope[:,None]*self.bd)**2).sum(axis=1)
            out[d,u,h]=rss/(self.df*var[u,h])<self.flim
        return out


def compatible(model,scope):
    tag,rho,scale,power=model
    if tag=='skew' or scale not in e.GRIDS:
        return False
    return (scope=='all' or (power==.5 and (scope=='grids' or scale==p.SCALE or rho==0.)))


def methods(k,m):
    ordered=[p.SCALE]+[g for g in e.GRIDS if g!=p.SCALE]
    for power in e.POWERS:
        for scale in ordered:
            yield Threshold(p.group(k,scale),m,power)


def evaluate(total,m,units):
    obs=contrast(total.sum(axis=1)/m.sum())[None,:,:]+(
        np.asarray(AMPLITUDE)[:,None,None]*c.SIGNAL[None,None,:])
    flag=np.ones_like(obs,bool)
    for number,obj in enumerate(units,1):
        if flag.any():
            flag=obj.check(total,obs,flag)
        if number in [1,6,24]:
            label={1:'fixed',6:'grids',24:'all'}[number]
            yield label,np.stack([b.errors(ok&(value>0.),ok&(value<0.),11)
                               for ok,value in zip(flag,obs,strict=True)],axis=1)


def run():
    rows=[]
    for tag,cut,(k,m,x) in p.data():
        if cut!='paired':
            continue
        v=b.residual(m,x)/np.sqrt(m[:,None])
        metric=np.linalg.cholesky(v.T@v/len(m))
        units=list(methods(k,m))
        for j,model in enumerate(MODELS):
            name,rho,scale,power=model
            rng=np.random.default_rng(892105+len(m)+j*451)
            group=np.unique(p.group(k,scale),return_inverse=True)[1]
            out={key:[] for key in ['fixed','grids','all']}
            for start in range(0,R,64):
                n=min(64,R-start)
                total=c.draws(rng,n,m,metric,group,name,rho,power)*np.sqrt(m)[None,:,None]
                for key,a in evaluate(total,m,units):
                    out[key].append(a)
            for key,data in out.items():
                t=np.concatenate(data)
                for l,a in enumerate(AMPLITUDE):
                    rows.append(dict(**c.record(tag,name,key,a,t[:,l]),included=compatible(model,key)))
            print(tag,name,rows[-9]['any_n'],rows[-6]['any_n'],rows[-4]['trough_n'],flush=True)
    e.write('sim',rows)


if __name__=='__main__':
    run()
