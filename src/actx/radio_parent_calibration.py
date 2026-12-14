"""Z67. Flat profile and trough injections on the measured sky exposure patterns."""
import numpy as np
from scipy.stats import t
from . import radio_parent as p,radio_shape_calibration as b

d=p.d
MODELS=[('independent',0.,(18,0),.5),('shared15',.15,(18,0),.5),
        ('shared40',.40,(18,0),.5),('shared90',.90,(18,0),.5),
        ('shift',.4,(18,9),.5),('wide',.4,(24,12),.5),
        ('weak',.15,(18,0),.25),('strong',.15,(18,0),.75),
        ('skew',.15,(18,0),.5)]
TRIALS=4096
# A smooth deficit peaking at 1.25 arcmin. Set the maximum drop from the two flanks to unity.
TEMPLATE=-np.exp(-.5*((np.arange(11)*.5+.25-1.25)/.44)**2)
TEMPLATE/=TEMPLATE[0]-TEMPLATE[2]
SIGNAL=TEMPLATE[p.J]-TEMPLATE[p.I]


def draws(rng,n,m,metric,group,model,rho,power):
    def generate(k):
        z=rng.normal(size=(n,k,10))
        if model=='skew':
            z=(np.exp(z-.5)-1.)/np.sqrt(np.e-1.)
        return z
    v=generate(len(m))
    if rho:
        v=np.sqrt(1.-rho)*v+np.sqrt(rho)*generate(1+group.max())[:,group]
    # Preserve the error scale at the median count when changing the power.
    return (v@metric.T)*((m/np.median(m))**(power-.5))[None,:,None]


def fit(load,y,level=.05/p.P):
    """y is realization by regression unit by ten profile differences."""
    n=len(load)
    if y.shape[1:]!=(n,10):
        raise ValueError('shape')
    mu=(load@y)/(load@load)
    res=y-mu[:,None,:]*load[None,:,None]
    # Covariance before pair contrasts, avoiding a large simulation tensor.
    s=(res.transpose(0,2,1)@res)/((n-1)*(load@load))
    mu=np.pad(mu,((0,0),(1,0)))
    cov=np.pad(s,((0,0),(1,0),(1,0)))
    i,j=p.I,p.J
    se=np.sqrt(np.maximum(0.,cov[:,i,i]+cov[:,j,j]-2.*cov[:,i,j]))
    return p.dif(mu),t.isf(level/2.,n-1)*se


def injections(mu,err,signals):
    """Report exclusions of zero and positive depth bounds, also under injection."""
    out=[]
    miss=b.errors(mu>err,mu< -err,len(TEMPLATE))
    for s in signals:
        if s==0:
            out.append(miss)
            continue
        obs=mu+s*SIGNAL
        result=b.errors(obs>err,obs< -err,len(TEMPLATE))
        # A positive lower limit on any interior depth.
        out.append(result)
    return np.stack(out,axis=1)


def record(tag,mode,method,signal,h):
    row=dict(sample=tag,model=mode,method=method,amplitude=signal,reps=len(h))
    for k,r in zip(['any','nonmonotone','trough'],h.T,strict=True):
        low,high=b.wilson(len(r),int(r.sum()))
        row.update({k:r.mean(),k+'_n':int(r.sum()),k+'_lo':low,k+'_hi':high})
    return row


def simulation(tag,data,seed,trials=TRIALS):
    k,m,x=data
    parent=p.group(k,p.SCALE)
    v=b.residual(m,x)/np.sqrt(m[:,None])
    metric=np.linalg.cholesky(v.T@v/len(m))
    opt=d.design(parent,m,p.Q)
    top=d.design(parent,m,p.Q,'top')
    result=[]
    fcheck=[]
    for j,(model,rho,scale,power) in enumerate(MODELS):
        rng=np.random.default_rng(seed+3309*j)
        group=np.unique(p.group(k,scale),return_inverse=True)[1]
        out={name:[] for name in ['unmerged','projected','top']}
        test=[]
        amplitudes=[0.,1.,2.]
        for start in range(0,trials,128):
            n=min(128,trials-start)
            y=draws(rng,n,m,metric,group,model,rho,power)
            # Coherence pivot on the first radial contrast, with nominal design throughout.
            f=d.Coherence(parent,m,y[:,:,0].T*np.sqrt(m[:,None]))
            test.extend(f.probability(rho))
            for method,load,r in [('unmerged',np.sqrt(m),y),('projected',opt.load,opt.weight@y),
                                  ('top',top.load,top.weight@y)]:
                out[method].append(injections(*fit(load,r),amplitudes))
        cdf=np.array(test)
        fcheck.append(dict(sample=tag,model=model,rho=rho,reps=trials,low=(cdf<=.05).mean(),
                           high=(cdf>=.95).mean(),median=np.median(cdf)))
        for name,q in out.items():
            value=np.concatenate(q)
            for i,s in enumerate(amplitudes):
                result.append(record(tag,model,name,s,value[:,i]))
        print(tag,model,result[-6]['any_n'],result[-4]['trough_n'],flush=True)
    return result,fcheck


def run():
    results=[]
    checks=[]
    for tag,cut,x in p.data():
        if cut=='paired':
            t,h=simulation(tag,x,57245+len(x[0]))
            results.extend(t)
            checks.extend(h)
    p.write('sim',results)
    p.write('pivot',checks)


if __name__=='__main__':
    run()
