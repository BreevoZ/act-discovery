"""Sampling checks for signed mixture bounds with overlapping spectra."""
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import quartet_bound as b

SPLITS=np.array(list(combinations(range(6),4)))
OTHER=np.array([[k for k in range(6) if k not in p] for p in SPLITS])
NAMES=b.PRIMARY
SEED=674113


def fields(rng,n,mode):
    """Each field has six spectra spanning a regular hexagon of radius 3 arcmin.

    All 15 sets pass the angular cuts. The 10 arcmin cylinder reaches every member.
    Different fields have no shared galaxies or apertures.
    """
    v=rng.normal(size=(n,6))
    if mode in ['mixture','connected']:
        # Rotational symmetry of the sphere in the 5D residual space gives uniform
        # directions for all three-dimensional quartet projections. The chosen
        # radial interval ensures 0<R<2500 and m=6 with probability one.
        v-=v.mean(axis=1,keepdims=True)
        v*=rng.uniform(400.,2100.,(n,1))/np.linalg.norm(v,axis=1,keepdims=True)
        if mode=='mixture':
            take=rng.random(n)<.30
        else:
            # Two adjacent regions share the class labels of corresponding fields.
            take=(rng.random(n//2)<.30).repeat(2)
        v[take]=np.array([825.,-825.,825.,-825.,825.,-825.])
    elif mode in ['finite','unchecked']:
        v*=np.exp(rng.uniform(np.log(250.),np.log(1700.),size=(n,1)))
        v+=rng.uniform(-10000.,10000.,size=(n,1))
    else:
        raise ValueError('survey')
    data=v[:,SPLITS].reshape(-1,4)
    mu,r=b.q.means(data)
    keep=(r>0.)&(r<2500.)&(abs(data).max(axis=1)<10000.)
    if mode!='unchecked':
        keep&=abs(mu)<=7500.
    if mode in ['mixture','connected'] and not keep.all():
        raise ValueError('incomplete mixture')
    other=v[:,OTHER].reshape(-1,2)
    m=4+((abs(other-mu[:,None])<2500.)&(abs(other)<10000.)).sum(axis=1)
    if mode in ['mixture','connected'] and not (m==6).all():
        raise ValueError('nonconstant mixture sampling')
    # Random field boundary. Some surveys lose either of the two boundary objects.
    sky=rng.random((n,6))<np.array([.77,1.,1.,.92,1.,1.])
    keep&=sky[:,SPLITS].all(axis=2).ravel()
    scales=b.q.weight(m)*keep
    values=np.zeros((len(data),len(NAMES)))
    obs=b.scores(data[keep])
    values[keep]=np.column_stack([obs[k] for k in NAMES])
    return scales.reshape(n,15),values.reshape(n,15,-1)


def one(rng,mode,size,nblocks,nfields):
    # Order corresponding fields in neighbor regions consecutively.
    w,x=fields(rng,size*nblocks*nfields,mode)
    shape=(size,nblocks//2,nfields,2,15)
    w=w.reshape(shape).transpose(0,1,3,2,4).reshape(size,nblocks,-1,1)
    x=x.reshape(*shape,-1).transpose(0,1,3,2,4,5).reshape(size,nblocks,-1,len(NAMES))
    weighted=x*w
    area=w.sum(axis=2)
    den=area.sum(axis=1)
    mu=weighted.sum(axis=(1,2))/den
    seq=w*(x-mu[:,None,None,:])
    region=seq.sum(axis=2)
    joint=region[:,::2]+region[:,1::2]
    y={}
    for label,res,n in [('individual',seq.reshape(size,-1,len(NAMES)),(w>0.).sum(axis=(1,2))),
                        ('area',region,nblocks),('paired',joint,nblocks//2)]:
        df=n-1.
        se=np.sqrt((res**2).sum(axis=1)*(n/df))/den
        y[label]=(se,np.broadcast_to(df,mu.shape))
    return mu,y


def simulation(seed=SEED,draws=1024,regions=120,fields_per_region=6,batch=8):
    if regions%2 or regions<6 or draws<4:
        raise ValueError('dimensions')
    result=[]
    for index,mode in enumerate(['finite','mixture','connected','unchecked']):
        target=.3 if mode in ['mixture','connected'] else 0.
        rng=np.random.default_rng(seed+index)
        runs=[]
        for start in range(0,draws,batch):
            runs.append(one(rng,mode,min(batch,draws-start),regions,fields_per_region))
        mu=np.concatenate([r[0] for r in runs])
        for rule in ('individual','area','paired'):
            se,df=[np.concatenate([r[1][rule][j] for r in runs]) for j in (0,1)]
            z=(mu-target)/se
            failure=z>student.ppf(1.-.05/len(NAMES),df)
            for j,name in enumerate(NAMES):
                a=z[:,j]
                result.append(dict(model=mode,rule=rule,quantity=name,target=target,
                            seed=seed+index,reps=draws,regions=regions,fields=fields_per_region,
                            batch=batch,measured=mu[:,j].mean(),sd=mu[:,j].std(ddof=1),
                            mcse=mu[:,j].std(ddof=1)/np.sqrt(draws),mean_se=se[:,j].mean(),
                            coverage=(abs(a)<=student.ppf(.975,df[:,j])).mean(),
                            lower_excludes=(a>student.ppf(.95,df[:,j])).mean(),
                            lower_excludes_5= failure.any(axis=1).mean()))
        print(mode,mu.mean(axis=0),flush=True)
    return pd.DataFrame(result)


if __name__=='__main__':
    t=simulation()
    b.write_csv(b.d.OUT/'bound_simulation.csv',t)
    print(t.loc[t.quantity=='cap25',['model','rule','target','measured','sd','mean_se',
          'coverage','lower_excludes_5']].to_string(index=False))
