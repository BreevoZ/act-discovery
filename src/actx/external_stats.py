"""T2. Frozen coefficients on new geographic cells, with paired comparisons."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .response_stats import Groups,fits,jackcov
from .response_analysis import OPTICAL,OUT,Experiment,signed
from .measure import sky_blocks
from .pivotal_analysis import holm


NAMES=['both','free','M','N','x','q']


def strata(a,bins=10):
    z=np.floor(a.z.values*bins+1.e-8).astype(int).clip(round(.4*bins),round(1.1*bins)-1)
    return z*100+a.source.values*10+a.spec.values


def term(mean,s,train,independent=True):
    B=len(s)
    var=s@s*(B/(B-1))
    eff=(s@s)**2/((s*s)@(s*s)) if var>0 else np.nan
    se=np.sqrt(var)
    training=np.sqrt(jackcov(train)[0,0])
    joint=np.hypot(se,training) if independent else np.nan
    p=2.*t.sf(abs(mean/se),B-1) if se>0. else np.nan
    wide=t.ppf(.975,B-1)*se
    return dict(value=mean,se=se,lo=mean-wide,hi=mean+wide,p=p,effective=eff,
                training_se=training,joint_se=joint)


def observed(stats,coef):
    """Standards and covariance scores with training slopes frozen at their full value."""
    v=stats.cov
    w=stats.scores
    b=coef[0]
    c=v[:-1,:-1]
    scale=np.sqrt(np.einsum('bmi,ij,bmj->bm',coef,c,coef))
    means=(coef@v[:-1,-1])/scale
    dsq=np.einsum('mi,bij,mj->bm',b,w[:,:-1,:-1],b)
    score=w[:,:-1,-1]@b.T/scale[0]-.5*dsq/scale[0]**2*means[0]
    return means,score,scale


def terms(stats,coef,independent=True):
    means,scores,sd=observed(stats,coef)
    values=[]
    for i,name in enumerate(NAMES):
        row=term(means[0,i],scores[:,i],means[:,i],independent)
        row.update(model=name,sd=sd[0,i],slope=row['value']/sd[0,i])
        for other in ['free','M','N']:
            if other==name:
                continue
            j=NAMES.index(other)
            x=means[:,i]-means[:,j]
            z=term(x[0],scores[:,i]-scores[:,j],x,independent)
            row.update({other+'_'+k:v for k,v in z.items() if k in ['value','se','joint_se','p']})
        values.append(row)
    return values


def attenuate(stats,coef,sign,fraction=1.,independent=True):
    """Test s*H_M*f > |H_Z| by intersection of two one-sided tests."""
    means,scores,_=observed(stats,coef)
    m=NAMES.index('M')
    b=NAMES.index('both')
    info={}
    ps=[]
    pj=[]
    for label,r in [('plus',1.),('minus',-1.)]:
        h=sign*fraction*means[:,m]+r*means[:,b]
        q=sign*fraction*scores[:,m]+r*scores[:,b]
        v=term(h[0],q,h,independent)
        ps.append(t.sf(v['value']/v['se'],stats.G-1))
        pj.append(t.sf(v['value']/v['joint_se'],min(stats.G,len(coef)-1)-1))
        info.update({label+'_'+k:v[k] for k in ['value','se','joint_se']})
    return dict(fraction=fraction,sign=sign,p=max(ps),joint_p=max(pj),
                mass=means[0,m],both=means[0,b],**info)


def forecast(a,y,k,b,means):
    """True squared errors, including trained intercepts. No refit on the test data."""
    xy=np.column_stack([a[OPTICAL].values[k],y[k]])
    u=xy-means.loc[strata(a)[k]].values
    delta=u[:,:-1]@b.T
    gain=2.*delta*u[:,-1,None]-delta**2
    rows=np.column_stack([gain,u[:,-1]**2])
    l=sky_blocks(a.ra.values[k],a.dec.values[k])
    cells,g=np.unique(l,return_inverse=True)
    v=rows.mean(axis=0)
    residual=(rows-v)/len(rows)
    score=np.zeros((len(cells),len(v)))
    np.add.at(score,g,residual)
    out=[]
    for i,name in enumerate(NAMES):
        r=v[i]/v[-1]
        s=(score[:,i]-r*score[:,-1])/v[-1]
        se=np.linalg.norm(s)*np.sqrt(len(s)/(len(s)-1))
        out.append(dict(model=name,n=len(k.nonzero()[0]),blocks=len(s),gain=v[i],
                        baseline=v[-1],fraction=r,se=se,p=2*t.sf(abs(r/se),len(s)-1)))
    return out


def learn(exp):
    t=exp.groups('y',4)
    model=fits(t.series().cov)
    coef=np.stack([model[k] for k in NAMES],axis=1)
    rows=pd.read_csv(OUT/'response_fits.csv')
    a=rows[(rows.d==4)&(rows.field=='y')&(rows.fit=='apparent')].set_index('model')
    stored=a.loc[NAMES,['b_M','b_N','b_R','b_BCG']].values
    np.testing.assert_allclose(coef[0],stored,rtol=1.e-10,atol=1.e-12)
    assert (coef[:,NAMES.index('M'),0]>0.).all()
    assert (coef[:,NAMES.index('N'),1]>0.).all()
    # Conditioning on the actual stored direction.
    coef[0]=stored
    x=exp.a[exp.keep]
    v=np.column_stack([x[OPTICAL].values,exp.fields['y'][0][exp.keep]])
    means=pd.DataFrame(v).groupby(strata(x)).mean()
    return coef,means,t.blocks


def test_sample(a,y,k,width=6.,offset=0.,bins=10,local=False):
    f=a.iloc[np.flatnonzero(k)]
    b=sky_blocks(f.ra.values,f.dec.values,width,offset)
    h=strata(f,bins)
    if local:
        # Saturated grid with its own redshift, imaging and spectroscopy interaction.
        h=h+100000*sky_blocks(f.ra.values,f.dec.values,float(local))
    x=np.column_stack([f[OPTICAL].values,y[k]])
    return Groups(x,b,h)

