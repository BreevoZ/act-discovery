"""W4a. Compare fixed velocity and no-velocity predictions with joint geographic errors."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .dual_stats import vector,covariance,groups,SELECTED,holm
from .edge_profile import omnibus
from .response_predict import combine,BIAS,CHANNELS,TERMS,SCALES,WEIGHTS,OPTIONS,SETS,archive,read,OUT


def forecast(tag,data):
    with np.load(archive(tag)) as f:
        np.testing.assert_equal(f['block'],data['block'])
        np.testing.assert_equal(f['n'],data['n'])
        np.testing.assert_equal(f['names'],list(OPTIONS))
        B=f['basis']
    def predict(option='fiducial',bias=BIAS,vel=1.):
        x=B[list(OPTIONS).index(option)]
        return np.stack([combine(x[:,p],i,j,bias,vel) for p,(i,j) in enumerate(CHANNELS)],axis=1)
    v={name:predict(name) for name in OPTIONS}
    v['no_growth']=predict(vel=0.)
    for key,scale in [('lower_bias',.8),('higher_bias',1.2)]:
        v[key]=predict(bias=scale*BIAS)
    assert all(x.shape==data['signal'].shape[:-1] and np.isfinite(x).all() for x in v.values())
    return v


def proj(m,s,base,fid,metric):
    """Projection on the difference template. Coefficients 0 and 1 are the two fixed models."""
    delta=fid-base
    raw=np.linalg.solve(metric,delta)
    h=raw/(raw@delta)
    z=(m-base)@h
    score=s@h
    se=np.sqrt(covariance(score))
    return dict(amplitude=z,se=se,t0=z/se,t1=(z-1.)/se),score,h


def summary(tag,j,data,f):
    w=data['n']/data['n'].sum()
    x=data['signal'][:,:,j,:,-1]
    nframe=len(SCALES)
    m,S=vector(x.reshape(len(w),-1),w)
    stat=covariance(S)
    err=np.sqrt(stat.diagonal())
    v={name:w@z[:,:,j].reshape(len(w),-1) for name,z in f.items()}
    info=dict(survey=tag,weight=WEIGHTS[j])
    for i,k in enumerate(TERMS):
        for a,name in enumerate(SCALES):
            r=i*nframe+a
            z={k:x[r] for k,x in v.items()}
            diff=m[r]-z['fiducial']
            score=diff/err[r]
            select=j==0 and name in SELECTED[tag]
            yield 'individual',dict(**info,term=k,scale=name,value=m[r],se=err[r],**z,
                    excess=diff,t=score,p=2.*student.sf(abs(score),len(w)-1),selected=select)
    take=np.where(np.tile(np.array(SCALES)!='total',len(TERMS)))[0]
    y=m[take]
    s=S[:,take]
    null=data['variance'][:,:,j,:,-1].reshape(len(w),-1)
    metrics=dict(geographic=covariance(s),assignment=np.diag((w**2)@null[:,take]),
                 unweighted=np.eye(len(take)))
    for model in ['fiducial','no_growth','lower_bias','higher_bias','low','high']:
        yield 'fit',dict(**info,model=model,**omnibus(y-v[model][take],s))
    for name,metric in metrics.items():
        result,z,h=proj(y,s,v['no_growth'][take],v['fiducial'][take],metric)
        yield 'velocity',dict(**info,metric=name,**result)
        for group,r in groups(z[:,None],data['block']):
            e=np.sqrt(covariance(r)[0,0])
            yield 'groups',dict(**info,metric=name,**group,groups=len(r),error=e,
                                t0=result['amplitude']/e,t1=(result['amplitude']-1.)/e)
        for key,g in zip(take,h):
            yield 'weights',dict(**info,metric=name,term=TERMS[key//nframe],
                                 scale=SCALES[key%nframe],coefficient=g)


def main():
    tables={}
    for tag in SETS:
        data=read(tag)
        f=forecast(tag,data)
        for j in range(len(WEIGHTS)):
            for key,v in summary(tag,j,data,f):
                tables.setdefault(key,[]).append(v)
    tables={k:pd.DataFrame(x) for k,x in tables.items()}
    t=tables['individual']
    assert t.selected.sum()==12
    t.loc[t.selected,'holm']=holm(t.loc[t.selected,'p'].values)
    orig=pd.read_csv(OUT/'dualgraph_terms.csv')
    ix=['survey','weight','term','scale']
    merged=t.merge(orig.query('radial=="distant"'),on=ix,suffixes=['','_orig'],validate='one_to_one')
    assert len(merged)==len(t)
    np.testing.assert_allclose(merged[['value','se']],merged[['value_orig','se_orig']],atol=1.e-12)
    for name,x in tables.items():
        x.to_csv(OUT/f'rsd_{name}.csv',index=False,float_format='%.12g')
    print(t[t.selected][['survey','scale','term','value','se','no_growth','fiducial','t','holm']].round(6).to_string(index=False))
    print(tables['velocity'].round(4).to_string(index=False))
    print(tables['fit'].query('model in ["fiducial","no_growth"]').round(5).to_string(index=False))


if __name__=='__main__':
    main()

