"""W4c. Average whole-survey random assignments and check the single-trial injection."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .assignment_mc import DEST,DRAWS,EPS,load
from .selection_stress import path
from .repeat_forecast import metric,SAMPLES,OUT


def main():
    with np.load(DEST) as f:
        assert f['end']==len(f['block'])
        y=f['draws']
        v=f['original']
        weight=f['w']
        block=f['block']
        np.testing.assert_equal(f['epsilon'],EPS)
        assert y.shape==(len(block),DRAWS,len(EPS),2)
        assert np.max(f['control'])<1.e-8
    pred=load('lrg')
    with np.load(path('lrg',True)) as z:
        np.testing.assert_equal(block,z['block'])
        np.testing.assert_equal(block,pred['block'])
        _,c,s=metric(pred['basis'][:,1,1:],pred['V'][:,1,1:,1:],SAMPLES['lrg'][2])
        np.testing.assert_allclose(weight,s/s.sum())
        theory=(c*z['predicted'][:,0,1:]).sum()/s.sum()
    a=np.einsum('g,gdek->dek',weight,y)
    original=np.einsum('g,gek->ek',weight,v)
    check=pd.read_csv(OUT/'classnull_contrast.csv').query('random==True and epsilon==epsilon')
    np.testing.assert_allclose(original,check[['raw','clean']],atol=1.e-10)
    rows=[]
    example=[]
    for j,eps in enumerate(EPS):
        for label,h,expected in [('original',np.array([1.,0.]),theory*eps**2),
                                 ('protected',np.array([0.,1.]),0.),
                                 ('removed',np.array([1.,-1.]),theory*eps**2)]:
            for mode in ['level','difference']:
                if j==0 and mode=='difference':
                    continue
                z=a[:,j]@h
                first=original[j]@h
                if mode=='difference':
                    z-=a[:,0]@h
                    first-=original[0]@h
                err=z.std(ddof=1)
                se=err/np.sqrt(DRAWS)
                t=(z.mean()-expected)/se
                prob=(1.+(abs(z-expected)>=abs(first-expected)).sum())/(DRAWS+1)
                key=dict(estimator=label,epsilon=eps,quantity=mode)
                rows.append(dict(**key,draws=DRAWS,prediction=expected,mean=z.mean(),
                                 mc_se=se,t=t,p=2.*student.sf(abs(t),DRAWS-1),sd=err,
                                 first=first,first_t=(first-expected)/err,rerandomization=prob))
                example.append(pd.DataFrame(dict(**key,trial=np.arange(DRAWS)+1,value=z)))
    t=pd.DataFrame(rows)
    print(t.round(5).to_string(index=False))
    t.to_csv(OUT/'assignment_repeats.csv',index=False,float_format='%.12g')
    pd.concat(example).to_csv(OUT/'assignment_draws.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()

