import numpy as np
import pandas as pd
from scipy.special import expit
from actx import racs_noise_forecast as s


def test_exact_bases():
    vals=np.log([[15.,9.,16.,9.5],[100.,70.,105.,75.]])
    p,q,t,r=vals.T
    alpha,beta,k,v=s.u.a.measurements(*np.exp([t,r,p,q]))
    obs=pd.DataFrame(dict(flux=np.exp(t),peak1=np.exp(p),K=k,V=v,alphaT=alpha,alphaP=beta))
    total,color,peak,*_=s.u.a.designs(obs)
    first,second,third,_=s.matrices(vals,False)
    for x,y in [(first,total),(second,peak),(third,color)]:
        np.testing.assert_allclose(x,y,atol=1.e-12)


def test_expected_and_binary_loss_comparisons():
    values=np.array([[.6,.4,.3,.2],[.22,.43,.42,.54]])
    p=expit(values)
    y=np.array([.5,.8])
    score=s.gains(values,y)
    def cross(q):
        return np.mean(-y*np.log(q)-(1.-y)*np.log(1.-q))
    np.testing.assert_allclose(score['K_vs_TT'],1000.*(cross(p[:,0])-cross(p[:,2])))
    np.testing.assert_allclose(score['K_vs_TT'],score['K_vs_PP']+score['PP_vs_TT'])
