"""T. Apparent and out-of-sample risk under known sparse pair-noise models."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from .response_stats import fits,moments
from .pivotal_analysis import OUT


def population(name):
    # Unit optical covariance. Last two axes are orthogonal to both true moments.
    H=np.array([[.18,-.16],[0.,.12],[0.,0.],[0.,0.]])
    beta=np.array([.06,.03,.12,.04])
    if name=='no_gain':
        beta[2:]=0.
    if name=='no_signal':
        beta*=0.
    if name=='weak_pair':
        H[1,1]=.008
    if name=='split':
        H[2,1]=.13
    if name=='rotated':
        beta[2:]*=-1.
    return H,beta


def generate(name,seed,n=12000,regions=60):
    rng=np.random.default_rng(seed)
    X=rng.normal(size=(n,4))
    H,b=population(name)
    v=X@b
    a=X@H
    # Region-dependent noise scale and offsets. The shared term is independent of X.
    scale=np.repeat(np.exp(.27*rng.normal(size=regions)),n//regions)
    y=v+2.3*rng.normal(size=n)*scale+.2*np.repeat(rng.normal(size=regions),n//regions)
    probs=.014 if name=='rare' else .055
    hits=(rng.random(size=a.shape)<probs)
    noise=hits*rng.choice([-1.,1.],a.shape)*[3.2,6.2]/np.sqrt(probs)
    yx=np.column_stack([X,y,a+noise*scale[:,None]])
    u=yx-yx.mean(axis=0)
    return u.T@u/n


def simulate(args):
    tag,iters,start=args
    change={'shift':'split','reversed':'rotated'}
    first='clean' if tag in change else tag
    second=change.get(tag,tag)
    H,b=population(first)
    J,a=population(second)
    free=b@b
    true=b-H@np.linalg.lstsq(H,b,rcond=None)[0]
    truth=2.*(true@a)-true@true
    t=[]
    for sample in range(2):
        name=[first,second][sample]
        t.append(np.stack([generate(name,start+sample*iters+i) for i in range(iters)]))
    model=fits(t[0])
    rows=[]
    for name in ['free','both','partial50']:
        coef=model[name]
        apparent=moments(coef,t[0])
        test=moments(coef,t[1])
        sq=(coef*coef).sum(axis=1)
        gain=2.*coef@a-sq
        response=(coef@J)/np.sqrt(sq[:,None])
        rows.append(dict(population=tag,model=name,N=iters,start=start,optimal_free=free,
                         oracle_constrained_test=truth,optimal_constrained=true@true,
                         fitted_gain=apparent['gain'].mean(),test_gain=test['gain'].mean(),
                         test_mcse=test['gain'].std(ddof=1)/np.sqrt(iters),
                         known_gain=gain.mean(),known_gain_mcse=np.std(gain,ddof=1)/np.sqrt(iters),
                         p_gain=(gain>0.).mean(),rms_x=np.sqrt(np.mean(response[:,0]**2)),
                         rms_q=np.sqrt(np.mean(response[:,1]**2)),
                         mean_x=response[:,0].mean(),mean_q=response[:,1].mean()))
    return rows


if __name__=='__main__':
    names=['clean','weak_pair','no_gain','no_signal','rare','shift','reversed']
    args=[(k,1200,471240+10000*i) for i,k in enumerate(names)]
    with ProcessPoolExecutor(4) as pool:
        rows=[]
        for v in pool.map(simulate,args):
            print(v[1],flush=True)
            rows+=v
    pd.DataFrame(rows).to_csv(OUT/'response_mock.csv',index=False,float_format='%.12g')

