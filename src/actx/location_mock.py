"""Local calibration of the wavelet peak. Independent regions, one marked pair per mock center."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import chi2,t
from .locate import Population,Fit,model,STEP,PIVOT,TRANSFORM
from .pivotal_analysis import OUT

SCENARIOS=['clean','weak','kink','blur','redshift','shift','selection','none']


def generate(rng,scenario,B=96,m=800):
    # Injection deliberately differs from the observed rule. Smooth redshift density within each block.
    if scenario not in SCENARIOS:
        raise ValueError(scenario)
    g=np.repeat(np.arange(B),m)
    n=len(g)
    e=.214+.404*rng.random(n)
    d=e-PIVOT
    A,gamma=.956,.54
    true=model(np.log(A)-gamma*PIVOT,gamma)
    t0=true[0]-gamma*d
    # Smooth pair intensity model with a shared exposure and a tile weight.
    x=rng.uniform(-.42,.42,n)
    exposure=rng.choice([.78,1.22],B)
    w=(1.+.75*x+.6*x*x)*exposure[g]*(.5+rng.random(n))
    noise=.029*rng.normal(size=n)+.008*rng.normal(size=B)[g]
    # Discontinuous response in a radius residual, with an unaffected tracer population.
    delta=.024*(1.-.65*d)
    hit=rng.random(n)<.74
    if scenario=='weak':
        delta*=.50
    if scenario=='none':
        delta*=0.
    if scenario=='selection':
        # External intensity and mark correlated with occupancy at a different sharp scale.
        w*=1.+.37*((noise>0.)&(x<.025+0.20*d))
    if scenario=='kink':
        delta=delta+.12*x
    mark=-.15+noise+.008*d+.024*x+.08*x**2+delta*(x<0.)*hit
    logr=t0+x
    if scenario=='blur':
        logr+=rng.normal(0.,.015,n)
    if scenario=='redshift':
        # Scatter the size conversion and E together with redshift errors. Illustrative derivatives only.
        dz=rng.normal(0.,.023,n)
        logr+=(.6-1.7*d)*dz
        e=e+.57*dz
    if scenario=='shift':
        logr+=.004+.05*d
    f=Fit(Population(g,mark),np.arange(n),logr,e,w)
    return f,true


def run(scenario,repetition):
    j=SCENARIOS.index(scenario)
    rng=np.random.default_rng([352284,j,repetition])
    f,p=generate(rng,scenario)
    # Simulate a local grid seed after finding the correct neighborhood.
    seed=p+rng.uniform([-.005,-.0014],[.005,.0014])
    q,v,U=f.optimum(seed,span=.032)
    B=f.pop.B
    cov=B/(B-1.)*(U.T@U)
    w=TRANSFORM@(v-p)
    da,dg=np.sqrt(np.diag(TRANSFORM@cov@TRANSFORM.T))
    c=t.ppf(.975,B-1)
    z=(v-p)@np.linalg.pinv(cov)@(v-p)
    peak,se,score=f.compute(p)
    return dict(scenario=scenario,repetition=repetition,fit=q['ok'],detected=q['peak_t']>3.7,peak_t=q['peak_t'],
                at_true=peak[0]/se[0],delta_A=w[0],delta_gamma=w[1],delta_b=v[0]-p[0],
                se_A=da,se_gamma=dg,se_b=np.sqrt(cov[0,0]),A_cover=abs(w[0])<c*da,
                gamma_cover=abs(w[1])<c*dg,joint=z<chi2.ppf(.95,2),z=z)


def batch(task):
    j,k,n=task
    rows=[]
    for repeat in range(k,k+n):
        rows.append(run(SCENARIOS[j],repeat))
    return rows


def summary(table):
    rows=[]
    for name,entries in table.groupby('scenario',sort=False):
        f=entries[entries.fit&entries.detected]
        d=dict(scenario=name,total=len(entries),converged=entries.fit.mean(),detection=entries.detected.mean(),
               retained=len(f),mean_t=entries.peak_t.mean(),at_true=entries.at_true.mean())
        for key in ['A','gamma','b']:
            v=f['delta_'+key]
            d.update({key+'_bias':v.mean(),key+'_sd':v.std(),key+'_se':f['se_'+key].mean()})
        for key in ['A_cover','gamma_cover','joint']:
            d[key]=f[key].mean() if name!='none' else np.nan
        rows.append(d)
    return pd.DataFrame(rows)


def main(reps,workers):
    start=monotonic()
    tasks=[(j,k,min(10,reps-k)) for k in range(0,reps,10) for j in range(len(SCENARIOS))]
    rows=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for j,values in enumerate(pool.map(batch,tasks)):
            rows.extend(values)
            if (j+1)%40==0:
                print('Mocks',len(rows),round(monotonic()-start,1),'s',flush=True)
    df=pd.DataFrame(rows)
    r=summary(df)
    print(r.round(5).to_string(index=False),flush=True)
    if reps==800:
        r.to_csv(OUT/'location_mock.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reps',type=int,default=800)
    p.add_argument('--workers',type=int,default=4,choices=range(1,9))
    args=p.parse_args()
    main(args.reps,args.workers)
