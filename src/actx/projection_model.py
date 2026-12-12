"""V2c. Causal counterexamples with a noisy galaxy count and projected stellar mass.

Arbitrary signal units. Only the optical cuts and mass power-law follow WH24.
This is a stress test with independent foregrounds, not a halo population fit.
"""
import numpy as np
import pandas as pd
from .balance import build
from .matched_rank import Contrast
from .matched_analysis import OUT

SEED=120789
MARKS=['H','L','K','Y','m','B','field_mass','field_count','field_expectation','satellite_count']


def partial(A):
    """Slopes after projecting the first three fields on the last control."""
    y=A[:-1]-(A[:-1]@A[-1]/(A[-1]@A[-1]))[:,None]*A[-1]
    gram=y@y.T
    return gram[:2,2:]@np.linalg.inv(gram[2:,2:])


def gaussian(q=2.,rho=.7,d=.8):
    """Independent H, L and noises for count, central and total respectively."""
    H,L,n,b,m=np.eye(5)
    count=H+L+n
    B=H+b
    # Here rho is the shortfall per interloper, d the scatter of the rest of the sum.
    M=count+.8*B-rho*L+d*m
    K=H+q*L
    out=[]
    for cols in [[B],[M],[B,M]]:
        slopes=partial(np.stack([H,K]+cols+[count]))
        for j,v in enumerate(cols):
            out.append(dict(q=q,shortfall=rho,noise=d,ordering='B' if v is B else 'M',
                            balanced=len(cols)==2,H=slopes[0,j],K=slopes[1,j]))
    return out


def parent(seed=SEED,n=500000):
    rng=np.random.default_rng(seed)
    H,L=rng.normal(size=(2,n))
    # A candidate central, true satellites, and chances projected within the aperture.
    B=11.33+.105*H+.17*rng.normal(size=n)
    mu_s=2.6*np.exp(.67*H-.5*.67**2)
    mu_f=1.6*np.exp(.64*L-.5*.64**2)
    Ns=rng.poisson(mu_s)
    Nf=rng.poisson(mu_f)
    N=1+Ns+Nf
    # Gamma additivity simulates the sum of positive shifted stellar masses at much lower cost.
    shape=1.4
    s=rng.gamma(shape*Ns,6./shape)
    f=rng.gamma(shape*Nf,6./shape)
    # Irrelevant coordinates control the matching multiplicities in the mock sample.
    t=pd.DataFrame(dict(H=H,L=L,K=H+2.*L,Y=np.exp(.85*H-.5*.85**2),
        Ngal=N,bcg=np.round(B,2),B=B,ra=360.*rng.random(n),
        dec=np.rad2deg(np.arcsin(rng.uniform(-.70,.16,n))),
        z=np.round(rng.uniform(.7001,1.10,n),4),source=1+(rng.random(n)<.25),
        satellite_count=Ns,field_count=Nf,field_expectation=mu_f,extra_s=s,extra_f=f))
    return t[t.Ngal.between(6,15)&(t.B>=11.)].reset_index(drop=True)


def observed(t,ratio=.6,subtract=0.,star=4.7):
    # All masses in units of 1e10 solar. No background correction to the integer count.
    # The local field correction can use any fraction of the actual local expected field mass.
    a=t.copy()
    a['field_mass']=a.field_count+ratio*a.extra_f
    nu=a.field_expectation*(1.+6.*ratio)
    stellar=10.**(a.B-10.)+a.satellite_count+a.extra_s+a.field_mass-subtract*nu
    a['richness']=stellar*(1.+a.z)**.21/star
    a=a[a.richness>=10.].copy()
    a['mass']=np.round(10.**(-1.3)*a.richness**.97,2)
    a=a[a.mass.between(.47,3.)].copy()
    a['m']=a['logM']=np.log10(a.mass)
    a['B']=a.bcg
    return a.reset_index(drop=True)


def characterize(a):
    return dict(selected=len(a),N_mean=a.Ngal.mean(),N6=(a.Ngal==6).mean(),M_mean=a.mass.mean(),
                M_dex_sd=a.logM.std(),B_mean=a.bcg.mean(),B_sd=a.bcg.std(),
                r_BN=a.bcg.corr(a.Ngal),r_BM=a.bcg.corr(a.logM),r_NM=a.logM.corr(a.Ngal))


def summaries(a,**row):
    vals=a[MARKS]
    stats=[]
    for name,obj in [('M_no_count',Contrast(a,count='none')),
                     ('M_at_count',Contrast(a)),('B_at_count',Contrast(a,key='bcg')),
                     ('B_at_M',build(a,'bcg')),('M_at_B',build(a,'logM'))]:
        f=obj.evaluate(vals)
        value=dict(zip(MARKS,f.mean))
        se={key+'_se':v for key,v in zip(MARKS,f.se)}
        q=-value['H']/value['L'] if value['L'] else np.nan
        stats.append(dict(**row,ranking=name,**value,**se,crossing=q))
    return stats


def interval(stats):
    """Solve K=H+qL sign inequalities for q>=0, ignoring simulation error."""
    signs={'M_at_count':-1,'M_at_B':-1,'B_at_M':1}
    left,right=0.,np.inf
    positive=True
    for row in stats:
        if row['ranking'] not in signs:
            continue
        s=signs[row['ranking']]
        positive=positive and row['Y']>0
        if s*row['L']>0:
            left=max(left,row['crossing'])
        elif s*row['L']<0:
            right=min(right,row['crossing'])
        elif s*row['H']<=0.:
            right=-np.inf
    return dict(lo=left,hi=right,signs=right>left,positive_y=positive,
                joint=right>left and positive,at_two=left<2.<right and positive)


def main():
    theory=[]
    for q in [0.,.5,1.,2.,4.,8.]:
        for rho in [-.2,0.,.35,.7]:
            for d in [.25,.8,2.]:
                theory.extend(gaussian(q,rho,d))
    analytic=pd.DataFrame(theory)
    analytic.to_csv(OUT/'projection_gaussian.csv',index=False,float_format='%.12g')
    print(analytic[(analytic.q==2.)&(analytic.shortfall==.7)&(analytic.noise==.8)].to_string(index=False))
    t=parent()
    stats=[]
    models=[]
    for sub in [0.,.5,1.]:
        for ratio in [.25,.45,.6,.8,1.,1.25]:
            a=observed(t,ratio,sub)
            row=dict(ratio=ratio,subtraction=sub,scale=4.7,seed=SEED,n=500000)
            h=summaries(a,**row)
            stats.extend(h)
            ok=interval(h)
            models.append(dict(**row,**characterize(a),**ok))
            print(sub,ratio,len(a),*[round(z['K'],3) for z in h],ok['at_two'],flush=True)
    pd.DataFrame(stats).to_csv(OUT/'projection_mark.csv',index=False,float_format='%.12g')
    pd.DataFrame(models).to_csv(OUT/'projection_grid.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
