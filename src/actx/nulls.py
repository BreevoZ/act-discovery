"""Alternative nulls, spatial errors, high-resolution tail checks and influence."""
import numpy as np
import pandas as pd
from .measure import read_sample,load,PRIMARY,sky_blocks,annulus
from .inference import phase,weight,group_sum,random_sign_p,ratio_se,holm
from .confirm import quantities
from .fetch import ROOT


def rotate_p(x,draws=49999,seed=487):
    """Rotate every block coherently in phase. A null conditional on amplitude."""
    rng=np.random.default_rng(seed)
    cut=abs(np.sum(x).real)
    count=0
    for j in range(0,draws,512):
        phi=rng.uniform(0.,2*np.pi,(min(draws-j,512),len(x)))
        val=np.cos(phi)@x.real + np.sin(phi)@x.imag
        count+=np.sum(abs(val)>=cut)
    return (1+count)/(draws+1)


def strata(df):
    # Matched randomization keeps phase distributions conditional on broad X-ray and sky bins.
    return np.unique(np.column_stack((
        np.digitize(df.CTS500,[80,160,320]),np.digitize(df.theta,[4,6]),
        np.digitize(df.DEC_XFIT,[-30,0]),(df.RA_XFIT<180).astype(int))),axis=0,return_inverse=True)[1]


def permutation(z,p,w,df,n=19999,seed=9913):
    """Permute angles inside strata, keeping every complex y coefficient fixed."""
    g=strata(df)
    rng=np.random.default_rng(seed)
    observed=(w*z*p.conj()).real.sum()/w.sum()
    perms=np.zeros(n)
    for group in np.unique(g):
        idx=np.flatnonzero(g==group)
        target=(w*z)[idx]/w.sum()
        order=np.broadcast_to(np.arange(len(idx)),(n,len(idx)))
        shuffled=p[idx].conj()[rng.permuted(order,axis=1)]
        perms+=(shuffled@target).real
    mu=np.mean(perms)
    return mu,np.std(perms,ddof=1),(1+np.sum(abs(perms-mu)>=abs(observed-mu)))/(n+1)


def fixed_effects(z,p,w,block):
    """Remove arbitrary *constant* camera-frame harmonic per geographic cell."""
    levels,idx=np.unique(block,return_inverse=True)
    mean=lambda x:group_sum(w*x,block)[idx]/group_sum(w,block)[idx]
    rp=p-mean(p)
    return ratio_se(w*((z-mean(z))*rp.conj()).real,w*abs(rp)**2,block)


def terms(df,c):
    arr=annulus(c)
    for j,name in enumerate(PRIMARY):
        yield name,arr[:,j+1],phase(df,name),weight(df),df
    keep=df.holdout.to_numpy()
    test=df[keep]
    for k,z,w,d in quantities(test,c[keep]):
        p=phase(test,'SLOSH')
        yield k+'_held_out',z*p,p,w,test


def main():
    df=read_sample()
    c=load('y',df)
    rows=[]
    geo=[]
    influence=[]
    for name,z,p,w,a in terms(df,c):
        block=a.block.to_numpy()
        aligned=z*p.conj()
        scores=group_sum(w*aligned,block)
        value,se=ratio_se(w*aligned.real,w,block)
        f,fs=fixed_effects(z,p,w,block)
        row=dict(test=name,n=len(a),value=value,se=se,fixed_effects=f,fe_se=fs)
        row['perm_mean'],row['perm_sd'],row['perm_p']=permutation(z,p,w,a)
        row['phase_block_p']=rotate_p(scores)
        row['phase_object_p']=rotate_p(w*aligned)
        row['sign_p_deep']=random_sign_p(scores.real,draws=1999999,seed=124711)
        row['sign_trials']=1999999
        row['peak_block_variance_fraction']=max(scores.real**2)/sum(scores.real**2)
        rows.append(row)
        for width in (3.,6.,9.,12.,18.,24.):
            for offset in (0,width/2):
                b=sky_blocks(a.RA_XFIT.to_numpy(),a.DEC_XFIT.to_numpy(),width,offset)
                y=group_sum(w*aligned.real,b)
                _,alt=ratio_se(w*aligned.real,w,b)
                q=random_sign_p(y,draws=49999,seed=92367)
                geo.append(dict(test=name,width=width,offset=offset,blocks=len(y),se=alt,z=value/alt,p=q))
        # Influence trimming uses |complex coefficient|, independent of aligned phase.
        good=np.argsort(np.abs(w*aligned))[::-1]
        for n in [0,1,3,5,10,20,50]:
            take=good[n:]
            est,err=ratio_se((w*aligned.real)[take],w[take],block[take])
            influence.append(dict(test=name,trim=n,n=len(take),estimate=est,se=err,z=est/err))
    out=pd.DataFrame(rows)
    out.loc[:4,'holm_deep']=holm(out.sign_p_deep.iloc[:5])
    out.to_csv(ROOT/'results/nulls.csv',index=False,float_format='%.9g')
    pd.DataFrame(geo).to_csv(ROOT/'results/spatial_errors.csv',index=False,float_format='%.9g')
    pd.DataFrame(influence).to_csv(ROOT/'results/influence.csv',index=False,float_format='%.9g')
    print(out.to_string(index=False))


if __name__=='__main__':
    main()
