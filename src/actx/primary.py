"""Evaluate protocol A without fitting parameters to the SZ data."""
import argparse
import numpy as np
import pandas as pd
from .fetch import ROOT
from .measure import PRIMARY,annulus,load,read_sample
from .inference import phase,weight,group_sum,random_sign_p,holm,summarize


def aligned(df,c,names=PRIMARY):
    a=annulus(c)
    return np.stack([a[:,m]*phase(df,name).conj() for m,name in enumerate(names,1)],axis=1)


def evaluate(df,c,draws=99999):
    block=df.block.values
    z=aligned(df,c)
    w=weight(df)
    density=(annulus(c)[:,0]-annulus(c,1.5,2)[:,0]).real
    stat=group_sum(w[:,None]*np.column_stack((z.real,z.imag)),block)
    p=random_sign_p(stat,draws)
    corrected=holm(p[:4])
    rows=[]
    for m,name in enumerate(PRIMARY,1):
        k=m-1
        e=summarize(z[:,k].real,w,block,draws=9999)
        b=summarize(z[:,k].imag,w,block)
        f=summarize(z[:,k].real,w,block,denom=density,draws=9999)
        rows.append(dict(m=m,template=name,**e,p=p[k],holm=corrected[k],draws=draws,
                         B=b['mean'],B_se=b['se'],B_p=p[k+4],frac=f['mean'],frac_se=f['se'],
                         frac_low=f['low'],frac_high=f['high'],monopole=np.average(density,weights=w)))
    return pd.DataFrame(rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample',choices=['dev','all','test'],default='all')
    parser.add_argument('--draws',default=199999,type=int)
    args=parser.parse_args()
    df=read_sample()
    c=load('y',df)
    use={'dev':~df.holdout,'test':df.holdout,'all':np.ones(len(df),bool)}[args.sample]
    out=evaluate(df.loc[use],c[use],args.draws)
    out.to_csv(ROOT/f'results/primary_{args.sample}.csv',index=False,float_format='%.10g')
    print(out.round(5).to_string(index=False))
