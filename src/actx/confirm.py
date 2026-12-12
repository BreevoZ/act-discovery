"""Protocol B scalar determinant and tensor diagnostic."""
import numpy as np
import pandas as pd
from .measure import read_sample,load
from .dipole import determinant_terms,external_weight
from .fetch import ROOT
from .inference import phase,group_sum,random_sign_p,summarize,holm,weight


def quantities(df,c):
    t=determinant_terms(c,(0,.5),(.5,1.3))
    p=phase(df,'SLOSH')
    for key,power in [('scalar',2),('tensor',3)]:
        w=external_weight(df,power)*df.SLOSH.to_numpy()
        d=t['uo']*(t['ui'] if power==2 else t['ui']**2-np.abs(t['vi'])**2)
        yield key,t[key]*p.conj(),w,d


def evaluate(df,c,draws=199999):
    block=df.block.to_numpy()
    rows=[]
    for key,z,w,d in quantities(df,c):
        stats=summarize(z.real,w,block,draws=9999)
        b=summarize(z.imag,w,block)
        p=random_sign_p(group_sum(w*z.real,block),draws,2031)
        f=summarize(z.real,w,block,denom=d,draws=9999)
        rows.append(dict(statistic=key,**stats,p=p,draws=draws,B=b['mean'],B_se=b['se'],
                         effective_shift=f['mean'],shift_se=f['se'],shift_low=f['low'],shift_high=f['high']))
    return pd.DataFrame(rows)


def main():
    df=read_sample()
    c=load('y',df)
    rows=[]
    for name,idx in [('test',df.holdout),('dev',~df.holdout),('all',np.ones(len(df),bool))]:
        r=evaluate(df.loc[idx],c[idx])
        r.insert(0,'sample',name)
        rows.append(r)
    out=pd.concat(rows,ignore_index=True)
    out.to_csv(ROOT/'results/confirmation.csv',index=False,float_format='%.10g')
    print(out.round(5).to_string(index=False))
    a=pd.read_csv(ROOT/'results/primary_all.csv')
    family=pd.DataFrame(dict(test=list(a.template)+['scalar_held_out'],p=list(a.p)+[out.p.iloc[0]]))
    family['holm_5']=holm(family.p)
    family.to_csv(ROOT/'results/family.csv',index=False,float_format='%.10g')
    print(family.to_string(index=False))


if __name__=='__main__':
    main()
