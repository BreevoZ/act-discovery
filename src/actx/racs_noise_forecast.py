"""Z115. Held-out, paired log gains with synthetic labels and expected risks."""
import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
from . import racs_noise_population as u

b=u.b
NAMES=['TT','PP','K','high']
TRIALS=[('K','TT'),('PP','TT'),('high','PP'),('K','PP')]


def matrices(vals,linear):
    p,q,t,r=vals.T
    def model(a,c):
        return u.affine(a,c) if linear else u.a.base(np.exp(a),(c-a)/u.a.L)
    k=(t-p)-(r-q)
    total=model(t,r)
    extra=k[:,None]/.05 if linear else u.a.addition(k,total)
    return [total,model(p,q),np.c_[total,extra],model(1.5*p-.5*t,q)]


def gains(eta,target):
    risk=b.f.losses(eta,target).mean(axis=0)
    return {m+'_vs_'+base:1000.*(risk[NAMES.index(base),0]-risk[NAMES.index(m),0])
            for m,base in TRIALS}


def one(sample,rep):
    y,z=u.draw(sample,rep)
    out=[]
    for case in u.CASES:
        vals,mask,_,_=u.data(sample,z,case)
        for basis in ['linear','flex']:
            mat=matrices(vals[mask],basis=='linear')
            keep=np.ones(mask.sum(),bool)
            pred,_=b.f.predict(mat,y[mask],sample.fold[mask],keep)
            for tag,target in [('draw',y),('prob',sample.prob)]:
                result=gains(pred,target[mask])
                out.append(dict(rep=rep,case=case,basis=basis,labels=tag,n=len(pred),**result))
    if (rep+1)%8==0:
        print('replicate',rep+1,flush=True)
    return out


def run():
    sample=u.parent()
    with ThreadPoolExecutor(max_workers=3) as pool:
        results=list(pool.map(lambda j:one(sample,j),range(u.NREPS)))
    records=[r for run in results for r in run]
    u.save('cv',records)
    tab=pd.DataFrame(records)
    out=[]
    ref=pd.read_csv(b.ROOT/'results/racs_peak_main.csv')
    for (case,basis,tag),part in tab.groupby(['case','basis','labels'],sort=False):
        np.testing.assert_array_equal(part.rep,np.arange(u.NREPS))
        for m,base in TRIALS:
            key=m+'_vs_'+base
            values=part[key].values
            row=dict(case=case,basis=basis,labels=tag,term=key,count=len(values),
                   mean=values.mean(),se=values.std(ddof=1)/np.sqrt(len(values)),
                   q05=np.quantile(values,.05),q50=np.median(values),
                   q95=np.quantile(values,.95),positive=(values>0).sum())
            if base=='TT' and m in ['K','PP']:
                k='color' if m=='K' else 'peak'
                match=ref[(ref.area=='north')&(ref.base=='total')&(ref.model==k)&
                          (ref.score=='log')&(ref.band=='all')]
                row.update(reference=match.value.item(),above=(values>=match.value.item()).sum())
            out.append(row)
    u.save('cv_summary',out)
    t=pd.DataFrame(out)
    print(t[(t.basis=='flex')&(t.labels=='prob')].pivot(index='case',columns='term',
             values='mean').round(4).to_string())


if __name__=='__main__':
    run()
