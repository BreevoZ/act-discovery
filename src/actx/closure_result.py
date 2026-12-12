"""Evaluate protocol E, retaining all frequencies and the original high-variance statistic."""
import numpy as np
import pandas as pd
from .closure import K,MMAX,plane,product,corrected
from .closure_calibration import terms,skies,simulated,noise_prediction
from .fetch import DERIVED,ROOT
from .inject import fit
from .measure import read_sample,load,ring_data,sky_blocks
from .inference import group_sum,ratio_se,random_sign_p,summarize
from .photons import centers
from .paired import usable

J=list(K).index(3.0)


def extract(b,key='y',pos='xfit'):
    a=centers(b,pos)
    if pos=='xfit':
        ok=np.ones(len(a),bool)
    else:
        ok=usable(a,pos)
    output=[]
    for start in range(0,len(a),128):
        t=a[ok].iloc[start:start+128]
        if t.empty:
            continue
        c=ring_data(key,t.cra.values,t.cdec.values,t.theta.values,maximum=MMAX)
        output.append(plane(c))
    target=np.concatenate(output)
    assert np.isfinite(target).all() and len(target)==ok.sum()
    return ok,target


def evaluate(target,g,ok):
    raw,correct=[],[]
    for start in range(0,len(target),100):
        s=slice(start,start+100)
        raw.append(product(target[s]))
        correct.append(corrected(target[s],g[:,s],ok[:,s]))
    return np.concatenate(raw),np.concatenate(correct)


def calibration(b,amp,g,ok):
    f=simulated(b,amp,.01,.08)
    w,p=terms(b)
    t=(product(f)*p[:,None].conj()).real
    base=np.load(DERIVED/'closure_cal_corrected.npz')
    assert np.allclose(base['w'],w)
    v_plus=np.nanvar(base['v'],axis=0,ddof=1)
    v_minus=noise_prediction(b,f.conj(),g,ok,save=False)['variances_corrected']
    v=.5*(v_plus+v_minus)
    w0=t/(v+5*t*t)
    assert np.all(w0[:,J]>0)
    return w,p,t,w0


def main():
    a=read_sample()
    amp,_,_=fit(a,load('y',a))
    gg,valid=skies(a)
    use=valid.sum(axis=0)>=8
    b=a[use]
    g,ok=gg[:,use],valid[:,use]
    w,p,t,optimal=calibration(b,amp,g,ok)
    print('Calibrated weights',flush=True)
    all_ok,target=extract(b)
    raw,correct=evaluate(target,g,ok)
    rows=[]
    def record(variant,d,weights,idx=all_ok,j=J,primary=False,blocks=None):
        if blocks is None:
            blocks=b.block.values
        z=d[:,j]*p[idx].conj()
        norm=t[idx,j]
        sel=weights[idx]
        block=blocks[idx]
        y=summarize(z.real,sel,block,denom=norm,draws=9999 if primary else 0)
        cross,e=ratio_se(sel*z.imag,sel*norm,block)
        sn=sel*norm
        info=dict(variant=variant,k=K[j],**y,cross=cross,cross_se=e,
                  metric=np.average(z.real,weights=sel),unit=np.average(norm,weights=sel),
                  signal_neff=sn.sum()**2/(sn@sn),max_model_share=sn.max()/sn.sum())
        if primary:
            info['p']=random_sign_p(group_sum(sel*z.real,block),199999,seed=10675)
            print(info,flush=True)
        rows.append(info)
    stable=optimal[:,J]
    record('corrected',correct,stable,primary=True)
    record('raw',raw,stable)
    record('B_weight_corrected',correct,w)
    record('B_weight_raw',raw,w)
    record('uniform',correct,np.ones_like(w))
    for j in range(len(K)):
        if j!=J:
            record('spectrum',correct,stable,j=j)
    for deg in [3,10,16,24]:
        blocks=sky_blocks(b.RA_XFIT.values,b.DEC_XFIT.values,width=deg)
        record('blocks_'+str(deg),correct,stable,blocks=blocks)
    rank=np.argsort(-np.abs(stable*(correct[:,J]*p.conj()).real))
    for n in [1,5,10,20]:
        idx=np.ones(len(b),bool)
        idx[rank[:n]]=False
        record('remove_'+str(n),correct[idx],stable,idx)
    for label,idx in [('resolved',b.theta.values>=5),('small',b.theta.values<5),
                      ('dev',~b.holdout.values),('test',b.holdout.values),
                      ('bright',b.CTS500.values>=200),('faint',b.CTS500.values<200)]:
        record(label,correct[idx],stable,idx)
    np.savez(DERIVED/'closure_result.npz',detuid=np.asarray(b.DETUID,dtype=str),t=t,p=p,weight=stable,
             c=correct,raw=raw,k=K)
    for key,pos in [('y4','xfit'),('cib','xfit'),('y','detect'),('y','opt')]:
        idx,new=extract(b,key,pos)
        rv,cv=evaluate(new,g[:,idx],ok[:,idx])
        label=key+'_'+pos
        # Use raw values here. The local noise bank belongs to the baseline release.
        record(label+'_raw',rv,stable,idx)
        if key=='y':
            record(label+'_corrected',cv,stable,idx)
        print(label,'done',flush=True)
    out=pd.DataFrame(rows)
    out.to_csv(ROOT/'results/closure.csv',index=False,float_format='%.10g')
    print(out[['variant','k','n','mean','se','cross','cross_se','signal_neff']].round(4).to_string(index=False))


if __name__=='__main__':
    main()
