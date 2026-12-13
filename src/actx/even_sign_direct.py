"""Z24d. Independent enumeration via explicit signed numerator and residual arrays."""
from itertools import product,islice
import numpy as np
import pandas as pd
from . import even_sign_transfer as a
from .compact import write_csv

BATCH=64


def direct(y,d):
    m,p=y.shape
    if m>18 or d.shape!=y.shape or not np.isfinite([y,d]).all() or (d<0.).any():
        raise ValueError('small-group inputs')
    n=np.count_nonzero(d,axis=0)
    den=d.sum(axis=0)
    if n.min()<3 or (y[d==0.]!=0.).any():
        raise ValueError('support')
    it=product((1.,-1.),repeat=m-1)
    cells=[]
    high=[]
    best=np.zeros(p,int)
    peak=np.zeros(p,int)
    first=None
    # Fix first sign. The absolute maximum is identical under global reversal.
    while True:
        row=np.array(list(islice(it,BATCH)))
        if not row.size:
            break
        w=np.column_stack([np.ones(len(row)),row])
        values=w[:,:,None]*y
        mean=values.sum(axis=1)/den
        resid=values-mean[:,None,:]*d
        err=np.linalg.norm(resid,axis=1)/den*np.sqrt(n/(n-1.))
        t=abs(mean)/err
        if not np.isfinite(t).all():
            raise ArithmeticError('zero error')
        if first is None:
            first=t[0].copy()
        cells.append(t.max(axis=1))
        high.append((t>np.sqrt(n-1.)).sum(axis=1))
        best+=np.bincount(t.argmax(axis=1),minlength=p)
        peak+=(t>np.sqrt(n-1.)).sum(axis=0)
    return np.concatenate(cells),np.concatenate(high),first,best,peak


def reduce(tag,block,y,x,old):
    h=a.s.off.merge_blocks(block,36.,0.)
    y=np.stack([y[h==k].sum(axis=0) for k in np.unique(h)])
    d=np.stack([x[h==k].sum(axis=0) for k in np.unique(h)])
    scores,above,t,top,peak=direct(y,d)
    cap=np.sqrt(np.count_nonzero(d,axis=0).max()-1.)
    ref=pd.read_csv(a.OUT/'even_sign_transfer.csv')
    prev=ref[(ref.family==tag)&(ref.width==36)].iloc[0]
    p=np.mean(scores>=t.max()-1.e-10)
    np.testing.assert_allclose([prev.refit,prev.ceiling,prev.above_cap,prev.observed,prev.conditional_95],
                 [p,cap,np.mean(scores>cap),t.max(),np.quantile(scores,.95)],atol=1.e-9,rtol=1.e-9)
    return dict(family=tag,groups=len(y),tests=len(t),orbits=len(scores),observed=t.max(),p=p,ceiling=cap,
             minimum=scores.min(),median=np.median(scores),maximum=scores.max(),floor_margin=scores.min()-cap,
             above=np.mean(scores>cap),local_above=np.mean(above>0),median_local=np.median(above),
             different_maxima=(top>0).sum(),largest_share=top.max()/top.sum(),
             individual_max=(peak/len(scores)).max())


def run():
    out=[]
    for tag in ['Z24','Z5','Z18','Z19','Z1']:
        result=reduce(tag,*a.family(tag))
        print(result,flush=True)
        out.append(result)
    write_csv(a.OUT/'even_sign_direct.csv',pd.DataFrame(out))


if __name__=='__main__':
    run()
