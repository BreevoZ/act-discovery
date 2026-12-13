"""Z24e. Regional sign-bias and foreground tolerance of the four ACT analyses."""
import numpy as np
import pandas as pd
from . import even_sign_central as c,sign_limit as l
from .compact import write_csv
from .inference import group_sum,holm

OUT=c.OUT
LIMITS=[(0.,0.),(.1,0.),(.3,0.),(0.,.0005),(.1,.0005)]


def coordinates(tag,block):
    for w,o in c.S.off.GEO:
        yield 'grid',w,o,c.S.off.merge_blocks(block,w,o)
    if tag=='Z24':
        frame=c.frame('even_gaussian_grids')
        np.testing.assert_array_equal(frame.block,block)
        yield 'balanced',36.,0.,frame.balanced.values


def nuisance_cost(block):
    t=c.frame('even_bound_regions')
    v=c.frame('even_bound_design')
    key=v.penalty[v.chosen].item()
    sel=t[t.penalty==key]
    np.testing.assert_array_equal(sel.block,block)
    return sel[['transport','angular']].values


def outcomes(x,parameters=l.GAMMA,bits=l.BITS):
    if x.ndim!=2 or x.shape[1]!=4 or not np.isfinite(x).all():
        raise ValueError('family')
    p=np.stack([l.limit(row,parameters,bits) for row in x.T],axis=2)
    adjusted=np.array([[holm(v) for v in level] for level in p])
    if np.any(adjusted[0]>adjusted[1]+1.e-12):
        raise ArithmeticError('nonmonotone multiplicity adjustment')
    return p,adjusted


def compute(tag):
    (block,y,d,names),_=c.reference(tag)
    cost=nuisance_cost(block) if tag=='Z24' else np.zeros((len(block),2))
    for sky,width,offset,h in coordinates(tag,block):
        for L,K in LIMITS if tag=='Z24' else LIMITS[:1]:
            cap=cost@np.array([L,K])
            x=group_sum(y-cap[:,None],h)
            p,q=outcomes(x)
            if sky=='grid' and width==6. and tag=='Z24' and K==L==0.:
                coarse=outcomes(x,bits=l.BITS-3)[0]
                if np.any(coarse[0]>p[0]+1.e-11) or np.any(coarse[1]<p[1]-1.e-11):
                    raise ArithmeticError('grid refinement')
            bits=l.BITS
            while np.any((q[0]<=.05)&(q[1]>.05)) and bits<22:
                bits+=2
                higher,narrow=outcomes(x,bits=bits)
                if np.any(higher[0]<p[0]-1.e-10) or np.any(higher[1]>p[1]+1.e-10):
                    raise ArithmeticError('refined threshold bracket')
                p,q=higher,narrow
            for j,(name,field,rad) in enumerate(names):
                for k,gamma in enumerate(l.GAMMA):
                    yield dict(family=tag,name=name,field=field,radius=rad,sky=sky,width=width,offset=offset,
                        regions=len(x),exact=len(x)<=l.EXACT,bits=bits if len(x)>l.EXACT else 0,L=L,K=K,gamma=gamma,positive=gamma/(1.+gamma),
                        value=y[:,j].sum()/d[:,j].sum(),bias=cap.sum()/d[:,j].sum(),
                        lower=p[0,k,j],upper=p[1,k,j],adj_low=q[0,k,j],adj_high=q[1,k,j])


def validate(t):
    ref=c.frame('even_sign_central')
    sub=t[(t.L==0.)&(t.K==0.)&(t.gamma==1)&(t.sky=='grid')]
    keys=['family','name','field','radius','width','offset']
    match=sub.merge(ref[keys+['numerator','draws','exact']],on=keys,suffixes=('','_prior'),validate='one_to_one')
    if len(match)!=len(ref):
        raise ValueError('missing reference')
    p=match.numerator
    delta=np.maximum(0.,np.maximum(p-match.upper,match.lower-p))
    err=np.sqrt(p*(1.-p)/match.draws)
    tolerance=np.where(match.exact_prior,1.e-10,6.*err+6./match.draws)
    if (delta>tolerance).any():
        raise ArithmeticError('raw sign calibration')
    print('rechecked',len(match),'native and merged numerator tests, maximum interval',
          (t.upper-t.lower).max(),flush=True)


def run():
    rows=[]
    for tag in c.TAGS:
        rows.extend(compute(tag))
        print('sign bounds',tag,'complete',flush=True)
    a=pd.DataFrame(rows)
    validate(a)
    write_csv(OUT/'even_sign_bias.csv',a)
    t=a[(a.width==6.)&(a.field=='B')&(a.radius==1.5)]
    print(t.pivot(index=['family','name','K','L'],columns='gamma',values='adj_high').round(6).to_string())


if __name__=='__main__':
    run()
