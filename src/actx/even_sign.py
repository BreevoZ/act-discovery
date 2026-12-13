"""Z24c. Family tests with exact signs under a joint sky symmetry null."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import even_offset_stats as off
from .inference import group_sum
from .compact import write_csv

DRAWS=65535
SEED=328712
EXACT=18
BATCH=512
OUT=off.d.OUT


def controls(data):
    """One numerator/exposure pair per regional group and member of the family."""
    nums=[]
    den=[]
    keys=[]
    for j,(mask,mode) in enumerate(off.d.CASES):
        d,y,_=off.design(data,j,mode)
        for kind,name,c in off.contrasts(mode):
            if kind!='control':
                continue
            u=np.einsum('j,ijrf->irf',c,y)
            for r,radius in enumerate(off.d.RADII):
                for f,field in enumerate(off.d.FIELDS):
                    keys.append(dict(mask=mask,mode=mode,name=name,radius=radius,field=field))
                    nums.append(u[:,r,f])
                    den.append(d)
    if len(keys)!=160:
        raise ValueError('displaced family')
    return np.column_stack(nums),np.column_stack(den),pd.DataFrame(keys)


@dataclass
class Family:
    scores: np.ndarray
    exposures: np.ndarray

    def __post_init__(self):
        y=np.ascontiguousarray(self.scores,dtype=float)
        x=np.ascontiguousarray(self.exposures,dtype=float)
        if (y.ndim!=2 or y.shape!=x.shape or not np.isfinite([x,y]).all() or
                (x<0.).any() or (y[x==0.]!=0.).any()):
            raise ValueError('raw scores')
        self.n=(x>0.).sum(axis=0)
        if np.any(self.n<3) or np.any((y*y).sum(axis=0)<=0.):
            raise ValueError('sample size')
        self.m,self.p=y.shape
        self.y=y/x.sum(axis=0)
        self.d=x/x.sum(axis=0)
        self.scale=self.n/(self.n-1.)
        self.dd=(self.d*self.d).sum(axis=0)
        self.yy=(self.y*self.y).sum(axis=0)
        self.dy=self.d*self.y

    def stats(self,signs):
        """Studentized mean with variance refitted for each column and each draw."""
        if signs.ndim!=2 or signs.shape[1]!=self.m:
            raise ValueError('groups')
        est=signs@self.y
        cross=signs@self.dy
        v=self.yy-2.*est*cross+est**2*self.dd
        if (v<=0.).any():
            raise ArithmeticError('degenerate orbit')
        return est/np.sqrt(v*self.scale),est/np.sqrt(self.yy)

    def centered(self,signs):
        """Original fixed-denominator local reference for one dataset."""
        a=signs[:,None]*self.y
        x=a-a.sum(axis=0)*self.d
        return x/(np.linalg.norm(x,axis=0)*np.sqrt(self.scale))


def signs(m,draws,seed):
    if not 1<=m<10000 or draws<=0:
        raise ValueError('signs')
    if m<=EXACT:
        for first in range(0,2**(m-1),BATCH):
            code=np.arange(first,min(first+BATCH,2**(m-1)))[:,None]
            yield 1.-2.*((code>>np.arange(m))&1)
    else:
        rng=np.random.default_rng(seed)
        for first in range(0,draws,BATCH):
            yield 2.*rng.integers(0,2,(min(draws-first,BATCH),m),dtype=np.int8)-1.


def tail(ref,observed,exact):
    """Tie-inclusive p, counting identity once or adding it for random samples."""
    ordered=np.sort(np.asarray(ref))
    shift=int(not exact)
    obs=np.asarray(observed)
    count=len(ref)-np.searchsorted(ordered,obs-1.e-11*(1.+abs(obs)),side='left')
    return (count+shift)/(len(ref)+shift)


def orbit(family,draws=DRAWS,seed=SEED):
    maxt=[]
    maxu=[]
    hp=[]
    cut=student.isf(.025/family.p,family.n-1)
    for signs0 in signs(family.m,draws,seed):
        t,u=family.stats(signs0)
        maxt.append(abs(t).max(axis=1))
        maxu.append(abs(u).max(axis=1))
        hp.append((abs(t)>=cut).any(axis=1))
    a,b,c=map(np.concatenate,[maxt,maxu,hp])
    return dict(t=a,raw=b,bonferroni=c,exact=family.m<=EXACT)


def grid(block,y,d,width,offset):
    g=off.merge_blocks(block,width,offset)
    return Family(group_sum(y,g),group_sum(d,g))


def evaluate(family,keys,width,offset,old):
    t,u=(np.ravel(v) for v in family.stats(np.ones((1,family.m))))
    chk=old[(old.width==width)&(old.offset==offset)&(old.kind=='control')].reset_index(drop=True)
    for name in keys:
        np.testing.assert_array_equal(keys[name].to_numpy(),chk[name].to_numpy())
    np.testing.assert_allclose(chk.t,t,atol=1.e-10)
    first,q=off.max_test(family.centered(np.ones(family.m)),t,
                     off.DRAWS if width==6 else 16383,off.SEED)
    np.testing.assert_allclose(first,chk.max_p,atol=1.e-10)
    sim=orbit(family,seed=SEED+int(100*width+offset))
    exact=sim['exact']
    table=keys.copy()
    info=dict(width=width,offset=offset,regions=family.m,exact=exact,draws=len(sim['t']))
    for k,v in info.items():
        table[k]=v
    table['active']=family.n
    table['t']=t
    table['raw']=u
    table['ceiling']=np.sqrt(family.n-1)
    table['fixed']=first
    table['refit']=tail(sim['t'],abs(t),exact)
    table['sign_score']=tail(sim['raw'],abs(u),exact)
    table['bonferroni']=np.minimum(1.,student.sf(abs(t),family.n-1)*2*len(t))
    table['refit_grids']=np.minimum(1.,len(off.GEO)*table.refit)
    table['score_grids']=np.minimum(1.,len(off.GEO)*table.sign_score)
    top=table.iloc[np.argmax(abs(t))]
    info.update({k:top[k] for k in keys})
    info.update(t=top.t,raw=top.raw,fixed=top.fixed,refit=top.refit,raw_for_top=top.sign_score,
                raw_family=table.sign_score.min(),bonferroni=top.bonferroni,
                refit_grids=top.refit_grids,score_grids=table.score_grids.min(),
                fixed_95=q[2],refit_95=np.quantile(sim['t'],.95),raw_95=np.quantile(sim['raw'],.95),
                bonf_size=sim['bonferroni'].mean())
    return table,info


def run():
    data=off.d.collect()
    old=pd.read_csv(OUT/'even_offsets_values.csv')
    y,d,keys=controls(data)
    values=[]
    records=[]
    for w,o in off.GEO:
        fam=grid(data['block'],y,d,w,o)
        t,row=evaluate(fam,keys,w,o,old)
        values.append(t)
        records.append(row)
    t=pd.DataFrame(records)
    print(t[['width','offset','regions','exact','draws','t','fixed','refit','raw_family',
             'bonferroni','refit_grids','fixed_95','refit_95','bonf_size']].round(6).to_string(index=False))
    write_csv(OUT/'even_sign_grids.csv',t)
    write_csv(OUT/'even_sign_family.csv',pd.concat(values,ignore_index=True))


if __name__=='__main__':
    run()
