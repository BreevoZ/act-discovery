"""Z91. Products between independent sets of objects in one pair of fields."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from . import racs_broadening as f

b=f.b
PRIMARY=8.*np.sqrt(2.)
CASES=['main','equal','involved','same_code','different_code','same_band','cross_band','many']
MIN=.05


@dataclass
class Pairs:
    left: np.ndarray
    right: np.ndarray
    weights: np.ndarray
    singles: np.ndarray
    field: np.ndarray


def write(key,records):
    b.write('field_'+key,records)


def group_rates(z,event):
    loc=np.concatenate([e if event else c for e,c in z.members])
    n=z.mass if event else np.array([len(c) for e,c in z.members])
    rep=np.repeat(np.arange(len(n)),n)
    mat=csr_matrix((1./n[rep],(rep,loc)),shape=(len(n),len(z.w)))
    return mat,n


def cosine(z,x,t,formats=None):
    """All pair means without evaluating any individual pair differences."""
    (E,m),(C,n)=formats if formats is not None else (group_rates(z,True),group_rates(z,False))
    v=np.exp(1j*t*x.T)
    u,w=E@v,C@v
    xc=(u*w.conjugate()).real
    cc=(n[:,None]*abs(w)**2-1.)/(n[:,None]-1.)
    return xc.T,cc.T


def normalize(weight,ids):
    return weight/np.bincount(ids,weights=weight)[ids]


def pairs(z,case):
    _,field=np.unique(np.c_[z.tile,z.field],axis=0,return_inverse=True)
    a,c=np.triu_indices(len(z.mass),k=1)
    ok=field[a]==field[c]
    j=np.array([e[0] for e,other in z.members])
    code=z.w.code.values[j]
    band=np.searchsorted(b.EDGES,z.w.F.values[j],side='right')-1
    constraints=dict(same_code=code[a]==code[c],different_code=code[a]!=code[c],
                     same_band=band[a]==band[c],cross_band=band[a]!=band[c],
                     many=(z.mass[a]>=2)&(z.mass[c]>=2))
    if case not in CASES:
        raise ValueError('pair choice')
    if case in constraints:
        ok&=constraints[case]
    i,h=a[ok],c[ok]
    weight=z.mass[i]*z.mass[h]
    single=z.mass.astype(float)
    if case=='equal':
        weight=normalize(weight,field[i])
        single=normalize(single,field)
    if case=='involved':
        single=np.bincount(np.r_[i,h],weights=np.tile(weight,2),minlength=len(z.mass))
    return Pairs(i,h,weight,single,field)


def measures(pair,rates,keep):
    a,c,u,v=rates
    i,j=pair.left,pair.right
    if not np.array_equal(keep[i],keep[j]):
        raise ValueError('partial field omission')
    wp=pair.weights*keep[i]
    ws=pair.singles*keep
    if not wp.sum() or not ws.sum():
        raise ValueError('empty comparison')
    wp=wp/wp.sum()
    ws=ws/ws.sum()
    mean_a,mean_c=a@ws,c@ws
    mean_u,mean_v=u@ws,v@ws
    den=(c[:,i]*c[:,j])@wp
    num=(a[:,i]*a[:,j])@wp
    r=mean_a/np.where(mean_c>MIN,mean_c,np.nan)
    g=mean_u/np.where(mean_v>MIN,mean_v,np.nan)
    q=num/np.where(den>MIN,den,np.nan)
    return dict(Q=q,independent=r*r,shared=g,excess=q-r*r,deficit=g-q,
            separation=g-r*r,r=r,base=mean_c,base2=mean_v,pair_base=den,numerator=num)


def meta(z,p):
    n=np.unique(p.field[p.left])
    involved=np.unique(np.r_[p.left,p.right])
    share=np.bincount(p.field[p.left],weights=p.weights)/p.weights.sum()
    return dict(fields=len(n),cells=len(involved),pairs=len(p.left),events=z.mass[involved].sum(),
           max_share=share.max(),effective=1./(share@share))


def analyze(z,key,out):
    full=np.ones(len(z.mass),bool)
    fmt=group_rates(z,True),group_rates(z,False)
    lr=z.w.lr.values[None,:]
    for mode in [PRIMARY,8.,16.]:
        xa,ca=cosine(z,lr,mode,fmt)
        xb,cb=cosine(z,lr,mode*np.sqrt(2.),fmt)
        values=xa,ca,xb,cb
        # Direct pair list at the same frequencies.
        for k,w in [(mode,(xa,ca)),(mode*np.sqrt(2.),(xb,cb))]:
            for pair,check in zip([z.ec,z.cc],w,strict=True):
                p=b.per_cell(pair,np.cos(k*b.difference(pair,lr[0])))
                np.testing.assert_allclose(check[0],p,atol=1.e-12)
        for case in CASES if mode==PRIMARY else ['main']:
            pair=pairs(z,case)
            info=dict(target=key,case=case,mode=mode)
            if len(np.unique(pair.field[pair.left]))<3:
                out['support'].append(dict(**info,supported=0))
                continue
            out['support'].append(dict(**info,supported=1,**meta(z,pair)))
            obs=measures(pair,values,full)
            bag=[]
            for block,width,offset,region in b.blocks(z):
                ids=np.unique(region)
                deletion=[measures(pair,values,region!=j) for j in ids]
                base=min(float(w[k][0]) for k in ['base','base2','pair_base'] for w in [obs,*deletion])
                prefix=dict(**info,block=block,width=width,offset=offset,regions=len(ids),base_min=base)
                for name,value in obs.items():
                    sample=np.r_[value[0],[w[name][0] for w in deletion]]
                    rec=dict(**prefix,term=name,**f.intervals(sample))
                    bag.append(rec)
                    if case=='main' or name in ['deficit','excess']:
                        out['grid'].append(rec)
                    if case=='main' and mode==PRIMARY and name in ['deficit','excess','separation']:
                        out['delete'].extend(dict(**prefix,term=name,region=r,value=x) for r,x in
                                  zip(ids,sample[1:],strict=True))
            for name,v in obs.items():
                items=[q for q in bag if q['term']==name]
                good=[q for q in items if q['valid']==1]
                minimum=min(q['base_min'] for q in items)
                valid=int(len(good)==len(items) and minimum>MIN)
                primary=int(key!='spt' and mode==PRIMARY and case=='main' and name=='deficit')
                record=dict(**info,term=name,primary=primary,value=v[0],valid=valid,
                       base_min=minimum,grids=len(good))
                if valid:
                    record.update(se=good[0]['se'],max_se=max(q['se'] for q in good),
                          low=min(q['low'] for q in good),high=max(q['high'] for q in good),
                          min_delete=min(q['min_delete'] for q in good),
                          max_delete=max(q['max_delete'] for q in good),
                          min_corrected=min(q['corrected'] for q in good),
                          max_corrected=max(q['corrected'] for q in good))
                out['main'].append(record)


def run():
    w=b.collect()
    out={k:[] for k in ['support','grid','main','delete']}
    for key in b.TARGETS:
        z=b.build(b.select(w,key,'main'))
        analyze(z,key,out)
    for name,rows in out.items():
        write(name,rows)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
