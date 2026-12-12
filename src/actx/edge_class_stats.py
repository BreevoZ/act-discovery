"""W3d. Decompose angular cross-power and propagate uncertainty in the selected shape changes."""
import numpy as np
import pandas as pd
from .edge_estimate import fields,estimate,SETS,OUT
from .edge_classes import archive,SCALES,FILTERS
from .edge_robust import KEYS,diff,covariance
from .edge_profile import vector,shape

TERMS=['rr','re','ee']


def conditional(f,v):
    z=[]
    for j in range(len(SCALES)):
        a,_,valid,_=estimate(f,'main',FILTERS[:,j])
        assert valid.all()
        z.append(a)
    y=np.stack(z,axis=1)
    mu,r=v[...,0],v[...,1]
    return dict(observed=y,expected=mu,excess=y-mu,residual=r,mixed=y-mu-r)


def describe(y,n):
    m,v=vector(y,n/n.sum())
    rec={}
    for j,key in enumerate(TERMS):
        rec.update({key:m[j],key+'_se':np.sqrt(covariance(v[:,j]))})
    if m[0]>0. and m[2]>0.:
        for name in ['rho','beta']:
            a,g=shape(m,v)[name]
            rec.update({name:a,name+'_se':np.sqrt(covariance(g))})
    return rec


def selected(v,n,tag):
    ix=[SCALES.index(k) for k in KEYS[tag]]
    return diff(v[:,ix],n)


def main():
    rows=[]
    pairs=[]
    cover=[]
    for tag in SETS:
        f=fields(tag)
        for label in (['kind','simple'] if tag=='eboss' else ['kind']):
            with np.load(archive(tag,label)) as z:
                np.testing.assert_equal(z['block'],f['block'])
                np.testing.assert_equal(z['n'],f['n'])
                np.testing.assert_equal(z['scales'],SCALES)
                vals=z['values']
                counts=z['counts']
                nc=z['classes']
                power=z['power']
            parts=conditional(f,vals)
            n=f['n']
            ok=np.isfinite(vals).all(axis=(1,2,3))
            u=pd.read_csv(OUT/'pairgraph_coverage.csv')
            c=u[u.survey==tag].set_index('block').loc[f['block']]
            a=c.elg_only.values if tag=='eboss' else c.J.values
            sub=dict(all=ok,high=ok&(a>np.median(a)),low=ok&(a<=np.median(a)),
                     north=ok&(c.north.values>.5),south=ok&(c.north.values<=.5))
            for k in np.flatnonzero(ok):
                rec=dict(survey=tag,classes=label,block=f['block'][k],targets=n[k],
                         red_classes=nc[k,0],elg_classes=nc[k,1],red_power=power[k,0],elg_power=power[k,1],
                         red=counts[k,0].sum(),elg=counts[k,1].sum(),
                         near_rr=parts['expected'][k,1,0],far_rr=parts['expected'][k,-1,0])
                if tag=='eboss':
                    rec['outside']=counts[k,0,2 if label=='kind' else 1]/counts[k,0].sum()
                    rec['elg_only']=a[k]
                cover.append(rec)
            for region,k in sub.items():
                key=dict(survey=tag,classes=label,regions=region)
                if k.sum()<12:
                    continue
                r,h=selected(parts['observed'][k],n[k],tag)
                for name,Y in parts.items():
                    for j,scale in enumerate(SCALES):
                        e=describe(Y[k,j],n[k])
                        rows.append(dict(**key,part=name,scale=scale,groups=k.sum(),targets=n[k].sum(),**e))
                    if name in ('observed','excess','residual'):
                        s,u=selected(Y[k],n[k],tag)
                        pairs.append(dict(**key,part=name,**s,change=s['gap']-r['gap'],
                                        change_se=np.sqrt(covariance(h-u))))
    for name,df in dict(class_parts=rows,class_gap=pairs,class_support=cover).items():
        pd.DataFrame(df).to_csv(OUT/f'pairgraph_{name}.csv',index=False,float_format='%.12g')
    print(pd.DataFrame(pairs).query('regions=="all"')[
            ['survey','classes','part','first','second','gap','se','change','change_se']].round(4).to_string(index=False))


if __name__=='__main__':
    main()
