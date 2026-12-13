"""Z7b. Separate the amount of reweighting from the contrast per unit moved."""
import numpy as np
import pandas as pd
from . import depth_contrast as dc, transfer_weight as tw
from .compact import write_csv

OUT=tw.OUT
TITLES=['raw_A','raw_B','ratio_A','ratio_B','raw_difference','ratio_difference',
        'change_amount','change_response']


def decomposition(x):
    """x has leading dimensions for sky and statistic, followed by field."""
    a,b,q,g=[x[:,k] for k in range(4)]
    u,v=a/q,b/g
    return np.stack([a,b,u,v,a-b,u-v,(q-g)*(u+v)/2,(u-v)*(q+g)/2],axis=1)


def evaluate(mass, xa, xb, qa, qb):
    """Ratio influence including both normalizers and their covariance."""
    if (mass<=0).any() or (qa<0).any() or (qb<0).any():
        raise ValueError('invalid regional inputs')
    w = mass/mass.sum()
    a,b = [np.broadcast_to(q[:,None],xa.shape) for q in (qa,qb)]
    x = np.stack([xa,xb,a,b],axis=1)
    z = np.einsum('i,ijk->jk',w,x)
    h = w[:,None,None]*(x-z)
    deleted = z-h/(1.-w[:,None,None])
    if (deleted[:,2:]<=0).any():
        raise ValueError('unsupported leave-one normalization')
    y = decomposition(z[None])[0]
    # Complex steps apply the chain rule to every block simultaneously.
    S = decomposition(z[None]+1j*1.e-20*h).imag/1.e-20
    j = decomposition(deleted)
    for v in (y[None],S,j):
        np.testing.assert_allclose(v[:,4],v[:,6]+v[:,7],atol=3.e-13,rtol=5.e-11)
    np.testing.assert_allclose(S.sum(axis=0),0.,atol=1.e-11)
    return y,S,j


def matched_effect(p,fields,key='gain'):
    """Common amount transferred within each pair, fixed across the two arms."""
    a = p['Amark_'+key].values
    b = p['Bmark_'+key].values
    keep = (a>1.e-12)&(b>1.e-12)
    w = p.weight.values[keep]*np.minimum(a[keep],b[keep])
    x,y = [p[[arm+'mark_'+k for k in fields]].values[keep] for arm in ('A','B')]
    diff = x/a[keep,None]-y/b[keep,None]
    block,i = np.unique(p.block.values[keep],return_inverse=True)
    mass = np.bincount(i,w)
    z = np.zeros((len(block),len(fields)))
    np.add.at(z,i,w[:,None]*diff)
    return block,mass,dc.regions.location(z/mass[:,None],mass)


def analyze(manifest,table):
    rows=[]
    support=[]
    summaries=[]
    truth=pd.read_csv(OUT/'depth_contrasts.csv')
    for foot in tw.rl.FOOT:
        d,fields=tw.rl.read(manifest,foot)
        d=tw.combine(d,table,foot)
        sky=list(tw.rl.CHANNELS[foot])
        if foot=='external':
            for k,s in [('MV_plus',1.),('MV_minus',-1.)]:
                d[k]=d['MV_low']+s*d['MV_mf']
                sky.append(k)
        observables=sky+tw.MEASURES
        for tag in ['elg','lrg']:
            p=dc.matched(d,tag,observables)
            block,mass,arms=dc.reduce_pairs(p,observables)
            meta=dict(footprint=foot,tag=tag)
            maps={}
            stats={}
            for arm in ['A','B']:
                v=pd.DataFrame(arms[arm]['M'],columns=observables)
                np.testing.assert_allclose(v['count'],1.)
                maps[arm]=v[sky].values
                stats[arm]=v[tw.MEASURES]
                summaries.append(v.rename(columns=str.lower).assign(arm=arm,block=block,mass=mass,**meta))
                level,H,J=dc.regions.location(stats[arm].values,mass)
                for row in dc.regions.measure(dict(**meta,arm=arm),tw.MEASURES,level,H,block,J,False):
                    support.append(row)
            for key in ['gain','energy']:
                a,b = [stats[arm][key].values for arm in ['A','B']]
                y,h,j=evaluate(mass,maps['A'],maps['B'],a,b)
                for k,label in enumerate(TITLES):
                    base=dict(**meta,scale=key,term=label)
                    if label=='raw_difference':
                        t=truth[(truth.footprint==foot)&(truth.tag==tag)&(truth.arm=='AB')&
                                (truth.metric=='M')&(truth.variant=='main')&(truth.width==6)]
                        common=[f for f in sky if f in set(t.field)]
                        np.testing.assert_allclose(t.set_index('field').loc[common].value.values,
                            y[k,:len(common)],atol=1.e-12)
                    geo=(label=='ratio_difference')
                    for row in dc.regions.measure(base,sky,y[k],h[:,k],block,j[:,k],geo):
                        if row['width']==6 or row['field']==sky[0]:
                            rows.append(row)
                bb,mm,(z,t,l)=matched_effect(p,sky,key)
                alt=dict(**meta,scale=key,term='equal_transfer')
                rows.extend(dc.regions.measure(alt,sky,z,t,bb,l,False))
    tab=pd.DataFrame(rows)
    mask=(tab.width==6)&(tab.term=='ratio_difference')&(tab.scale=='gain')&tab.field.isin(['mv_low','MV_low'])
    if mask.sum()!=4 or tab.p[mask].isna().any():
        raise ValueError('Z7b family')
    tab.loc[mask,'holm']=dc.holm(tab.p[mask].values)
    return tab,pd.DataFrame(support),pd.concat(summaries,ignore_index=True)


def main():
    a,s,c = analyze(*tw.run())
    for name,d in [('effects',a),('support',s),('cells',c)]:
        write_csv(OUT/('transfer_'+name+'.csv'),d)
    print(s.pivot(index=['footprint','tag','arm'],columns='field',values='value').round(4).to_string())
    sel=(a.width==6)&a.field.isin(['mv_low','MV_low'])&(a.scale=='gain')
    print(a.loc[sel,['footprint','tag','term','value','se','t','holm']].to_string(index=False))


if __name__=='__main__':
    main()
