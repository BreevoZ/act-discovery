"""Z18c. Residual optical associations, leverage and paired changes to the ACT fit."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import magnitude_selection_data as s
from .shift_stream import max_test
from .compact import write_csv

OUT=s.v.d.OUT
SEED=518271


def moments(raw,den):
    d=den.sum(axis=0)
    value=raw.sum(axis=0)/d
    return value,(raw-den*value)/d


def error(a):
    return np.sqrt((a**2).sum(axis=0)*len(a)/(len(a)-1))


def marks(z,mode,den,tables):
    y,sc=moments(z['marks'],den[:,:,None])
    e=error(sc)
    # Inference is confined to the original matched fit. Adjusted residual
    # associations can be zero by design, in which case t is undefined.
    eligible=(e[0]>1.e-12)
    raw=z['raw'].sum(axis=0)/z['support'][:,0].sum()
    sd=np.sqrt(np.maximum(0.,raw[1]-raw[0]**2))
    largest=abs(z['marks'][:,-1]).max(axis=0)
    limit=5.e-7*(1.+np.sqrt(raw[1]))
    if np.any(largest>limit):
        raise ArithmeticError(('unremoved optical marks',np.array(s.MARKS)[largest>limit]))
    t=y[0,eligible]/e[0,eligible]
    adj,limits=max_test(sc[:,0,eligible]/e[0,eligible],t,65535,SEED)
    pp=np.full(len(sd),np.nan)
    pp[eligible]=adj
    k=np.flatnonzero(eligible)[np.argmax(abs(t))]  # Resolve Monte Carlo floor ties by |t|.
    tables['max'].append(dict(mode=mode,tests=eligible.sum(),mark=s.MARKS[k],max_t=abs(t).max(),
                              p=pp[k],q95=limits[2],peak_unremoved=largest.max()))
    for j,mark in enumerate(s.MARKS):
        info=dict(mode=mode,mark=mark,mean=raw[0,j],sd=sd[j],max_p=pp[j])
        if eligible[j]:
            info['t']=y[0,j]/e[0,j]
            info['p']=2.*student.sf(abs(info['t']),len(sc)-1)
            if sd[j]>1.e-12:
                info['standardized']=y[0,j]/sd[j]
        for i,key in enumerate(s.MODELS):
            info[key]=y[i,j]
            info[key+'_se']=e[i,j]
        tables['marks'].append(info)


def summarize(z,mode,tables):
    den=z['gram'].diagonal(axis1=1,axis2=2)
    D=den.sum(axis=0)
    f=z['support'][:,1]
    for i,name in enumerate(s.MODELS):
        a,b=z['bias'][:,i].sum(axis=0)/D[i]
        tables['support'].append(dict(mode=mode,model=name,exposure=D[i],retained=D[i]/D[0],
            effective=D[i]**2/(den[:,i]@den[:,i]),peak=den[:,i].max()/D[i],regions=len(den),
            active=(den[:,i]>0).sum(),free=f.sum(),rank=z['ranks'][:,i].sum(),
            loss=(z['ranks'][:,i].sum()/f.sum()),unit_even=a,unit_z=b))
    marks(z,mode,den,tables)
    return moments(z['total'],den[:,:,None,None])


def compare(mode,x,tables):
    names=['slope','change']
    y,sc=x
    for j,(a,c) in enumerate([(y,sc),(y-y[0],sc-sc[:,:1])]):
        se=error(c)
        for i,model in enumerate(s.MODELS):
            if i==0 and j:
                continue
            for k,field in enumerate(s.SKY):
                for r,radius in enumerate(s.v.d.RADII[:2]):
                    mu=a[i,k,r]
                    err=se[i,k,r]
                    t=mu/err
                    tables['values'].append(dict(mode=mode,kind=names[j],model=model,field=field,
                        radius=radius,value=mu,se=err,t=t,p=2.*student.sf(abs(t),len(c)-1)))


def check(table):
    prior=pd.read_csv(OUT/'velocity_magnitude_values.csv')
    cols=['mode','field','radius']
    ref=prior[(prior.tag==s.TAG)&(prior.method=='matched')&prior.variant.isin(s.MODES)
              &(prior.radius<=2.1)&prior.field.isin(s.SKY)].rename(columns={'variant':'mode'})
    fit=table[table['mode'].isin(s.MODES)&(table.model=='matched')&(table.kind=='slope')]
    a=ref.set_index(cols).sort_index()
    b=fit.set_index(cols).sort_index()
    if not a.index.equals(b.index):
        raise ValueError('missing match')
    np.testing.assert_allclose(a[['value','se']].values,b[['value','se']].values,atol=1.e-11,rtol=1.e-9)


def run():
    data=dict(s.collect())
    tables={key:[] for key in ['support','marks','values','max']}
    for z in data.values():
        np.testing.assert_array_equal(z['block'],data['main']['block'])
    estimates={k:summarize(z,k,tables) for k,z in data.items()}
    for name,a,b in [('high_low','high','low'),('strict_main','strict','main')]:
        estimates[name]=tuple(u-v for u,v in zip(estimates[a],estimates[b]))
    for k,x in estimates.items():
        compare(k,x,tables)
    t=pd.DataFrame(tables['values'])
    check(t)
    print(pd.DataFrame(tables['max']).to_string(index=False))
    print(t[(t['mode']=='main')&(t.radius==1.5)&(t.field=='B')].to_string(index=False))
    for k,rows in tables.items():
        write_csv(OUT/f'magnitude_selection_{k}.csv',pd.DataFrame(rows))


if __name__=='__main__':
    run()
