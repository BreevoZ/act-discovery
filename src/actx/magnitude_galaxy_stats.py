"""Information recovery and matched paired tests after individual-level balancing."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import magnitude_galaxy_data as gd,magnitude_selection as ms
from .compact import write_csv
from .cmass_moments import merge_blocks
from .inference import group_sum,holm

s=gd.s
OUT=ms.OUT


def summarize(mode,z,ref):
    block=z['block']
    b=ref['gram'].diagonal(axis1=1,axis2=2)
    den=z['den']
    D=den.sum(axis=0)
    n=den.shape[1]
    B=b.sum(axis=0)
    increment=z['increment']
    if not np.all(D>B):
        raise ArithmeticError('no increment')
    support=[]
    for i,model in enumerate(s.MODELS):
        a,c=z['bias'][:,i].sum(axis=0)/D[i]
        support.append(dict(mode=mode,model=model,spectra=z['support'][:,0].sum(),
            free=z['support'][:,1].sum(),rank=z['ranks'][:,i].sum(),regions=len(block),
            active=(den[:,i]>0.).sum(),exposure=D[i],bin_exposure=B[i],ratio=D[i]/B[0],
            gain=D[i]/B[i],increment=increment[:,i].sum(),effective=D[i]**2/(den[:,i]@den[:,i]),
            peak=den[:,i].max()/D[i],unit_even=a,unit_z=c))
    g,sc=ms.moments(z['total'],den[:,:,None,None])
    u,bc=ms.moments(ref['total'],b[:,:,None,None])
    add,ac=ms.moments(z['total']-ref['total'],increment[:,:,None,None])
    np.testing.assert_allclose(g*D[:,None,None],u*B[:,None,None]+add*(D-B)[:,None,None],atol=1.e-6)
    rows=[]
    reg=[]
    for label,a,e in [('galaxy',g,sc),('bin',u,bc),('extra',add,ac),('bin_galaxy',u-g,bc-sc),
                      ('galaxy_change',g-g[:1],sc-sc[:,:1]),('bin_change',u-u[:1],bc-bc[:,:1])]:
        for width in [6.,18.]:
            h=merge_blocks(block,width,0.)
            raw=group_sum(e,h)
            se=ms.error(raw)
            for i in range(n):
                if not i and label.endswith('change'):
                    continue
                for k,field in enumerate(s.SKY):
                    for j,r in enumerate(s.v.d.RADII[:2]):
                        y=a[i,k,j]
                        err=se[i,k,j]
                        stat=y/err
                        rows.append(dict(mode=mode,kind=label,model=s.MODELS[i],field=field,
                            radius=r,width=width,regions=len(raw),value=y,se=err,t=stat,
                            p=2.*student.sf(abs(stat),len(raw)-1),upper=student.sf(stat,len(raw)-1)))
        if label in ('galaxy','galaxy_change'):
            for i in [0,1,n-1]:
                if not i and label.endswith('change'):
                    continue
                for j,k in enumerate(block):
                    info=dict(mode=mode,kind=label,model=s.MODELS[i],block=k,exposure=den[j,i])
                    for t,field in enumerate(s.SKY[:2]):
                        for r,radius in enumerate(s.v.d.RADII[:2]):
                            info[field+'_'+str(radius)]=e[j,i,t,r]
                    reg.append(info)
    return support,rows,reg


def run():
    tabs=[summarize(*args) for args in gd.collect()]
    support,t,reg=(pd.DataFrame([a for rows in values for a in rows]) for values in zip(*tabs))
    focus=(t['mode']=='main')&(t.field=='B')&(t.radius==1.5)
    for width in [6,18]:
        mask=focus&(t.kind=='galaxy_change')&t.model.isin(['redshift','all'])&(t.width==width)
        if mask.sum()!=2:
            raise ValueError('prediction set')
        t.loc[mask,'adjusted']=holm(t.loc[mask,'p'].values)
    print(support.loc[support['mode']=='main',['model','ratio','gain','unit_even','unit_z']].to_string(index=False))
    print(t[focus&(t.width==6)&(t.kind.isin(['galaxy','galaxy_change','extra']))].round(6).to_string(index=False))
    for key,x in [('support',support),('values',t),('regions',reg)]:
        write_csv(OUT/f'magnitude_galaxy_{key}.csv',x)


if __name__=='__main__':
    run()
