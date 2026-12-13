"""Z24d. Conditional sign tests for previously specified central temperature families."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import even_sign_transfer as audit
from .compact import write_csv
from .inference import holm

OUT=audit.OUT
S=audit.s
SEED=857136
TAGS=['Z18','Z19','Z23','Z24']


def frame(name):
    return pd.read_csv(OUT/(name+'.csv'))


def reference(tag):
    if tag=='Z18':
        data=frame('velocity_magnitude_values')
        use=data[data.family=='temperature']
        regs=frame('velocity_magnitude_regions')
        regs=regs[(regs.tag=='lrg')&(regs.variant=='main')]
    elif tag=='Z19':
        data=frame('shell_profiles')
        use=data[data.adjusted.notna()]
        regs=audit.shell.load()
    elif tag=='Z23':
        data=frame('angular_pair_estimates')
        use=data[(data.width==6)&(data.adjusted.notna())]
        regs=frame('angular_pair_regions')
    elif tag=='Z24':
        data=frame('even_bound_estimates')
        use=data[(data.width==6)&(data.adjusted.notna())]
        regs=frame('even_bound_scores')
        regs=regs[regs.chosen]
    else:
        raise ValueError(tag)
    if len(use)!=4:
        raise ValueError('primary family')
    items={}
    for row in use.itertuples(index=False):
        rad=row.radius
        field=row.field
        label='T' if field=='tsznull' else field
        name=tag
        if tag=='Z18':
            block,D,Y=regs.block.values,regs.exposure.values,regs[f'total_{field}_{rad}'].values
        elif tag=='Z19':
            name=row.sample
            block,den,v=regs[name]
            D=den[:,0,audit.shell.B]
            Y=v[:,0,audit.shell.B,audit.shell.FIELD.index(field),0]
        elif tag=='Z23':
            name=row.method
            r=regs[regs.method==name]
            block,D,Y=r.block.values,r.exposure.values,r[f'score_{field}'].values
        else:
            block,D,Y=regs.block.values,regs.exposure.values,regs[f'{field}{rad}'].values
        items[name,label,rad]=(block,D,Y)
    base=np.unique(np.concatenate([q[0] for q in items.values()]))
    return audit.align(base,items),use


def directional(family,draws,seed):
    t,z=family.stats(np.ones((1,family.m)))
    obs=np.stack([t[0],z[0]])
    exceed=np.zeros_like(obs,dtype=int)
    actual=0
    target=obs-1.e-11*(1.+abs(obs))
    exact=family.m<=S.EXACT
    for w in S.signs(family.m,draws,seed):
        sim=np.stack(family.stats(w),axis=1)
        exceed+=np.sum(sim>=target,axis=0)
        actual+=len(sim)
        if exact:
            # Recover the opposite half of the orbit for directional tests.
            exceed+=np.sum(-sim>=target,axis=0)
            actual+=len(sim)
    plus=int(not exact)
    return obs,(exceed+plus)/(actual+plus),exact,actual


def compare(tag,data,old):
    block,y,x,keys=data
    for width,offset in S.off.GEO:
        g=S.grid(block,y,x,width,offset)
        (t,z),(tp,zp),exact,n=directional(g,65535,SEED+int(100*width+offset))
        u=student.sf(t,g.n-1)
        if width==6.:
            for original,current in [(old.t,t),(old.value,g.y.sum(axis=0)),(old.upper,u),(old.adjusted,holm(u))]:
                np.testing.assert_allclose(original,current,rtol=1.e-7,atol=2.e-10)
        for i,(name,field,rad) in enumerate(keys):
            yield dict(family=tag,name=name,field=field,radius=rad,width=width,offset=offset,groups=g.m,
                    active=g.n[i],effective=1./g.dd[i],peak=g.d[:,i].max(),draws=n,exact=exact,
                    value=g.y[:,i].sum(),se=np.linalg.norm(g.y[:,i]-g.d[:,i]*g.y[:,i].sum())*np.sqrt(g.scale[i]),
                    t=t[i],raw=z[i],upper=u[i],refit=tp[i],numerator=zp[i],
                    t_adjusted=holm(u)[i],refit_adjusted=holm(tp)[i],raw_adjusted=holm(zp)[i])


def run():
    records=[]
    for tag in TAGS:
        records.extend(compare(tag,*reference(tag)))
    a=pd.DataFrame(records)
    write_csv(OUT/'even_sign_central.csv',a)
    top=a.groupby(['family','name','field','radius'],as_index=False)[
         ['t_adjusted','refit_adjusted','raw_adjusted']].max()
    b=a[a.width==6.].merge(top,on=['family','name','field','radius'],suffixes=('','_max'))
    print(b[['family','name','field','radius','t','t_adjusted','refit_adjusted','raw_adjusted',
              't_adjusted_max','refit_adjusted_max','raw_adjusted_max']].round(5).to_string(index=False))


if __name__=='__main__':
    run()
