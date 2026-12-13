"""Z20. Temperature shifts due to local, independent-area and fine radial balance."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import shell_balance_data as sd,shell_sky as sh
from .inference import group_sum,holm
from .cmass_moments import GEO,merge_blocks
from .compact import write_csv
from .velocity_magnitude import sign_test

LABELS=['original','local','external','fine','removed_local','removed_external','removed_fine',
        'fixed_local','fixed_external','fixed_fine','change_local','change_external','change_fine']
MARKS=['B','tsznull','B_minus_T','y4','cib4','triple']


def reduce(z):
    x=z['total'][:,:,:,:4]
    rms=z['rms'][:,None,:,:4,None,None]
    x=x[...,:2]
    B=x[:,:,:,:,0,:]
    T=x[:,:,:,:,1,:]
    raw=np.stack([B,T,B-T,x[:,:,:,:,3,:],x[:,:,:,:,2,:],x[:,:,:,:,4,:]],axis=-2)
    nominal=raw/rms
    fixed=raw/rms[:,:,:,:1]
    removed=fixed[:,:,:,:1]-fixed[:,:,:,1:]
    delta=nominal[:,:,:,1:]-nominal[:,:,:,:1]
    data=np.concatenate([nominal,removed,fixed[:,:,:,1:],delta],axis=3)
    return z['block'],z['nt'],data


def gather():
    sets={}
    for key,z in sd.collect():
        sets[key]=reduce(z)
    for key,cohorts in sh.POOLS.items():
        sets[key]=sh.pool([sets[k] for k in cohorts])
    inv=[]
    out={}
    for key,(block,n,y) in sets.items():
        out[key]=block,n,y[:,:,0]
        if key in sd.d.SAMPLES:
            r=1 if sd.d.SAMPLES[key][1]=='lrg' else -1
            inv.append((block,n,r*(y[:,:,0]-y[:,:,1])))
    out['preference']=sh.pool(inv)
    return out


def statistics(parts):
    rows=[]
    for name,(block,n,y) in parts.items():
        for m,mask in enumerate(sd.d.MASKS):
            nx=n[:,m]
            a=y[:,m]
            mu=a.sum(axis=0)/nx.sum()
            u=(a-nx[:,None,None,None]*mu)/nx.sum()
            np.testing.assert_allclose(u.sum(axis=0),0.,atol=1.e-10)
            for width,offset in (GEO if name=='preference' else [(6.,0.),(18.,0.)]):
                j=merge_blocks(block,width,offset)
                h=group_sum(u,j)
                g=len(h)
                se=np.linalg.norm(h,axis=0)*np.sqrt(g/(g-1))
                t=mu/se
                p=2.*student.sf(abs(t),g-1)
                if name=='preference':
                    raw=group_sum(a[:,LABELS.index('removed_local'),:2,:].reshape(len(nx),4),j)
                    _,both=sign_test(raw,65535 if width==6 else 16383,950313)
                for i,term in enumerate(LABELS):
                    for f,field in enumerate(MARKS):
                        for r,radius in enumerate(sd.d.RADII[:2]):
                            k=i,f,r
                            sign=both[f*2+r] if name=='preference' and term=='removed_local' and f<2 else np.nan
                            rows.append(dict(sample=name,mask=mask,method=term,field=field,radius=radius,
                                width=width,offset=offset,regions=g,n=nx.sum(),value=mu[k],se=se[k],t=t[k],
                                p=p[k],upper=p[k]/2 if t[k]>=0. else 1.-p[k]/2.,sign=sign))
    tab=pd.DataFrame(rows)
    if not np.all(np.isfinite(tab.t)):
        raise ValueError('sky moments')
    pref=tab.sign.notna()
    case=(tab['sample'].isin(sh.POOLS))&tab.field.isin(MARKS[:2])&(tab.radius==1.5)
    for _,x in tab[pref].groupby(['mask','width','offset']):
        if len(x)!=4:
            raise ValueError('four comparisons')
        tab.loc[x.index,'pair_adjusted']=holm(x.p.values)
        tab.loc[x.index,'sign_adjusted']=holm(x.sign.values)
    for _,x in tab[case&tab.method.isin(LABELS[:4])].groupby(['mask','method','width','offset']):
        if len(x)!=4:
            raise ValueError('decision set')
        tab.loc[x.index,'diagnostic_adjusted']=holm(x.upper.values)
    return tab


def validate(t):
    a=pd.read_csv(sd.d.OUT/'shell_profiles.csv')
    b=pd.read_csv(sd.d.OUT/'shell_preference.csv')
    prev=a[(a.proxy==sh.BASE)&(a.kind=='value')&(a.radius<=2.1)]
    earlier=b[(b['sample']=='all')&(b.width==6)].assign(sample='preference')
    for frame in [prev,earlier]:
        keys=['sample','mask','field','radius']
        comp=t[(t.width==6)&(t.method=='original')]
        joint=frame.merge(comp,on=keys,suffixes=('_old','_new'),validate='one_to_one')
        if len(joint)!=len(frame):
            raise AssertionError('unmatched measurement')
        for key in ['value','se']:
            np.testing.assert_allclose(joint[key+'_old'],joint[key+'_new'],atol=1.e-10,rtol=1.e-9)


def run():
    t=statistics(gather())
    validate(t)
    write_csv(sd.d.OUT/'shell_balance_sky.csv',t)
    focus=(t.width==6)&(t['mask']=='main')&t.field.isin(MARKS[:2])
    print(t[focus&(t['sample']=='preference')&t.method.isin(['original','removed_local','local','external'])
           ][['method','field','radius','value','se','t','pair_adjusted','sign_adjusted']].round(6).to_string(index=False))
    print(t[focus&(t.method=='local')&(t.radius==1.5)&t.diagnostic_adjusted.notna()][
           ['sample','field','value','se','t','diagnostic_adjusted']].round(6).to_string(index=False))


if __name__=='__main__':
    run()
