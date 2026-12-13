"""Paired shell-sky offsets and family maxima for the two primary pools."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import shell_displaced as sd,shell_sky as sh
from .inference import holm
from .compact import write_csv

ss=sd.ss
sp=sd.sp
SEED=246771
DRAWS=65535


def profiles(data):
    rows=[]
    indices=[]
    standardized=[]
    cells=np.unique(np.concatenate([data[key][0] for key in sh.POOLS]))
    for name,(block,count,total) in data.items():
        for m,mask in enumerate(sh.d.MASKS):
            for j,offset in enumerate(ss.OFFSETS):
                n=count[:,m,j]
                obs=total[:,m,j]
                tmp=obs.transpose(0,2,3,1)
                x=np.concatenate([tmp,tmp[...,0:1]-tmp[...,1:2]],axis=-1)
                N,k,y,s,err=ss.score(n[:,None,None,None],x)
                N,k=N.item(),k.item()
                np.testing.assert_allclose(s.sum(axis=0),0.,atol=1.e-10)
                if not np.all(err>0.):
                    raise ValueError('no variance')
                for r,radius in enumerate(sp.R):
                    for f,field in enumerate(sp.FIELDS):
                        row=dict(sample=name,mask=mask,offset=offset,n=N,regions=k,radius=radius,field=field)
                        for a,key in enumerate(['center','shift','excess']):
                            mu=y[r,f,a]
                            se=err[r,f,a]
                            t=mu/se
                            row.update({key:mu,key+'_se':se,key+'_t':t,key+'_p':2.*student.sf(abs(t),k-1),
                                        key+'_upper':student.sf(t,k-1)})
                        if name in sh.POOLS and offset not in ss.PAIRS and field in ('B','T'):
                            z=np.zeros(len(cells))
                            z[np.searchsorted(cells,block)]=s[:,r,f,1]/err[r,f,1]
                            standardized.append(z)
                            indices.append(len(rows))
                        rows.append(row)
    tab=pd.DataFrame(rows)
    A=tab['sample'].isin(sh.POOLS)&tab.offset.isin(ss.PAIRS)&tab.field.isin(['B','T'])
    B=A&(tab['mask']=='main')&(tab.radius==1.5)
    if len(indices)!=512 or A.sum()!=32 or B.sum()!=8:
        raise ValueError('shift families')
    t=tab.loc[indices,'shift_t'].values
    adj,limits=ss.max_test(np.column_stack(standardized),t,DRAWS,SEED)
    tab.loc[indices,'max_p']=adj
    tab.loc[A,'shift_adjusted']=holm(tab.loc[A,'shift_p'].values)
    tab.loc[B,'local_adjusted']=holm(tab.loc[B,'excess_upper'].values)
    idx=np.argmax(abs(t))
    top=tab.loc[indices[idx]]
    meta=dict(tests=len(indices),draws=DRAWS,seed=SEED,regions=len(cells),q95=limits[2],
              maximum=abs(t[idx]),p=adj[idx],sample=top['sample'],mask=top['mask'],
              radius=top.radius,field=top.field,offset=top.offset,min_aggregate=tab.shift_adjusted.min())
    return tab,pd.DataFrame([meta])


def run():
    data={}
    rows=[]
    for name,z in sd.collect():
        data[name]=(z['block'],z['n'],z['y'])
        for j,label in enumerate(sp.FIELDS):
            rows.append(dict(sample=name,map=label,regions=len(z['block']),galaxies=z['size'].sum(),
                             measurements=z['sky'].sum(),peak=z['mx'][:,j].max(),
                             rms=np.sqrt(z['sq'][:,j].sum()/(z['size'].sum()*len(sp.R)))))
    for name,cohorts in sh.POOLS.items():
        data[name]=sh.pool([data[tag] for tag in cohorts])
    t,m=profiles(data)
    print(m.to_string(index=False))
    print(t.loc[t.local_adjusted.notna(),['sample','offset','field','n','center','shift','shift_se',
                                          'excess','excess_se','local_adjusted']].round(6).to_string(index=False))
    for key,value in [('profiles',t),('max',m),('validation',pd.DataFrame(rows))]:
        write_csv(sh.d.OUT/f'shell_offset_{key}.csv',value)


if __name__=='__main__':
    run()
