"""S5b. Scan, refine and compare marked aperture locations and predeclared controls."""
from time import monotonic
import numpy as np
import pandas as pd
from .initial_pairs import inputs,E
from .initial_analysis import selection,OUT
from .pivotal import masks,weights
from .locate import model,construct,PIVOT
from .exclusion import arcmin_mpc
from .measure import sky_blocks,held_out


def make(a,p,b,name,key,scheme='data',mask=None,mark=None,**kw):
    k=selection(a,key)
    if mask is not None:
        k&=mask
    loge=np.log(E(a.z.values))
    f=construct(a,p,k,b[key],weights(p,scheme),loge,mark,**kw)
    return f


def fits(a,p,b):
    rows=[]
    grids=[]
    start=monotonic()
    tasks=[('primary','data'),('separated','data'),('primary','random'),('remote','data'),
           ('primary','raw'),('precise','data'),('tight','data')]
    for key,scheme in tasks:
        name=key+'_'+scheme
        fit=make(a,p,b,name,key,scheme)
        peak,s,seed=fit.search()
        q,param,u=fit.optimum(seed)
        rows.append(dict(field=name,**peak,**q))
        print(name,len(fit.s),round(monotonic()-start,1),'s','peak t %.3f critical %.3f'%(
              peak['grid_peak'],peak['critical']),'local fit feasible',q['ok'],flush=True)
        grids.append(pd.DataFrame(s).assign(field=name))
    results=pd.DataFrame(rows)
    results.to_csv(OUT/'location_peak.csv',index=False,float_format='%.12g')
    pd.concat(grids,ignore_index=True).to_csv(OUT/'location_grid.csv',index=False,float_format='%.12g')


def diagnostics(a,p,b):
    rows=[]
    bins=held_out(sky_blocks(a.ra.values,a.dec.values))
    for key in ['primary','separated']:
        def one(tag,f,h=.04):
            q,param,u=f.optimum(model(),h=h)
            y,err,z=f.compute(model(),h)
            v,e,_=f.compute(model(-PIVOT/3.,1./3.),h)
            rows.append(dict(window=key,variant=tag,**q,published=y[0],published_se=err[0],
                             preprint=v[0],preprint_se=e[0]))
        f=make(a,p,b,'base',key)
        for h in [.0125,.02,.03,.04,.05,.06,.08]:
            one('power',f,h)
        for tag,k in [('spec',a.spec.values==1),('photo',a.spec.values==0),('half1',bins),('half2',~bins),
                      ('north',a.dec.values>=0.),('south',a.dec.values<0.),('i',a.source.values==1),
                      ('no_i',a.source.values==2),('small',a.mass.values<1.),('large',a.mass.values>=1.),
                      ('interior',a.r500.values*E(a.z.values)**(2./3.)<=.8),
                      ('low_z',a.z.values<=.7),('high_z',a.z.values>.7),
                      ('coverage',(a.guard8.values>=.8)&(a.guard30.values>=.85))]:
            one(tag,make(a,p,b,tag,key,mask=k))
        for tag in ['raw','net','deep','no_imaging']:
            one(tag,make(a,p,b,tag,key,scheme=tag))
        one('logR',make(a,p,b,'logR',key,mark=a.logR.values))
        one('wide',make(a,p,b,'wide',key,width=12.))
        one('shift',make(a,p,b,'shift',key,offset=3.))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/'location_checks.csv',index=False,float_format='%.12g')


def profile(a,p,b):
    opts=[]
    angle=arcmin_mpc(a.z.values)
    loge=np.log(E(a.z.values))
    for key in ['primary','separated','remote']:
        for k in range(8):
            if k==7:
                label='all'
                ok=selection(a,key)
            else:
                label='bin'+str(k)
                ix=np.minimum(6,np.floor((a.z.values-.4)*10.+1.e-8).astype(int))
                ok=selection(a,key)&(ix==k)
            for name,shift,grid in [('published',2.*loge/3.,np.arange(-.25,.251,.005)),
                                    ('physical',0.*loge,np.arange(-.51,-.019,.005)),
                                    ('angle',np.log(angle),np.arange(.08,.941,.005))]:
                if name!='published' and k!=7:
                    continue
                trial=construct(a,p,ok,b[key],weights(p),loge)
                # Transform from log R to the diagnostic coordinate.
                good=b[key]&ok[p['i']]&(p['g']==0)&(p['w']!=0.)
                trial.t+=shift[p['i'][good]]
                y,se,_=trial.grid(gamma=np.array([0.]),b=grid)
                opts.append(pd.DataFrame(dict(window=key,scale=name,group=label,n=ok.sum(),center=np.mean(a.z.values[ok]),
                                              mean_log_E=loge[ok].mean(),log_x=grid,x=np.exp(grid),estimate=y,se=se,t=y/se)))
    df=pd.concat(opts,ignore_index=True)
    df.to_csv(OUT/'location_slice.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    a,p=inputs(.265,2.06)
    b=masks(a,p)
    fits(a,p,b)
    diagnostics(a,p,b)
    profile(a,p,b)
