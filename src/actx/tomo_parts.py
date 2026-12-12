"""V5b. Angular and spectroscopic contributions to a held-out field prediction."""
from time import monotonic
import numpy as np
import pandas as pd
from .tomo_analysis import prepared,calibrations,sample,details,TARGETS
from .tomo_project import read,batches,RELATIVE,RINGS,NZ,OUT
from .tomo_fit import predict
from .trace_analysis import designs

RANKS=['M','M_at_B','B_at_M']


def assemble(a,base,band):
    n=len(a)
    result=np.empty((n,NZ,5,4))
    randoms=np.empty_like(result)
    fore=np.empty_like(result)
    for p,x in batches(a,base):
        if band=='long':
            z=x.sum(axis=-1)
        elif band=='low':
            z=x[...,0]
        elif band=='middle':
            z=x[...,1]
        else:
            raise ValueError('Unknown band')
        idx=p.index.values
        result[idx]=z.sum(axis=(-1,-2))
        randoms[idx]=z[...,1].sum(axis=-1)
        fore[idx]=z[...,0,:].sum(axis=-1)
    return result,randoms,fore


def project(total,v,r,fr):
    """v,r,fr have axes (center, absolute z slice, ring, relative redshift)."""
    z={ring:v[:,:,i,:].sum(axis=2) for i,ring in enumerate(RINGS)}
    z['direct']=v.sum(axis=(2,3))
    z['beyond']=total-z['direct']
    z['without3']=total-z['center']-z['inner']
    z['without8']=z['without3']-z['outer']
    z['random']=r.sum(axis=(2,3))
    z['galaxy']=z['direct']-z['random']
    for j,band in enumerate(RELATIVE):
        z[band]=v[:,:,:,j].sum(axis=2)
        z['front_'+band]=fr[:,:,:,j].sum(axis=2)
        z['behind_'+band]=z[band]-z['front_'+band]
        z['random_'+band]=r[:,:,:,j].sum(axis=2)
        z['galaxy_'+band]=z[band]-z['random_'+band]
        z['over3_'+band]=v[:,:,2:,j].sum(axis=2)
        z['over8_'+band]=v[:,:,3:,j].sum(axis=2)
        for i,ring in enumerate(RINGS):
            z[ring+'_'+band]=v[:,:,i,j]
    z['intermediate']=z['separated']+z['tail']
    z['over3_intermediate']=z['over3_separated']+z['over3_tail']
    z['projected']=z['over3_intermediate']+z['over3_remote']
    z['minus_separated']=total-z['separated']
    z['minus_intermediate']=total-z['intermediate']
    return np.stack(list(z.values()),axis=1),list(z)


def selection(a,label,area):
    good=sample(a,label,area.split('_')[0])
    if area.endswith('_ref'):
        good&=a.ref.between(.48,1.).values
    if area.endswith('_agree'):
        good&=a.ref.between(.48,1.).values&(abs(a.z-a.ref)/(1.+a.ref)<.005).values
    if area.endswith('_wh'):
        good&=a.z.between(.48,1.).values
    return good


def check(f):
    checks=[('direct',RELATIVE),('direct',RINGS),('direct',['galaxy','random']),
            ('predicted',['direct','beyond']),('predicted',['minus_separated','separated']),
            ('predicted',['minus_intermediate','intermediate'])]
    for k,parts in checks:
        ix=[f.index(m) for m in parts]
        np.testing.assert_allclose(f.values[f.index(k)],f.values[ix].sum(),atol=2.e-13)
        np.testing.assert_allclose(f.scores[:,f.index(k)],f.scores[:,ix].sum(axis=1),atol=2.e-13)


def main():
    start=monotonic()
    a,b,u=read()
    rows=[]
    covariances=[]
    n=len(a)
    for base,band in [('ref','long'),('wh','long'),('ref','low'),('ref','middle')]:
        X,y,good,fit,diff=prepared(a,u,band=band)
        parts=assemble(a,base,band)
        cal=calibrations(u,X,y,False,fit,diff)
        alt=calibrations(u,X,y,True,fit,diff)
        regions=['test','both_ref']
        if base=='ref' and band=='long':
            regions+=['test_ref','both','outside','both_agree']
        for area in regions:
            for label in TARGETS:
                k=selection(a,label,area)
                if base=='wh' and label=='spec':
                    # Redshift reference is identical by construction.
                    continue
                q=a[k].reset_index(drop=True)
                x=X[:n][k]
                h,names=project(x,*[v[k] for v in parts])
                for o,d in designs(q,ranks=RANKS if band=='long' else ['M_at_B']):
                    for variant,model in [('base',cal),('cross',alt)]:
                        if variant=='cross' and (band!='long' or o!='M_at_B' or area not in ['test','both_ref']):
                            continue
                        info=dict(cohort=label,ordering=o,base=base,band=band,area=area,
                                  model=variant,n=len(q),pairs=d.meta['pairs'])
                        f=predict(model,d,q,x,components=h,names=names)
                        check(f)
                        info['blocks']=len(f.blocks)
                        rows+=details(f,info)
                        if band=='long' and base=='ref' and variant=='base':
                            keys=RINGS+RELATIVE+['direct','beyond','without3','projected','predicted']
                            C=f.cov([f.index(key) for key in keys])
                            covariances.extend(dict(**info,term=key,**dict(zip(keys,C[j]))) for j,key in enumerate(keys))
                del h
                print(base,band,area,label,len(q),round(monotonic()-start,1),flush=True)
        del parts
    pd.DataFrame(rows).to_csv(OUT/'tomo_parts.csv',index=False,float_format='%.12g')
    pd.DataFrame(covariances).to_csv(OUT/'tomo_part_cov.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
