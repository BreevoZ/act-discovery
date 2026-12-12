"""O sample with two-dimensional optical projection and finite order comparisons."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .mark_stats import PRIMARY,holm
from .index_test import split,minimum,conjunction,estimate
from .member_checks import measures
from .member_maps import inputs
from .member_environment import read
from .fetch import ROOT,DERIVED

OUT=ROOT/'results'


def region_fit(a,obs,keys=PRIMARY,**opt):
    x=a[['logM','logN']].values
    return estimate(a,x,obs[list(keys)].values,**opt)


def response(fit,tag,keys):
    B,C=fit['B'],fit['cov']
    rate=minimum(B,C)
    se=np.sqrt(np.diag(C)).reshape(2,2)
    rows=[]
    for j,key in enumerate(keys):
        a,b=B[j]
        x,y=se[j]
        rows.append(dict(variant=tag,quantity=key,n=fit['n'],active=fit['used'],blocks=fit['blocks'],
                         logM=a,logM_se=x,logN=b,logN_se=y,angle=np.rad2deg(np.arctan2(b,a)),
                         **{'common_'+k:v for k,v in rate.items()}))
    return rows


def orders(a,obs):
    cuts=[('adjacent',1.4,1.4,13,12),('mass_separated',1.3,1.6,13,12),('count_separated',1.4,1.4,15,10)]
    output=[]
    for tag,low,high,ans,bns in cuts:
        A=(a.mass.values<low)&(a.Ngal.values>=ans)
        B=(a.mass.values>=high)&(a.Ngal.values<=bns)
        mask=A|B
        x=A[mask].astype(float)[:,None]
        Y=obs[PRIMARY].values[mask]
        r=estimate(a[mask],x,Y)
        d=r['B'][:,0]
        s=np.sqrt(np.diag(r['cov']))
        p=conjunction(d,s,r['blocks']-1)
        g=r['area']
        paired=(np.bincount(g,weights=x[:,0])>0)&(np.bincount(g,weights=1.-x[:,0])>0)
        output.append(dict(test=tag,A=A.sum(),B=B.sum(),zA=a.z.values[A].mean(),zB=a.z.values[B].mean(),
                           shared=paired[g].sum(),blocks=r['blocks'],pressure=d[0],pressure_se=s[0],
                           lensing=d[1],lensing_se=s[1],p=p))
    return output


def intervals(fit):
    B,C=fit['B'],fit['cov']
    theta=np.round(np.arange(-90.,90.,.05),3)
    vals,V=split(B,C,np.deg2rad(theta))
    d=vals/np.sqrt(np.diagonal(V,axis1=-2,axis2=-1))
    p=2*t.sf(abs(d),fit['blocks']-1)
    return pd.DataFrame(dict(degree=theta,y_t=d[:,0],k_t=d[:,1],y_p=p[:,0],k_p=p[:,1]))


def data():
    a,y,lens=inputs()
    model=read(a)
    obs=measures(a,lens,y,model)
    with np.load(DERIVED/'member_primary.npz') as z:
        k=z['index']
        np.testing.assert_equal(z['ids'],a.id.values[k])
    return a.iloc[k].reset_index(drop=True),obs.iloc[k].reset_index(drop=True),lens['cibdeproj_mask'][k]>.99,model['act'][k]


def main():
    a,o,cib,act=data()
    first=region_fit(a,o)
    primary=response(first,'primary',PRIMARY)
    print(pd.DataFrame(primary).round(7).to_string(index=False))
    finite=orders(a,o)
    tests=pd.DataFrame([dict(test='common',p=primary[0]['common_p'],blocks=first['blocks'])]+finite)
    tests['holm_4']=holm(tests.p)
    tests.to_csv(OUT/'index_primary.csv',index=False,float_format='%.12g')
    print(tests.round(7).to_string(index=False),flush=True)
    intervals(first).to_csv(OUT/'index_intervals.csv',index=False,float_format='%.10g')
    labels=['y_mass','y_count','k_mass','k_count']
    pd.DataFrame(first['cov'],columns=labels,index=labels).to_csv(OUT/'index_cov.csv',float_format='%.13g')
    all_rows=primary
    settings=[('without_area',dict(local=False)),('one',dict(parts=6)),('six',dict(parts=1)),
              ('shifted',dict(offset=3.)),('wide_cells',dict(width=12.,parts=6)),
              ('central',dict(extra=('bcg',))),('radius',dict(extra=('S',))),
              ('both',dict(extra=('bcg','S')))]
    for tag,opt in settings:
        all_rows.extend(response(region_fit(a,o,**opt),tag,PRIMARY))
    for tag,use in [('low_z',a.z<=.9),('high_z',a.z>.9),('i',a.source==1),('no_i',a.source==2),
                    ('north',a.dec>=0.),('south',a.dec<0.),('N9',a.Ngal>=9),('low_mass',a.mass<1.5),
                    ('high_mass',a.mass>=1.5),('clean',a.sources&a.inpaint),('no_act10',act>10.),
                    ('common_cib',cib)]:
        all_rows.extend(response(region_fit(a[use],o[use]),tag,PRIMARY))
    for key in ['baseline_long','baseline_low','baseline_wide','baseline_small','tonly_main',
                'polonly_main','cibdeproj_main','curl_main','diff_f150_f090_main']:
        keys=[PRIMARY[0],key]
        use=cib if key=='cibdeproj_main' else np.ones(len(a),bool)
        all_rows.extend(response(region_fit(a[use],o[use],keys),key,keys))
    for key in ['y4_contrast','cib2_contrast','corrected','clip_5','cib4_ap','broad_sub']:
        keys=[key,PRIMARY[1]]
        all_rows.extend(response(region_fit(a,o,keys),key,keys))
    pd.DataFrame(all_rows).to_csv(OUT/'index_coefficients.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
