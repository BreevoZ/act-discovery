"""Challenge the finite-window J statistic with the same offset library."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from .fetch import DERIVED,ROOT
from .closure import plane,product,MMAX
from .closure_result import J
from .inject import gaussian_mix,fit
from .measure import read_sample,load
from .offsets import summary
from .offset_bounds import optimize
from .inference import phase


def spectra(params):
    a,amp,w,scale,width,ell,angle=params
    p=phase(a,'SLOSH')
    rows=[]
    for x in [0,.02,.06,.12,.2,.3,.45,.6,.8]:
        if x==0:
            response=np.zeros(3,complex)
        else:
            c=gaussian_mix(a,amp,ell,x*p*np.exp(1j*angle),width=width,maximum=MMAX)
            ks=(2.5,3.,3.5)
            v=product(plane(c,k=ks),k=ks)
            response=(w*p.conj())@v/scale
        for sign in ([1,-1] if x else [1]):
            for f in [.5,1.,1.5,2.,3.,4.]:
                s=sign*f**3*response
                rows.append(dict(width=width,ell=ell,angle=angle,amp=f,offset=x*sign,
                                 J=s[1].real,Jcross=s[1].imag,J25=s[0].real,J35=s[2].real))
    return pd.DataFrame(rows)


def build(a,c):
    data=np.load(DERIVED/'closure_result.npz')
    b=a.loc[a.DETUID.isin(data['detuid'])]
    assert np.array_equal(b.DETUID,data['detuid'])
    amp,_,_=fit(a,c)
    w=data['weight']
    scale=w@data['t'][:,J-1:J+2]
    specs=[(b,amp,w,scale,width,ell,angle) for width in [.6,.8,1.,1.3,1.7] for ell in [0.,.055,.14]
           for angle in [0.,-.9,.9]]
    with ProcessPoolExecutor(max_workers=5) as pool:
        results=[]
        for j,d in enumerate(pool.map(spectra,specs)):
            results.append(d)
            if (j+1)%5==0:
                print(j+1,'of',len(specs),flush=True)
    tab=pd.concat(results,ignore_index=True)
    keys=['width','ell','angle','amp','offset']
    old=pd.read_csv(DERIVED/'offset_large_grid.csv')
    assert np.allclose(old[keys],tab[keys])
    out=pd.concat((old,tab.drop(columns=keys)),axis=1)
    out.to_csv(DERIVED/'closure_grid.csv',index=False)
    return out


def evaluate(a,c,grid):
    cols,obs,cov,_=summary(a,c)
    y=pd.read_csv(ROOT/'results/closure.csv')
    tests=y[y.variant=='corrected'].iloc[0]
    keys=['width','ell','angle','amp','offset']
    u=pd.read_csv(ROOT/'results/offset_mixtures.csv')
    g=grid.copy()
    for k in keys:
        g[k]=g[k].round(7)
        u[k]=u[k].round(7)
    merged=pd.merge(u,g,how='left',on=keys,validate='many_to_one')
    assert merged.J.notna().all()
    rows=[]
    combos=[]
    for (m,r,lim),t in merged.groupby(['max_amp','max_shift','restricted']):
        record=dict(max_amp=m,max_shift=r,restricted=lim)
        for name in ['J','Jcross','J25','J35']:
            record['pred_'+name]=t.fraction@t[name]
        # Further constrain the grid including new directions and neighboring wavenumbers.
        d=g[(g.amp<=m)&(g.offset.abs()<=r)].reset_index(drop=True)
        labels=cols+['J','Jcross','J25','J35']
        meas=np.r_[obs,tests['mean'],tests.cross,y.loc[(y.k==2.5)|(y.k==3.5),'mean'].values]
        se=np.r_[np.sqrt(np.diag(cov)),tests.se,tests.cross_se,y.loc[(y.k==2.5)|(y.k==3.5),'se'].values]
        w,v,err=optimize(d,labels,meas,np.diag(se*se),lim)
        record['refit_max_z']=max(abs(err))
        for name in ['J','Jcross','J25','J35','scalar','tensor']:
            record['refit_'+name]=v[labels.index(name)]
        for i in np.where(w>1.e-7)[0]:
            combos.append(dict(max_amp=m,max_shift=r,restricted=lim,fraction=w[i],**d.iloc[i][keys].to_dict()))
        rows.append(record)
    result=pd.DataFrame(rows)
    result.to_csv(ROOT/'results/closure_bounds.csv',index=False,float_format='%.10g')
    pd.DataFrame(combos).to_csv(ROOT/'results/closure_mixtures.csv',index=False,float_format='%.10g')
    print(result.loc[result.restricted,['max_amp','max_shift','pred_J','refit_max_z','refit_J','refit_scalar']].round(3).to_string(index=False))


if __name__=='__main__':
    a=read_sample()
    c=load('y',a)
    evaluate(a,c,build(a,c))
