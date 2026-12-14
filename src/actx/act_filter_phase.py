"""Z118. Factorial declination, pixel phase and edge sensitivity at fixed slopes."""
import numpy as np
import pandas as pd
from . import act_filter_band_kernel as b
from . import act_filter as f

a=b.a
D=-.162215334357
CUT=[17000,17000,11000,4000]
TAPER=[0.,.5,1.]


def positions(area,n):
    phase=(np.arange(n)+.5)/n-.5
    lat=np.arange(15)-39.5 if area=='north' else np.arange(15)-54.5
    y0=np.floor(7559.5+lat*120.+.5)
    row,y,x=np.meshgrid(y0,phase,phase,indexing='ij')
    ra=190.-x.ravel()/120.
    dec=(row.ravel()+y.ravel()-7559.5)/120.
    return ra,dec,phase


def factors(a0):
    """Orthogonal projection with equal weighting of technical grid locations."""
    if a0.ndim!=3 or not np.isfinite(a0).all():
        raise ValueError('factorial response')
    b=a0-a0.mean()
    terms={}
    out={}
    for combo in [(0,),(1,),(2,),(0,1),(0,2),(1,2),(0,1,2)]:
        k=tuple(j for j in range(3) if j not in combo)
        value=b.mean(axis=k,keepdims=True)
        for old,p in terms.items():
            if set(old)<set(combo):
                value=value-p
        terms[combo]=value
        out['v_'+''.join('dyx'[j] for j in combo)]=np.mean(value**2)
    np.testing.assert_allclose(sum(out.values()),np.mean(b**2),rtol=1.e-9,atol=1.e-23)
    return out


def coefficients(frame,area):
    out=[]
    for key in a.MAPS:
        p=frame[(frame.area==area)&(frame.layer==key)].sort_values('fold')
        np.testing.assert_array_equal(p.fold.values,np.arange(f.FOLDS))
        v=np.array([np.average(p[f'w{i}_0']+D*p[f'w{i}_1'],weights=p.ntest)
                    for i in range(a.K)])
        np.testing.assert_allclose(v[:2],[1.,D],atol=2.e-12)
        out.append(v)
    return np.stack(out)


def check_filters(design,r,area,edge,coeff):
    taper=np.ones_like(r) if edge==0. else b.taper(r/a.CAP,edge/a.CAP)
    wt=area*(r<=a.CAP)*taper
    xt=design.swapaxes(1,2)*wt[:,None,:]
    gram=xt@design
    dual=np.linalg.solve(gram,xt)[:,:a.K]
    kernel=coeff@dual
    done=kernel@design
    error=abs(done-np.column_stack([coeff,np.zeros(len(coeff))])).max()
    if error>2.e-10:
        raise ArithmeticError('phase calibration')
    return kernel,error,np.linalg.cond(gram).max()


def grid(area,n,coeff):
    ra,dec,phase=positions(area,n)
    rep=b.representation([(limit,0.) for limit in CUT])[:,::2]
    y,w=np.empty((2,len(TAPER),len(ra),len(CUT)))
    err,condition=np.zeros((2,len(TAPER)))
    for start in range(0,len(ra),128):
        i=slice(start,start+128)
        _,_,r,area_pix=a.layout(ra[i],dec[i])
        design=a.basis(r)
        inject=b.polys(r)@rep
        for j,edge in enumerate(TAPER):
            filt,error,c=check_filters(design,r,area_pix,edge,coeff)
            y[j,i]=np.einsum('nkp,npk->nk',filt,inject)
            w[j,i]=(filt**2/(.25*area_pix[:,None])).sum(axis=2)
            err[j]=max(err[j],error)
            condition[j]=max(condition[j],c)
    rows=[]
    points=[]
    for j,edge in enumerate(TAPER):
        for k,name in enumerate(a.MAPS):
            d=y[j,:,k].reshape(15,n,n)
            noise=w[j,:,k].mean()
            base=w[0,:,k].mean()
            info=dict(area=area,layer=name,limit=CUT[k],taper=edge,n=n)
            v=factors(d)
            rows.append(dict(**info,mean=d.mean(),sd=d.std(),min=d.min(),max=d.max(),
                    neg=(d<0.).mean(),noise=noise,relative=noise/base,
                    err=err[j],condition=condition[j],**v))
            if n==32:
                for axis,label in enumerate(['dec','y','x']):
                    for m,val in enumerate(np.moveaxis(d,axis,0)):
                        q=dec[m*n*n:(m+1)*n*n].mean() if axis==0 else phase[m]
                        points.append(dict(**info,axis=label,x=q,mean=val.mean(),
                               sd=val.std(),neg=(val<0.).mean()))
    return rows,points


def run():
    frame=pd.read_csv(a.ROOT/'results/act_filter_fold.csv')
    results=[]
    curves=[]
    for region in f.AREAS:
        coeff=coefficients(frame,region)
        for n in [16,32]:
            v,c=grid(region,n,coeff)
            results+=v
            curves+=c
    tab=pd.DataFrame(results)
    print(tab[(tab.layer=='triple')&(tab.n==32)].to_string(index=False))
    a.write('phase',results)
    a.write('phase_curve',curves)


if __name__=='__main__':
    run()
