"""R2. Separate galaxy and random contributions and model bias from smooth sloped profiles."""
import numpy as np
import pandas as pd
from numpy.polynomial.legendre import leggauss
from .radial_stats import inputs,run,OUT
from .radial_filter import EDGES,kernel,jump
from .physical_pairs import read
from .exclusion import arcmin_mpc


def substitute_coordinate(a):
    out=[]
    for b,p in read(a):
        use=abs(p['u'])<.05
        i,r,g,w=[p[key][use] for key in ['i','r','g','w']]
        D=p['D'][i]
        t=p['totals']
        w=w*np.where(g==0,1.,-t[0,1]/t[1,1])
        terms={}
        conversions={'comoving':1.+b.z.values[i],
                     'fixed_angle':arcmin_mpc(b.z.values)[i]/arcmin_mpc([.7])[0]}
        for key,v in conversions.items():
            J=jump(r*v,D*v,2.)-jump(r*v,D*v,4.)
            terms[key]=np.bincount(i,weights=.5*w*J,minlength=len(b))
        out.append(pd.DataFrame(terms))
    return pd.concat(out,ignore_index=True)


def extrapolate(rad,values,err,h=.5):
    """Two hypotheses for smooth environmental slopes. These are diagnostic, not bias bounds."""
    fits=[]
    good=(rad>1.15)&(rad<5.9)
    ok=good&(abs(rad-2.)>.25)&(abs(rad-4.)>.25)
    for kind in ['power','logpoly','inverse']:
        if kind=='power':
            model=lambda x:np.column_stack([np.ones_like(x),1./x])
        elif kind=='logpoly':
            model=lambda x:np.vander(np.log(x/3.),5)
        else:
            model=lambda x:np.vander(1./x,4)
        for cut,use in [('all',good),('masked',ok)]:
            f=np.linalg.lstsq(model(rad[use])/err[use,None],values[use]/err[use],rcond=None)[0]
            pred=model(rad[good])@f
            rms=np.sqrt(np.mean(((values[good]-pred)/err[good])**2))
            q,w=leggauss(40)
            x=.5*h*(q+1.)
            def change(e):
                return .5*h*(w*kernel(x,h))@((model(e+x)-model(e-x))@f)
            l,r=change(2.),-change(4.)
            fits.append(dict(curve=kind,fit=cut,rms=rms,inner=l,outer=r,avg=.5*(l+r)))
    return pd.DataFrame(fits)


def main():
    a,y,h=inputs()
    aux=substitute_coordinate(a)
    for r in ['2','4','avg']:
        # random_* includes its sign in the estimated excess.
        aux['data_'+r]=y['primary_'+r]-y['random_'+r]
        aux['shallow_'+r]=y['primary_'+r]-y['deep_'+r]
    for v in np.arange(1.25,3.501,.125):
        l='scan_%04d'%round(v*1000)
        r='scan_%04d'%round((v+2.)*1000)
        aux['pair_%04d'%round(v*1000)]=.5*(y[l]-y[r])
    df=run(a,aux,'validation',all_groups=True)[0]
    df.to_csv(OUT/'radial_validation.csv',index=False,float_format='%.12g')
    print(df[(df['sample']=='mixture')&(~df.measure.str.startswith('pair'))][
        ['measure','logM','logM_se','resid','resid_se','S','S_se']].round(5).to_string(index=False))
    refs=pd.read_csv(OUT/'radial_profiles.csv')
    refs=refs[(refs.variant=='primary')&(refs['sample']=='mixture')]
    result=[]
    for k in ['resid','logM','logN','S','mean']:
        r=extrapolate(refs.measure.values,refs[k].values,refs[k+'_se'].values)
        result.append(r.assign(term=k))
    s=pd.concat(result,ignore_index=True)
    s.to_csv(OUT/'radial_curvature.csv',index=False,float_format='%.12g')
    print(s.groupby('term').avg.agg(['min','max']).round(6))


if __name__=='__main__':
    main()
