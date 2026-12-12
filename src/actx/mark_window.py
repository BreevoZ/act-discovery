"""Exact isotropic-noise window for signed, nonuniformly weighted lensing stacks."""
import numpy as np
import pandas as pd
import ducc0
from .fetch import ROOT,DERIVED
from .lensing import WORKERS,loc,path,read_alm,taper,read
from .mark_sample import sample
from .mark_stats import design,local_residual


def window(weights,where,maximum,epsilon=1.e-9):
    """Coefficients b_lm = sum_i w_i Y_lm*(n_i)."""
    inp=np.ascontiguousarray(weights[None,:],dtype=float)
    return ducc0.sht.adjoint_synthesis_general(map=inp,spin=0,lmax=maximum,loc=where,
                                               epsilon=epsilon,nthreads=WORKERS)[0]


def modes(L):
    m=np.repeat(np.arange(L+1),np.arange(L+1,0,-1))
    ell=np.arange(len(m))-m*(2*L+1-m)//2
    return ell,np.where(m==0,1.,2.)


def cross(b,a,maximum):
    ell,mult=modes(maximum)
    return np.bincount(ell,weights=mult*(b.conjugate()*a).real)


def main():
    a=sample()
    lens=read(a)
    table=pd.read_csv(ROOT/'results/mark_stats.csv')
    output=[]
    response=[]
    for name in ['primary','cib_lens','low_mass_spec','low_mass_photo','middle_photo']:
        ok=lens['baseline_mask']>.99
        if name=='cib_lens':
            ok&=lens['cibdeproj_mask']>.99
        if name=='low_mass_spec':
            ok&=(a.mass.values<.7)&(a.spec.values==1)
        elif name=='low_mass_photo':
            ok&=(a.mass.values<.7)&(a.spec.values==0)
        elif name=='middle_photo':
            ok&=(a.mass.values>=.7)&(a.spec.values==0)
        else:
            ok&=a.primary.values
        k,g,X,Z,_=design(a,ok)
        z=local_residual(g,X,Z[:,None])[:,0]
        weights={'slope':z/(z@z),'mean':np.ones(len(z))/len(z)}
        where=loc(a.ra.values[k],a.dec.values[k])
        band='main'
        f=taper(band)
        L=len(f)-1
        keys=['baseline']
        if name=='primary':
            keys+=['tonly','polonly','curl','diff_f150_f090']
        if name=='cib_lens':
            keys+=['cibdeproj']
        B={key:window(w,where,L) for key,w in weights.items()}
        power={k:cross(b,b,L) for k,b in B.items()}
        ell=np.arange(L+1)
        for label,P in power.items():
            white=(weights[label]@weights[label])*(2*ell+1)/(4*np.pi)
            response.append(pd.DataFrame(dict(variant=name,weight=label,ell=ell,transfer=f,window=P,
                                              uncorrelated=white)))
        for key in keys:
            nl=np.loadtxt(path(key,'noise'))[:L+1,1]
            assert np.all(np.isfinite(nl)) and (nl>=0.).all()
            _,alm=read_alm(key,L)
            vals=table.loc[(table.quantity==key+'_main')&(table.variant==name)].iloc[0]
            for tag,ref,se in [('slope',vals.estimate,vals.se),('mean',vals['mean'],vals.mean_se)]:
                b=B[tag]
                w=weights[tag]
                coeff=f@cross(b,alm,L)
                direct=w@lens[key+'_main'][k]
                np.testing.assert_allclose(coeff,direct,atol=5.e-10)
                np.testing.assert_allclose(ref,direct,atol=5.e-10)
                forecast=np.sqrt((f*f*nl)@power[tag])
                shot=np.sqrt((w@w)*((f*f*nl)@(2*ell+1))/(4*np.pi))
                output.append(dict(variant=name,map=key,weight=tag,n=len(w),direct=direct,
                                   harmonic=coeff,difference=coeff-direct,empirical=se,
                                   isotropic=forecast,shot=shot,inflation=forecast/shot,
                                   ratio=se/forecast))
    result=pd.DataFrame(output)
    print(result[result.weight=='slope'].round(7).to_string(index=False))
    result.to_csv(ROOT/'results/mark_noise.csv',index=False,float_format='%.11g')
    pd.concat(response,ignore_index=True).to_csv(DERIVED/'mark_windows.csv',index=False)


if __name__=='__main__':
    main()
