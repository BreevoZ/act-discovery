"""Follow up a nominally nonzero control dipole in the tSZ-deprojected ACT T map."""
import numpy as np
import pandas as pd
from .sky_noise import positions
from .measure import read_sample,load,sky_blocks,ring_data
from .aperture import H
from .higher_photons import q
from .higher_analysis import data
from .fetch import DERIVED,ROOT
from .inference import weight,holm,group_sum,ratio_se,random_sign_p


def project(ra,dec,theta,radial=32,angular=64):
    r=(np.arange(radial)+.5)*H/radial
    c=ring_data('tsznull',ra,dec,theta,r=r,angular=angular,maximum=1)
    return c[:,:,1]@(q(r)[:,0]*2*np.pi*r*H/radial)


def extract(a,b,key):
    if key=='local':
        s=np.load(DERIVED/'offsets.npz')
        assert np.array_equal(a.DETUID,s['detuid'])
        ra,dec,ok=[s[name] for name in ['ra','dec','ok']]
    else:
        seed,lo,hi={'outer':(350917,250,340),'far':(884296,400,500)}[key]
        ra,dec,ok=positions(a,n=32,seed=seed,lo=lo,hi=hi)
    sky=np.full((len(ra),len(b)),np.nan+0j)
    for j,row in enumerate(ok[:,b.index]):
        i=b.index[row]
        sky[j,row]=project(ra[j,i],dec[j,i],b.theta.values[row])
    print(key,'controls',np.isfinite(sky).sum(),flush=True)
    return sky


def main():
    a=read_sample()
    b,X,_,_,Y=data(a,key='tsznull')
    x=X[:,0]
    y=Y[:,0]
    test=project(b.RA_XFIT.values,b.DEC_XFIT.values,b.theta.values)
    w=weight(b)
    block=b.block.values
    diff=test-y
    print('Projection error RMS fraction',np.linalg.norm(diff)/np.linalg.norm(y),flush=True)
    assert np.linalg.norm(diff)<.003*np.linalg.norm(y)
    old=np.load(DERIVED/'control_independent_tsznull.npz')
    assert np.array_equal(old['detuid'],a.DETUID)
    controls={'target':y[None,:],'error':diff[None,:],'initial':old['moments'][:,b.index,0]}
    for key in ['local','outer','far']:
        controls[key]=extract(a,b,key)
    np.savez(DERIVED/'temperature_check.npz',detuid=np.array(b.DETUID,dtype=str),**controls)
    rows=[]
    for key,u in controls.items():
        mask=np.isfinite(u)
        sel=mask.sum(axis=0)>=min(8,len(u))
        z=np.nanmean(u[:,sel],axis=0)*x[sel].conj()
        t=b.loc[sel]
        wt=w[sel]
        for width in [6,12,24]:
            blocks=sky_blocks(t.RA_XFIT.values,t.DEC_XFIT.values,width=width)
            r,se=ratio_se(wt*z.real,wt,blocks)
            cross,sem=ratio_se(wt*z.imag,wt,blocks)
            score=group_sum(np.c_[wt*z.real,wt*z.imag,wt],blocks)
            prob=random_sign_p(score[:,:2],99999,197427)
            leave=score.sum(axis=0)-score
            loo=leave[:,0]/leave[:,2]
            mat=u[:,sel]*x[sel].conj()
            val=(np.nan_to_num(mat.real)@wt)/(mask[:,sel]@wt)
            rows.append(dict(group=key,width=width,blocks=len(score),n=len(t),n_sky=mask[:,sel].sum(),
                             mean=r,se=se,cross=cross,cross_se=sem,p=prob[0],cross_p=prob[1],
                             min_leave=loo.min(),max_leave=loo.max(),positive=(val>0).sum(),
                             largest_abs=np.max(abs(wt*z.real))/wt.sum()))
    out=pd.DataFrame(rows)
    sel=(out.width==6)&out.group.isin(['local','outer','far'])
    out.loc[sel,'holm_3']=holm(out.loc[sel,'p'])
    out.to_csv(ROOT/'results/temperature_control.csv',index=False,float_format='%.10g')
    print(out[out.width==6].round(7).to_string(index=False))


if __name__=='__main__':
    main()
