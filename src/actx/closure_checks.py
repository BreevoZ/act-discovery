"""Influence, local contamination, and alternative nulls for protocol E."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .robustness import xyz
from .geometry import ARCMIN
from .inference import group_sum,weight,phase,ratio_se,random_sign_p
from .nulls import permutation,rotate_p
from .catalog import table
from .fetch import ROOT,DERIVED
from .measure import read_sample,load
from .closure import product
from .closure_result import J,evaluate,extract
from .closure_calibration import skies
from .sky_noise import correct,filters
from .dipole import external_weight
from .surroundings import moments,bin_weights


def near_act(ra,dec,cut,aperture):
    with table('act') as t:
        use=t['fixed_SNR']>=cut
        tree=cKDTree(xyz(t['RADeg'][use],t['decDeg'][use]))
    d,_=tree.query(xyz(ra.ravel(),dec.ravel()))
    return d.reshape(ra.shape)<=2*np.sin(aperture*ARCMIN/2)


def additional_nulls(z,p,w,t,a,label):
    mean,se=ratio_se(w*(z*p.conj()).real,w*t,a.block.values)
    group=group_sum(w*z*p.conj(),a.block.values)
    m,s,p_perm=permutation(z,p,w,a,n=19999)
    return dict(sample=label,n=len(a),mean=mean,se=se,rotation_p=rotate_p(group),
                permutation_p=p_perm,perm_mean=m/np.average(t,weights=w),perm_sd=s/np.average(t,weights=w),
                sign_p=random_sign_p(group.real,99999,41251))


def main():
    a=read_sample()
    data=np.load(DERIVED/'closure_result.npz')
    offsets=np.load(DERIVED/'offsets.npz')
    g,ok=skies(a)
    good=ok.sum(axis=0)>=8
    b=a[good]
    labels=pd.read_csv(DERIVED/'crossmatch.csv').loc[good]
    assert np.array_equal(b.DETUID,data['detuid']) and np.array_equal(labels.DETUID,b.DETUID)
    w,t,p,z=data['weight'],data['t'][:,J],data['p'],data['c'][:,J]
    influence=w*z*p.conj()/(w@t)
    keep=['DETUID','NAME','block','BEST_Z','M500','theta','SLOSH','CTS500']
    tab=b[keep].copy()
    tab['delta']=influence.real
    tab['cross_delta']=influence.imag
    tab['model_share']=w*t/(w@t)
    tab['full_without']=(influence.real.sum()-influence.real)/(1-tab.model_share)
    tab['max_sky_power']=np.max(abs(g[:,good]),axis=(0,2,3))
    tab.loc[tab.delta.abs().nlargest(20).index].to_csv(ROOT/'results/closure_influence.csv',index=False,float_format='%.10g')
    rows=[additional_nulls(z,p,w,t,b,'E')]
    pairs=pd.read_csv(DERIVED/'wh_pairs.csv')
    excess=moments(pairs,len(a),bin_weights(pairs.dz.values)[-1])
    rows.append(additional_nulls(excess[:,2],phase(a,'ELLIPTICITY'),weight(a),np.ones(len(a)),a,'C_WH24'))
    pd.DataFrame(rows).to_csv(ROOT/'results/extra_nulls.csv',index=False,float_format='%.10g')
    print(pd.DataFrame(rows).round(6).to_string(index=False),flush=True)
    checks=[]
    def record(name,coeff,sel,control_count=np.nan,how='stable'):
        r=coeff[sel]*p[sel].conj()
        ww=w[sel] if how=='stable' else (external_weight(b,3)*b.SLOSH.values)[sel]
        v,e=ratio_se(ww*r.real,ww*t[sel],b.block.values[sel])
        c,d=ratio_se(ww*r.imag,ww*t[sel],b.block.values[sel])
        checks.append(dict(name=name,weight=how,n=sel.sum(),control_count=control_count,
                           value=v,se=e,cross=c,cross_se=d))
    for name,sel in [('near_ACT',labels.near_ACT),('no_ACT',~labels.near_ACT),
                     ('all_clean',labels.inpaint_clean&labels.source_clean_2r),
                     ('isolated',labels.isolated),('weak_H',b.SLOSH<.3),('strong_H',b.SLOSH>=.3),
                     ('below_mass_50',b.M500<50),('size_above_4',b.theta>4)]:
        record(name,z,sel.to_numpy())
    valid=ok[:,good]
    f=extract(b)[1]
    h=filters(load('y',a)[good])
    controls=offsets['h'][:,good]
    out=[]
    for cut in [np.inf,15,8,5]:
        use=valid.copy()
        if np.isfinite(cut):
            use&=~near_act(offsets['ra'][:,good],offsets['dec'][:,good],cut,2*b.theta.values+5)
        sel=use.sum(axis=0)>=8
        count=use[:,sel].sum()
        skies0=g[:,good][:,sel]
        ok0=use[:,sel]
        raw,adj=evaluate(f[sel],skies0,ok0)
        if np.isinf(cut):
            np.testing.assert_allclose(z,adj[:,J],atol=1.e-11)
        blank=[]
        for j in range(0,len(raw),100):
            blank.append(product(skies0[:,j:j+100])[:,:,J])
        blank=np.nanmean(np.where(ok0,np.concatenate(blank,axis=1),np.nan),axis=0)
        for scheme in ('stable','original'):
            for tag,target in [('blank',blank),('adjusted',adj[:,J])]:
                entire=np.zeros(len(b),complex)
                entire[sel]=target
                record(tag+'_exclude_'+str(cut),entire,sel,count,scheme)
        nc=np.where(ok0[:,:,None],controls[:,sel],np.nan)
        result=correct(h[sel],nc)
        bb=b[sel]
        test=bb.holdout.values
        for label,power in [('scalar',2),('tensor',3)]:
            wt=(external_weight(bb,power)*bb.SLOSH.values)[test]
            v,e=ratio_se(wt*(result[label][test]*p[sel][test].conj()).real,wt,bb.block.values[test])
            out.append(dict(cut=cut,n=test.sum(),metric=label,value=v,se=e))
    pd.DataFrame(checks).to_csv(ROOT/'results/closure_checks.csv',index=False,float_format='%.10g')
    pd.DataFrame(out).to_csv(ROOT/'results/sky_exclusion.csv',index=False,float_format='%.10g')
    print(pd.DataFrame(checks).round(3).to_string(index=False))


if __name__=='__main__':
    main()
