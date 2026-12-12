"""Projection and count-normalization sensitivity of cross-tracer moments."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .catalog import table,id_match
from .robustness import xyz
from .geometry import vector,ARCMIN
from .measure import read_sample
from .response_ratio import signal
from .ratios import estimate
from .inference import weight,ratio_se,group_sum,random_sign_p
from .photons import read
from .higher_analysis import data
from .fetch import DERIVED,ROOT


def neighbors(a):
    with table('xray') as t:
        ra,dec,z,cts,exp=[t[k].astype(float) for k in ('RA_XFIT','DEC_XFIT','BEST_Z','CTS500','EXP')]
        det=t['DETUID'].astype(str)
        names=t['NAME'].astype(str)
        spec=t['BEST_Z_TYPE'].astype(str)
    idx=id_match(a.DETUID,det)
    r=cKDTree(xyz(ra,dec))
    near=r.query_ball_point(xyz(a.RA_XFIT.values,a.DEC_XFIT.values),2*np.sin(5*a.theta.values*ARCMIN/2))
    i=np.repeat(np.arange(len(a)),list(map(len,near)))
    j=np.concatenate(near).astype(int)
    other=idx[i]!=j
    i,j=i[other],j[other]
    v=vector(a.RA_XFIT.values[i],a.DEC_XFIT.values[i],ra[j],dec[j])
    dz=(z[j]-a.BEST_Z.values[i])/(1+a.BEST_Z.values[i])
    pairs=pd.DataFrame(dict(i=i,j=j,DETUID=a.DETUID.values[i],neighbor=det[j],name=names[j],z=z[j],
                            redshift_type=np.char.strip(spec[j]),sep=abs(v),r=abs(v)/a.theta.values[i],
                            phi=np.angle(v),dz=dz,cts=cts[j],exp=exp[j],ra=ra[j],dec=dec[j]))
    pairs.to_csv(DERIVED/'projected_clusters.csv',index=False)
    return pairs


def classes(a,pairs):
    closest=np.full(len(a),np.inf)
    np.minimum.at(closest,pairs.i.values,pairs.r.values)
    ok=(pairs.r<=1.3)
    def near(cond):
        return np.isin(a.index,pairs.i[ok&cond])
    close=near(abs(pairs.dz)<.02)
    far=near(abs(pairs.dz)>=.05)
    middle=near(~((abs(pairs.dz)<.02)|(abs(pairs.dz)>=.05)))
    out={'all':np.ones(len(a),bool),'inside':closest<=1.3,'outside':closest>1.3,
         'compatible':close&~far&~middle,'discordant':far&~close&~middle,
         'mixed':(closest<=1.3)&(middle|(close&far)),
         'ring':(closest>1.3)&(closest<=3.),'isolated':closest>3.,
         'any_discordant':far,'any_compatible':close,'exclude_discordant':~far}
    assert np.all(sum(out[k].astype(int) for k in ['compatible','discordant','mixed','ring','isolated'])==1)
    for r in [.5,.8,1.,1.6,2.,2.5,4.]:
        out[f'beyond_{r}']=closest>r
    return out


def weights(a,tab):
    n=tab.n_used.to_numpy(float)
    assert (n[tab.reason=='ok']>=2).all()
    w=weight(a)
    return dict(catalog=w,conditional=w*a.CTS500.values**2/np.maximum(1.,n*(n-1)))


def compare(a,d,groups,ww,model):
    rows=[]
    for name,w in ww.items():
        ok=d.valid.values
        total=(w[ok]@d.N.values[ok].real,w[ok]@d.D.values[ok])
        for label,idx in groups.items():
            use=ok&idx
            if use.sum()<10:
                continue
            n=d.N.values[use]
            den=d.D.values[use]
            u=w[use]
            block=a.block.values[use]
            result=estimate(n.real,den,u,block,draws=9999)
            result['frac_num']=(u@n.real)/total[0]
            result['frac_den']=(u@den)/total[1]
            result['max_den_share']=np.max(abs(u*den))/abs(u@den)
            result['cross'],result['cross_se']=ratio_se(u*n.imag,u*den,block)
            result['null_unit_p']=random_sign_p(group_sum(u*(n.real-den),block),49999,40065)
            result['unit_score'],result['unit_se']=ratio_se(u*(n.real-den),u,block)
            rows.append(dict(group=label,weight=name,model=model,**result))
    return rows


def angular(a,groups,ww):
    b,X,A,L,Y=data(a)
    rows=[]
    for m in range(1,5):
        r=X[:,m-1].conj()*Y[:,m-1]
        for name in ('catalog','conditional'):
            w=ww['catalog'][b.index]
            if name=='conditional':
                # Only one photon enters these linear statistics.
                tab=read(a).loc[b.index]
                w=w*b.CTS500.values/tab.n_used.values
            total=w@r.real
            for label,sel in groups.items():
                use=sel[b.index]
                u=w[use]
                z=r[use]
                block=b.block.values[use]
                val,se=ratio_se(u*z.real,u,block)
                q,sq=ratio_se(u*z.imag,u,block)
                prob=random_sign_p(group_sum(u*z.real,block),19999,25362)
                rows.append(dict(m=m,weight=name,group=label,n=use.sum(),mean=val,se=se,cross=q,cross_se=sq,
                                 fraction=(u@z.real)/total,nominal_p=prob))
    return pd.DataFrame(rows)


def main():
    a=read_sample()
    tab=read(a)
    pairs=neighbors(a)
    groups=classes(a,pairs)
    check=pd.read_csv(DERIVED/'crossmatch.csv')
    assert np.array_equal(groups['isolated'],check.isolated)
    ww=weights(a,tab)
    rows=[]
    for label,emp in [('nominal',None),('empirical','catalog'),('bright_psf','bright')]:
        d=signal(a,emp=emp)
        rows.extend(compare(a,d,groups,ww,label))
    result=pd.DataFrame(rows)
    result.to_csv(ROOT/'results/projection_ratio.csv',index=False,float_format='%.10g')
    print(result[(result.model=='empirical')&~result.group.str.startswith('beyond')][
        ['group','weight','n','alpha','se','set95','left','right','frac_num','frac_den','null_unit_p']].round(4).to_string(index=False),flush=True)
    alt=angular(a,groups,ww)
    alt.to_csv(ROOT/'results/projection_harmonics.csv',index=False,float_format='%.10g')
    print(alt[(alt.m>=3)&alt.group.isin(['all','inside','outside','isolated'])].round(7).to_string(index=False))


if __name__=='__main__':
    main()
