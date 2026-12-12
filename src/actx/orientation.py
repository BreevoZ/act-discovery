"""Audit X-ray orientation selection without using ACT map values."""
import numpy as np
import pandas as pd
from .catalog import table,id_match
from .fetch import ROOT
from .measure import SHAPES,read_sample,sky_blocks
from .inference import phase,weight,group_sum


def outside(df):
    with table('xray') as x, table('morph') as m:
        use=~np.isin(x['DETUID'],df.DETUID)
        idx=id_match(x['DETUID'][use],m['DETUID'])
        data={key:m[key][idx].astype(float) for key in m.names if key not in ('DETUID','NAME')}
        data['block']=sky_blocks(x['RA'][use],x['DEC'][use])
        data['CTS500']=x['CTS500'][use].astype(float)
        data['RA']=x['RA'][use].astype(float)
        data['DEC']=x['DEC'][use].astype(float)
    return pd.DataFrame(data)


def audit(df,label):
    rows=[]
    bins=[]
    for k in SHAPES:
        m=int(k[1]) if k.startswith('M') else (1 if k=='SLOSH' else 2)
        a=df.loc[np.isfinite(df[k+'_THETA']+df[k+'_THETA_POS']+df[k+'_THETA_NEG']+df[k])]
        p=phase(a,k)
        ang=m*a[k+'_THETA'].values%360.
        pos=a[k+'_THETA_POS'].values
        neg=a[k+'_THETA_NEG'].values
        for how in ['equal','count','amplitude','raw','width','wrap']:
            if how=='amplitude':
                amp=a[k].values
                w=weight(a)*np.clip((1-amp if k=='ELLIPTICITY' else amp),0,1)
            else:
                w=weight(a,how,k)
            z=np.average(p,weights=w)
            # Sandwich covariance of real and imaginary parts of the weighted mean.
            residual=group_sum(w*(p-z),a.block)/w.sum()
            n=len(residual)
            xy=np.array([residual.real,residual.imag])
            cov=xy@xy.T*n/(n-1)
            vec=np.array([z.real,z.imag])
            chi2=vec@np.linalg.solve(cov,vec)
            rows.append(dict(sample=label,template=k,weight=how,n=len(a),blocks=n,
                             pos_negative=np.mean(pos<0),neg_positive=np.mean(neg>0),
                             mean_cos=z.real,mean_sin=z.imag,leakage=abs(z),
                             se_cos=np.sqrt(cov[0,0]),se_sin=np.sqrt(cov[1,1]),wald_2d=chi2))
            if how in ('raw','width','wrap','count','amplitude'):
                for l in range(0,360,15):
                    idx=(ang>=l)&(ang<l+15)
                    bins.append(dict(sample=label,template=k,weight=how,phase_deg=l+7.5,
                                     n=idx.sum(),fraction=w[idx].sum()/w.sum(),mean_relative_weight=w[idx].mean()/w.mean()))
    return pd.DataFrame(rows),pd.DataFrame(bins)


if __name__=='__main__':
    df=read_sample()
    other=outside(df)
    checks=[(df,'primary'),(other,'complement'),(other[(other.DEC<-64)|(other.DEC>24)],'outside_map'),
            (other[other.CTS500>=50],'complement50')]
    results,bins=zip(*(audit(a,label) for a,label in checks))
    out=pd.concat(results)
    out.to_csv(ROOT/'results/angle_audit.csv',index=False,float_format='%.9g')
    pd.concat(bins).to_csv(ROOT/'results/angle_bins.csv',index=False,float_format='%.9g')
    print(out.pivot_table(index=['sample','template'],columns='weight',values='leakage').round(3))
