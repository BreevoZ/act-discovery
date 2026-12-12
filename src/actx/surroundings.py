"""Protocol C. Compare inner X-ray directions with outer optical neighbors and SZ pressure."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .fetch import raw,DERIVED,ROOT
from .measure import read_sample,ring_data,mask_extrema,annulus,PRIMARY
from .inference import weight,phase,group_sum,random_sign_p,holm,ratio_se,summarize
from .geometry import vector,ARCMIN
from .robustness import xyz

R_OUT=(np.arange(60)+.5)*.05+2
SPEC=['spec_z_boot','cg_spec_z']


def wh_table():
    """Wen & Han 2024, machine-readable Table 2. Byte positions are one-based inclusive."""
    cols=[(1,7),(29,37),(39,47),(50,55),(58,58),(81,85),(88,93),(96,100),(102,104),(107,111)]
    names=['id','ra','dec','z','spec','r500','richness','mass','Ngal','gamma']
    dtype=np.dtype(dict(names=names,formats=[f'S{j-i+1}' for i,j in cols],
                        offsets=[i-1 for i,j in cols],itemsize=133))
    with raw('wh').open('rb') as stream:
        for _ in range(56):
            stream.readline()
        records=np.frombuffer(stream.read(),dtype=dtype)
    assert len(records)==1581179
    w=pd.DataFrame({key:records[key].astype(int if key in ['id','spec','Ngal'] else float) for key in names})
    assert w.id.is_unique and w.spec.isin([0,1]).all()
    w.loc[w.gamma==9.99,'gamma']=np.nan
    return w


def pairs(a,w,lo=2,hi=5):
    ra,dec,scale,z=(a[k].to_numpy() for k in ('RA_XFIT','DEC_XFIT','theta','BEST_Z'))
    t=cKDTree(xyz(w.ra.values,w.dec.values))
    nb=t.query_ball_point(xyz(ra,dec),2*np.sin(hi*scale*ARCMIN/2))
    host=np.repeat(np.arange(len(a)),list(map(len,nb)))
    j=np.concatenate(nb).astype(int)
    v=vector(ra[host],dec[host],w.ra.values[j],w.dec.values[j])/scale[host]
    dz=(w.z.values[j]-z[host])/(1+z[host])
    keep=(abs(v)>=lo)&(abs(v)<hi)
    return pd.DataFrame(dict(host=host[keep],companion=j[keep],radius=abs(v[keep]),
                             phi=np.angle(v[keep]),dz=dz[keep],spec=w.spec.values[j[keep]]>0))


def bin_weights(dz,half=.02):
    near=(np.abs(dz)<half).astype(float)
    front=((dz<=-.04)&(dz>-.08)).astype(float)
    back=((dz>=.04)&(dz<.08)).astype(float)
    return near,front,back,near-(front+back)*half/.04


def moments(p,n,coeff):
    """One row per host including those without any companions."""
    out=np.zeros((n,3),complex)
    angle=np.exp(1j*p.phi.values)
    for m in range(3):
        np.add.at(out[:,m],p.host.values,coeff*angle**m)
    return out


def estimates(a,vals,variant,field,primary=False):
    rows=[]
    block=a.block.to_numpy()
    w=weight(a)
    for m,name in enumerate(PRIMARY[:2],1):
        z=vals[:,m]*phase(a,name).conj()
        fields=summarize(z.real,w,block,draws=9999 if primary else 0)
        fields['B'],fields['B_se']=ratio_se(w*z.imag,w,block)
        fields['monopole'],fields['monopole_se']=ratio_se(w*vals[:,0].real,w,block)
        if primary:
            fields['p']=random_sign_p(group_sum(w*z.real,block),199999,14581)
        rows.append(dict(field=field,variant=variant,m=m,**fields))
    return rows


def optical(a):
    w=wh_table()
    p=pairs(a,w)
    p.to_csv(DERIVED/'wh_pairs.csv',index=False)
    near,fore,back,delta=bin_weights(p.dz.values)
    mult=p.loc[near>0].companion.value_counts()
    print('Hosts',len(a),'pairs',len(p),'near',near.sum(),'foreground',fore.sum(),'background',back.sum(),
          'unique near',len(mult),'max uses',mult.max(),flush=True)
    rows=[]
    x_spec=a.BEST_Z_TYPE.str.strip().isin(SPEC).to_numpy()
    keep_once=~p.companion.duplicated(keep=False).values
    for name,coeff,ok in [('excess',delta,None),('near',near,None),('foreground',fore,None),
                          ('background',back,None),('neighbor_spec',delta*p.spec.values,None),
                          ('host_spec',delta,x_spec),('both_spec',delta*p.spec.values,x_spec),
                          ('window_0.01',bin_weights(p.dz.values,.01)[-1],None),
                          ('window_0.03',bin_weights(p.dz.values,.03)[-1],None),
                          ('noshare',delta*keep_once,None),('inner',delta*(p.radius.values<3.5),None),
                          ('outer',delta*(p.radius.values>=3.5),None),
                          ('low_z',delta,a.BEST_Z.values<.25),('high_z',delta,a.BEST_Z.values>=.25),
                          ('dense',delta,None)]:
        if name=='dense':
            coeff=coeff*(w.Ngal.values[p.companion.values]>=20)
        if ok is None:
            ok=np.ones(len(a),bool)
        d=moments(p,len(a),coeff)
        rows+=estimates(a.loc[ok],d[ok],name,'WH24',primary=name=='excess')
    return rows


def wide(a,key='y'):
    ok=mask_extrema('mask',a.RA_XFIT.values,a.DEC_XFIT.values,5*a.theta.values)[:,0]>.99
    b=a[ok]
    c=ring_data(key,b.RA_XFIT,b.DEC_XFIT,b.theta,r=R_OUT,angular=256,maximum=4)
    assert np.isfinite(c).all()
    np.savez(DERIVED/f'{key}_outer.npz',detuid=np.array(b.DETUID,dtype=str),c=c,r=R_OUT)
    return ok,b,c


def pressure(a):
    ok,b,c=wide(a)
    vals=annulus(c,2,5,R_OUT)
    out=estimates(b,vals,'full','y',primary=True)
    for name,idx in [('low_z',b.BEST_Z<.25),('high_z',b.BEST_Z>=.25),('bright',b.CTS500>=200),
                     ('faint',b.CTS500<200),('resolved',b.theta>=5),('small',b.theta<5)]:
        out+=estimates(b.loc[idx],vals[idx],name,'y')
    for lo in np.arange(2,5,.5):
        out+=estimates(b,annulus(c,lo,lo+.5,R_OUT),f'r_{lo:.1f}_{lo+.5:.1f}','y')
    return out


def main():
    a=read_sample()
    rows=optical(a)+pressure(a)
    t=pd.DataFrame(rows)
    idx=t.p.notna()
    assert idx.sum()==4
    t.loc[idx,'holm_4']=holm(t.p[idx].values)
    t.to_csv(ROOT/'results/surroundings.csv',index=False,float_format='%.10g')
    print(t.loc[idx].round(6).to_string(index=False))


if __name__=='__main__':
    main()
