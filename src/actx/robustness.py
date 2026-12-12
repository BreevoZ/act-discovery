"""Sensitivity to centers, masks, mapmaking, weighting and X-ray selection."""
import argparse
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .catalog import table,id_match
from .fetch import ROOT,DERIVED,raw
from .geometry import vector
from .measure import read_sample,load,mask_extrema,save,annulus,PRIMARY
from .inference import weight,phase,ratio_se,group_sum
from .confirm import quantities


def xyz(a,d):
    a,d=np.deg2rad(a),np.deg2rad(d)
    return np.column_stack((np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)))


def match_catalog(a,d,z,ra,dec,redshift,limit,tol=.04):
    """Nearest redshift-compatible neighbor inside limit in arcmin."""
    t=cKDTree(xyz(ra,dec))
    rows=t.query_ball_point(xyz(a,d),2*np.sin(np.deg2rad(limit/60)/2))
    closest=np.full(len(a),-1,dtype=int)
    distance=np.full(len(a),np.inf)
    for i,idx in enumerate(rows):
        if not idx:
            continue
        idx=np.array(idx)
        idx=idx[np.abs(redshift[idx]-z[i])<=tol*(1+z[i])]
        if len(idx):
            dist=abs(vector(a[i],d[i],ra[idx],dec[idx]))
            closest[i]=idx[np.argmin(dist)]
            distance[i]=np.min(dist)
    return closest,distance


def crossmatch(df):
    a,d,z,r=(df[k].to_numpy() for k in ('RA_XFIT','DEC_XFIT','BEST_Z','theta'))
    with table('act') as act:
        idx,dist=match_catalog(a,d,z,act['RADeg'],act['decDeg'],act['redshift'],np.minimum(5.,.75*r))
        match=idx>=0
        out=pd.DataFrame(dict(DETUID=df.DETUID,near_ACT=match,
                              act_name=np.where(match,act['name'][idx],''),
                              distance_arcmin=np.where(match,dist,np.nan),
                              snr=np.where(match,act['fixed_SNR'][idx],np.nan),
                              flags=np.where(match,act['flags'][idx],-1),
                              act_ra=np.where(match,act['RADeg'][idx],np.nan),
                              act_dec=np.where(match,act['decDeg'][idx],np.nan)))
    with table('xray') as x:
        # Isolation is based on other projected extended objects, independent of redshift.
        k=id_match(df.DETUID,x['DETUID'])
        t=cKDTree(xyz(x['RA_XFIT'],x['DEC_XFIT']))
        pairs=t.query_ball_point(xyz(a,d),2*np.sin(np.deg2rad(3*r/60)/2))
        out['isolated']=np.array([len(set(js)-{i})==0 for i,js in zip(k,pairs)])
    out['detect_shift']=abs(vector(a,d,df.RA.values,df.DEC.values))/r
    out['inpaint_clean']=mask_extrema('inpaint',a,d,2*r)[:,0]>.99
    if raw('sources').exists():
        out['source_clean']=mask_extrema('sources',a,d,r)[:,0]>.99
        out['source_clean_2r']=mask_extrema('sources',a,d,2*r)[:,0]>.99
    if raw('mask4').exists():
        out['v4_clean']=mask_extrema('mask4',a,d,2*r)[:,0]>.99
    out.to_csv(DERIVED/'crossmatch.csv',index=False)
    return out


def center(df,ra,dec,tag):
    """For secondary centers only, mark missing or masked centers before extraction."""
    a,d=df.RA_XFIT.to_numpy(),df.DEC_XFIT.to_numpy()
    size=df.theta.to_numpy()
    valid=np.isfinite(ra)&np.isfinite(dec)&(np.abs(dec)<=90)&(ra>=0)&(ra<=360)
    sep=np.full(len(df),np.inf)
    sep[valid]=abs(vector(a[valid],d[valid],ra[valid],dec[valid]))/size[valid]
    ok=(sep<=.5)&np.isfinite(sep)
    use=ok.copy()
    use[ok]=mask_extrema('mask',ra[ok],dec[ok],2*size[ok])[:,0]>.99
    changed=df[['DETUID','theta']].assign(ra_new=np.where(use,ra,a),dec_new=np.where(use,dec,d))
    save('y',changed,tag,ra='ra_new',dec='dec_new')
    return use


def summary(df,c,variant,use=None,how='count',names=PRIMARY,unit='micro-y'):
    if use is None:
        use=np.ones(len(df),bool)
    a=df.loc[use]
    u=c[use]
    vals=annulus(u)
    back=annulus(u,1.5,2)
    blocks=a.block.to_numpy()
    rows=[]
    for m,name in enumerate(names,1):
        w=weight(a,how,name)
        v=vals[:,m]*phase(a,name).conj()
        e,err=ratio_se(w*v.real,w,blocks)
        b,berr=ratio_se(w*v.imag,w,blocks)
        mono=np.average((vals[:,0]-back[:,0]).real,weights=w)
        rows.append(dict(variant=variant,template=name,m=m,unit=unit,n=len(a),blocks=len(np.unique(blocks)),
                         estimate=e,se=err,cross=b,cross_se=berr,monopole=mono))
    if names==PRIMARY and how=='count' and unit=='micro-y':
        for label,v,w,d in quantities(a,u):
            e,err=ratio_se(w*v.real,w,blocks)
            b,berr=ratio_se(w*v.imag,w,blocks)
            f,sf=ratio_se(w*v.real,w*d,blocks)
            rows.append(dict(variant=variant,template=label,m=1,unit='micro-y^'+('2' if label=='scalar' else '3'),
                             n=len(a),blocks=len(np.unique(blocks)),estimate=e,se=err,cross=b,cross_se=berr,
                             shift=f,shift_se=sf))
    return rows


def variations(df,core=False):
    a=crossmatch(df)
    c=load('y',df)
    rows=summary(df,c,'base')
    for how in ['raw','width','wrap','equal']:
        rows+=summary(df,c,'weights_'+how,how=how)
    rows+=summary(df,c,'M1_M2',names=['M1','M2'])
    for label,idx in [('z_low',df.BEST_Z<.2),('z_high',df.BEST_Z>=.2),
                      ('size_small',df.theta<4),('size_large',df.theta>=4),
                      ('bright',df.CTS500>=200),('faint',df.CTS500<200),
                      ('x_clean',(df.EXT_LIKE>6)&(df.DET_LIKE_0>40)&(df.PCONT<.05)),
                      ('isolated',a.isolated),('crowded',~a.isolated),
                      ('act_match',a.near_ACT),('no_act_match',~a.near_ACT),
                      ('act_high',(a.snr>5.5)&(a['flags']==0)),
                      ('inpaint_clean',a.inpaint_clean),('small_center_shift',a.detect_shift<.05),
                      ('strong_slosh',df.SLOSH>.3),('weak_slosh',df.SLOSH<=.3),
                      ('elongated',df.ELLIPTICITY<.6),('rounder',df.ELLIPTICITY>=.6)]:
        rows+=summary(df,c,label,idx)
    for name in ['y_cubic','y_detect','cib']:
        rows+=summary(df,load(name,df),name)
    if not core:
        for label,idx in [('source_clean',a.source_clean),('all_clean',a.source_clean_2r & a.inpaint_clean),
                          ('v4_region',a.v4_clean)]:
            rows+=summary(df,c,label,idx)
        for name in ['cib2','y4','cib4','tsznull']:
            use=a.v4_clean if name in ['y4','cib4','tsznull'] else None
            rows+=summary(df,load(name,df),name,use,unit='uK' if name=='tsznull' else 'micro-y')
        with table('opt') as t:
            idx=id_match(df.DETUID,t['DETUID'])
            for name in ('OPT','BCG'):
                tag='_'+name.lower()
                ok=center(df,t['RA_'+name][idx],t['DEC_'+name][idx],tag)
                rows+=summary(df,c,'base'+tag,ok)
                rows+=summary(df,load('y'+tag,df),'center'+tag,ok)
        ok=center(df,a.act_ra.to_numpy(),a.act_dec.to_numpy(),'_act')
        rows+=summary(df,c,'base_act',ok)
        rows+=summary(df,load('y_act',df),'center_act',ok)
    return pd.DataFrame(rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--core',action='store_true')
    args=p.parse_args()
    df=read_sample()
    out=variations(df,core=args.core)
    out.to_csv((DERIVED if args.core else ROOT/'results')/'robustness.csv',index=False,float_format='%.9g')
    t=out.groupby('variant',sort=False).n.min()
    print(pd.concat([t,out.pivot(index='variant',columns='template',values='estimate')],axis=1).round(3).to_string())
