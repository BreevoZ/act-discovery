"""X4. Use identical pairs for opposite displacements and test the other populations."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t
from .planck_window import load,maps,COHORTS,ORDERS,grid,designs,loc,OUT
from .planck_io import buffer,mask_values,mask,galactic
from .planck_power import filtered
from .planck_fourier import FIELDS,BANDS,read,evaluate
from .matched_analysis import holm

DELTA=4.
KEYS=FIELDS+['TT','PP','tonly','polonly']


def displace(q,offset,joint,ell,m):
    ra=(q.ra.values+offset)%360.
    dec=q.dec.values
    ok=mask(galactic(ra,dec))
    use=KEYS if joint else ['MV','TT','PP']
    valid=ok&((mask_values('baseline',ra,dec)[0]>.99) if joint else (buffer(ra,dec)>1.))
    wh=loc(ra,dec)
    ans={}
    for band in BANDS:
        values=filtered(ell,m[[KEYS.index(k) for k in use]],grid()[band],wh)
        for key,v in zip(use,values.T):
            ans[key+'_'+band]=v
        if joint:
            ans['gap_'+band]=ans['MV_'+band]-ans['baseline_'+band]
    return valid,pd.DataFrame(ans)


def compare(f,tag,meta,n):
    p=len(f.names)//2
    z=f.scores[:,:p]-f.scores[:,p:]
    h=f.mean[:p]-f.mean[p:]
    B=len(f.block)
    s=np.linalg.norm(z,axis=0)*np.sqrt(B/(B-1.))
    for j,k in enumerate(f.names[:p]):
        field,band=k.rsplit('_',1)
        yield dict(**meta,ordering=tag,n=n,blocks=B,field=field,band=band,plus=f.mean[j],minus=f.mean[j+p],
                   delta=h[j],se=s[j],t=h[j]/s[j],p=2.*t.sf(abs(h[j]/s[j]),B-1),
                   corr=f.cov[j,j+p]/(f.se[j]*f.se[j+p]),effective=np.sum(z[:,j]**2)**2/np.sum(z[:,j]**4))


def run():
    t=monotonic()
    a,_=load()
    ell,m=maps(which=KEYS)
    out=[]
    for area in ['distant','joint']:
        for sample in COHORTS:
            k=(a.cohort==sample)&a[area]
            q=a[k].reset_index(drop=True)
            joint=area=='joint'
            hp,vp=displace(q,DELTA,joint,ell,m)
            hm,vm=displace(q,-DELTA,joint,ell,m)
            y=pd.concat([vp,vm.add_prefix('other_')],axis=1)
            check=joint or sample=='main'
            if check:
                _,h,_=read(sample,area)
                pred=evaluate(h.sum(axis=0),[DELTA,-DELTA])
            for name,u in [('same',np.ones(len(q),bool)),('both',hp&hm)]:
                r=q[u].reset_index(drop=True)
                v=y[u].reset_index(drop=True)
                for tag,d in designs(r):
                    f=d.evaluate(v)
                    info=dict(sample=sample,area=area,region=name)
                    rows=list(compare(f,tag,info,len(r)))
                    if check and name=='same':
                        for j,row in enumerate(rows):
                            if row['field'] in FIELDS:
                                z=pred[ORDERS.index(tag),FIELDS.index(row['field']),BANDS.index(row['band'])]
                                np.testing.assert_allclose(z,[row['plus'],row['minus']],atol=2.e-10)
                    out.extend(rows)
            print(area,sample,len(q),round(monotonic()-t,1),flush=True)
    s=pd.DataFrame(out)
    for region in ['same','both']:
        k=s.region==region
        s.loc[k,'holm']=holm(s.loc[k,'p'].values)
    s.to_csv(OUT/'pr4_both.csv',index=False,float_format='%.12g')
    z=s.query('region=="both" & ordering=="B_at_M" & band=="long" & field in ("MV","baseline","gap")')
    print(z[['sample','area','field','n','delta','se','t','holm']].round(6).to_string(index=False))


if __name__=='__main__':
    run()
