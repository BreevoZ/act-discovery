"""Z113. Score the same peak ratio using non-ASKAP baseline fluxes."""
import numpy as np
from . import racs_peak_bands as b

BASIS=['old','total','peak','joint','jointpeak']
TERMS={k:{k:1.,k+'_k':-1.} for k in BASIS}
for first,last in [('total','old'),('peak','old'),('total','peak'),
                   ('total','joint'),('peak','jointpeak')]:
    TERMS[first+'_vs_'+last]={**TERMS[first],last:-1.,last+'_k':1.}
TERMS['old_to_total']=dict(old=1.,total=-1.)
TERMS['total_to_peak']=dict(total=1.,peak=-1.)
TERMS['plus_old']=dict(total=1.,joint=-1.)


def support(v,limit):
    if limit not in [5,10]:
        raise ValueError('match radius')
    mask=v['n'+str(limit)]&v['s'+str(limit)]
    if (mask&~(v.n10&v.s10)).any() or not v.B[mask].notna().all():
        raise ValueError('missing match')
    return mask.values


def designs(v):
    old=b.a.base(v.s_flux.values,v.B.values)
    total=b.mixed(v,0.,0.)
    peak=b.mixed(v,1.,1.)
    z={}
    for name,mat in zip(BASIS,[old,total,peak,np.c_[total,old[:,1:]],np.c_[peak,old[:,1:]]],strict=True):
        z[name]=mat
        z[name+'_k']=np.c_[mat,b.a.addition(v.K.values,mat)]
    return z


def flow(v,y):
    rows=[]
    for key,g in [('all',np.ones(len(y),bool)),('overlap',v.dec.values< -30.),
                  ('sumss',v.s10.values),('nvss',v.n10.values),
                  ('both10',support(v,10)),('both5',support(v,5))]:
        u=v[g]
        q=u[u.s10&u.n10]
        rows.append(dict(case=key,n=g.sum(),sky_min=u.dec.min(),sky_max=u.dec.max(),
               events=int(y[g].sum()),mean_k=u.K.mean(),sd_k=u.K.std(),
               sumss=u.s10.sum(),nvss=u.n10.sum(),both=len(q),flat=(u.alphaT>=-.5).sum(),
               corr_tk=u.alphaT.corr(u.K),corr_pk=u.alphaP.corr(u.K),
               corr_bk=q.B.corr(q.K),corr_bt=q.B.corr(q.alphaT),corr_bp=q.B.corr(q.alphaP)))
    return rows


def run():
    v,y=b.a.sky(b.a.collect(),'north')
    g=support(v,10)
    if not np.all((v.dec.values[g]>=-40.)&(v.dec.values[g]< -30.)):
        raise ValueError('coverage')
    for k in ['s_row','n_row']:
        if not v.loc[g,k].is_unique:
            raise ValueError('duplicate')
    np.testing.assert_allclose(v.B[g],np.log(v.n_flux[g]/v.s_flux[g])/np.log(1400./843.),atol=1.e-12)
    info=flow(v,y)
    def one(limit):
        h=support(v,limit)
        t=v[h].reset_index(drop=True)
        res=b.analyze(t,y[h],dict(radius=limit),designs(t),TERMS)
        print(limit,len(t),int(y[h].sum()),{r['term']:round(r['value'],4)
            for r in res['main'] if r['score']=='log'},flush=True)
        return res
    with b.ThreadPoolExecutor(max_workers=2) as pool:
        runs=list(pool.map(one,[10,5]))
    b.save('peak_legacy',runs)
    b.a.write('legacy_flow',info)


if __name__=='__main__':
    run()
