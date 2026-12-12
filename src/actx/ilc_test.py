"""Z2b. Diagnose a three-map ILC identity. Map-space prediction is not response identification."""
import numpy as np
import pandas as pd
from .ilc_cov import read,BANDS,SETUPS
from .velocity_data import OUT


def fit(m):
    """OLS B = p Y + gamma T. Also evaluate the common-covariance predictions."""
    b,y,t=m[...,0,0],m[...,1,1],m[...,2,2]
    by,bt,yt=m[...,0,1],m[...,0,2],m[...,1,2]
    p=(by-bt*yt/t)/(y-yt*yt/t)
    g=(bt-p*yt)/t
    q=np.divide(1.-g,p,out=np.full_like(g,np.nan),where=p!=0.)
    return dict(B=b,Y=y,T=t,rho=yt/np.sqrt(y*t),p=p,gamma=g,q=q,p_cov=by/y,q_cov=by/b,
                q_C=m[...,0,3]/b,q_S=m[...,0,4]/b,delta=b+t-2.*bt)


def error(m,p,g):
    u=np.stack([np.ones_like(p),-p,-g],axis=-1)
    return np.einsum('...i,...ij,...j->...',u,m[...,:3,:3],u)


def pool(data,where=None,sector=None):
    if where is None:
        where=np.ones(len(data['x']),bool)
    w=data['weight'][where]
    if not len(w):
        raise ValueError('No patches')
    cov=np.tensordot(w/w.sum(),data['power'][where],axes=1)
    return cov.sum(axis=0) if sector is None else cov[sector]


def cross(data):
    train=[]
    errs=[]
    for k in range(4):
        use=data['fold']!=k
        p=fit(pool(data,use))
        m=pool(data,~use)
        w=data['weight'][~use].sum()/data['weight'].sum()
        e1=error(m,p['p'],p['gamma'])
        e2=error(m,p['p_cov'],1.-p['p_cov']*p['q_cov'])
        errs.append(w*np.stack([e1,e2]))
        train.append(p)
    return train,np.sum(errs,axis=0)


def table(data,label):
    settings=[('all',None,None),('horizontal',None,0),('vertical',None,1)]
    for k in range(4):
        settings.append(('train'+str(k),data['fold']!=k,None))
    settings+=[('south',data['dec']<0.,None),('north',data['dec']>=0.,None)]
    # Rank estimates of map noise by small-scale power (also responds to sky variation).
    m=data['power'].sum(axis=1)
    level=m[:,(BANDS>=8000)&(BANDS<12000),0,0].sum(axis=1)
    for name,w in [('quiet',level<np.quantile(level,.25)),('loud',level>np.quantile(level,.75))]:
        settings.append((name,w,None))
    train,err=cross(data)
    for name,r,d in settings:
        c=pool(data,r,d)
        a=fit(c)
        e=error(c,a['p'],a['gamma'])
        if name=='all':
            a.update(cross=err[0]/a['B'],cross_delta=err[0]/a['delta'],
                     cov_delta=err[1]/a['delta'],q_disp=np.std([t['q'] for t in train],axis=0))
        for i,l in enumerate(BANDS):
            yield dict(setup=label,group=name,ell=l,n=len(m) if r is None else r.sum(),
                       **{k:v[i] for k,v in a.items()},residual=e[i]/a['B'][i],
                       fraction=e[i]/a['delta'][i])


def main():
    a=pd.DataFrame([r for label,*_ in SETUPS for r in table(read(label),label)])
    a.to_csv(OUT/'ilc_spectra.csv',index=False,float_format='%.12g')
    t=a[(a.setup=='primary')&(a.group=='all')]
    print(t[['ell','B','rho','p','gamma','q','p_cov','q_cov','q_C','q_S','cross_delta','cov_delta']].round(4).to_string(index=False))


if __name__=='__main__':
    main()

