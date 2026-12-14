"""Z69. Held-out spatial predictions from the unconstrained equatorial products."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_blackbody as m,ilc_prediction as algebra
from .compact import write_csv

b,p=m.b,m.e.p
K=len(b.FEATURES)
IN,T=algebra.indices(K)
MODELS=['B','scalar','full','supervised']
CENTRAL=2
LABELS=['low','bright','5_10','10_20','20_50','50_100','100_200','200_500','all']
CRITICAL=.05/6.


def write(key,rows):
    write_csv(b.o.ROOT/'results'/('radio_predict_'+key+'.csv'),pd.DataFrame(rows))


@dataclass
class Survey:
    cells: np.ndarray
    training: np.ndarray
    grams: dict
    n: np.ndarray
    x: np.ndarray
    labels: list


def survey(data,cut='main',train='all',labels=LABELS):
    """Compress all control sums to their original sky cell."""
    cells,idx=np.unique(data['cell'],return_inverse=True)
    def pool(y,ok):
        x=np.zeros((len(cells),)+y.shape[1:])
        np.add.at(x,idx[ok],y[ok])
        return x
    _,keep=m.subset(data,train,'main')
    training=pool(data['ref'],keep)
    n=[]
    x=[]
    for label in labels:
        j,sel=m.subset(data,label,cut)
        n.append(pool(data['n'][:,j],sel))
        t=pool(data['values'][:,j],sel)
        x.append(b.contrasts(t[:,0]-t[:,1]).reshape(len(cells),3*K))
    grams={key:pool(data[key],np.ones(len(idx),bool)) for key in ['ref','on','paired']}
    return Survey(cells,training,grams,np.stack(n,axis=1),np.stack(x,axis=1),labels)


def directions(cells):
    dec=(cells//1000+.5)*6.-90.
    div=np.maximum(1,np.rint(np.cos(np.deg2rad(dec))*60.))
    ra=(cells%1000+.5)*360./div
    return b.o.rb.xyz(ra,dec)


class Folds:
    def __init__(self,cells,scale=(18,0),guard=0.):
        self.keys,self.idx=np.unique(p.group(cells,scale),return_inverse=True)
        f=np.eye(len(self.keys))[self.idx].T
        self.test=f
        self.train=1.-f
        if guard:
            d=directions(cells)
            nearby=(d@d.T)>=np.cos(np.deg2rad(guard))
            self.train=(f@nearby==0).astype(float)
        if np.any(self.train*self.test) or not (self.test.sum(axis=0)==1.).all():
            raise ValueError('fold leakage')


def residual_matrix(w):
    # Stack the T − prediction contrasts. Each coefficient acts on [B,T,Y].
    mat=np.zeros(w.shape[:-1]+(3*K,))
    mat[...,IN]=-w
    mat[...,T]=np.eye(K)
    return mat


def sumsquares(mat,grams):
    """Held-out uncentered error squared at each angular contrast."""
    g=grams[:,None,1:,1:]
    return ((mat@g)*mat).sum(axis=-1)


def packed(survey,folds,keep):
    h=folds.train*keep
    raw=(h@survey.training.reshape(len(keep),-1)).reshape(-1,1+3*K,1+3*K)
    cov=algebra.covariance(raw)
    w=algebra.regressions(cov,K)
    mat=residual_matrix(w)
    g=folds.test*keep
    total=(g@survey.x.reshape(len(keep),-1)).reshape(len(g),-1,3*K)
    mass=(g@survey.n).sum(axis=0)
    if np.any(mass<=0.) or not np.isfinite(w).all():
        raise ValueError('mass or coefficient')
    bias=np.einsum('fjmk,flk->ljm',mat,total,optimize=True)/mass[:,None,None]
    target=total.sum(axis=0)[:,T]/mass[:,None]
    return mass,w,mat,bias,target,raw,cov


def scores(survey,folds,keep):
    """Refit all training moments and return held-out stacks and control losses."""
    mass,w,mat,bias,target,raw,cov=packed(survey,folds,keep)
    g=folds.test*keep
    result=[]
    for gram in survey.grams.values():
        test=(g@gram.reshape(len(keep),-1)).reshape(len(g),1+3*K,1+3*K)
        ss=sumsquares(mat,test)
        result.append(np.sqrt(ss.sum(axis=0)/test[:,0,0].sum()))
    return bias,target,np.stack(result)


def jackknife(survey,folds,scale):
    blocks=p.group(survey.cells,scale)
    keys=np.unique(blocks)
    loo=[scores(survey,folds,(blocks!=k).astype(float)) for k in keys]
    out=[np.stack(y) for y in zip(*loo,strict=True)]
    return keys,out


def se(v):
    return v.std(axis=0)*np.sqrt(len(v)-1.)


def describe(survey,folds,tag,out,scales):
    keep=np.ones(len(survey.cells))
    bias,truth,loss=scores(survey,folds,keep)
    mass=survey.n.sum(axis=0)
    spread=np.stack([np.sqrt(np.diag(v.sum(axis=0))[T+1]/v[:,0,0].sum())
                     for v in survey.grams.values()])
    for scale in scales:
        blocks,(d,t0,s)=jackknife(survey,folds,scale)
        print(tag,scale,len(blocks),flush=True)
        suffix='main' if scale==(6,0) else 'coarse'
        err,signal,pr=se(d),se(t0),se(t0[:,:,None,:]-d)
        limits=t.isf(CRITICAL/2.,len(blocks)-1)*err
        base=dict(case=tag,width=scale[0],offset=scale[1],blocks=len(blocks))
        for i,label in enumerate(survey.labels):
            for j,model in enumerate(MODELS):
                for k,term in enumerate(b.FEATURES):
                    if suffix=='coarse' and (label not in m.SAMPLES or term not in m.TERMS):
                        continue
                    value=bias[i,j,k]
                    out[suffix].append(dict(**base,band=label,n=mass[i],model=model,term=term,
                        truth=truth[i,k],truth_se=signal[i,k],predicted=truth[i,k]-value,
                        predicted_se=pr[i,j,k],value=value,se=err[i,j,k],
                        low=value-limits[i,j,k],high=value+limits[i,j,k],
                        lo_delete=d[:,i,j,k].min(),hi_delete=d[:,i,j,k].max()))
        if tag in ['all4','stable','ten']:
            continue  # unchanged training and unchanged pooled loss sample
        diff=s[:, :,0:1]-s
        gain=loss[:,0:1]-loss
        e,g=se(s),se(diff)
        for i,group in enumerate(survey.grams):
            for j,model in enumerate(MODELS):
                for k,term in enumerate(b.FEATURES):
                    out['loss'].append(dict(**base,sample=group,model=model,term=term,
                              target_rms=spread[i,k],rms=loss[i,j,k],se=e[i,j,k],gain=gain[i,j,k],gain_se=g[i,j,k]))


def diagnose(survey,folds,tag,out):
    mass,w,mat,bias,truth,raw,cov=packed(survey,folds,np.ones(len(survey.cells)))
    count=folds.test@survey.n
    sums=(folds.test@survey.x.reshape(len(survey.cells),-1)).reshape(len(w),len(mass),-1)
    residual=np.einsum('fjmk,flk->fljm',mat,sums)
    np.testing.assert_allclose(residual.sum(axis=0),bias*mass[:,None,None],atol=1.e-8)
    test=folds.test@survey.grams['ref'][:,0,0]
    sky=directions(survey.cells)
    d=np.rad2deg(np.arccos(np.clip(sky@sky.T,-1.,1.)))
    for f,key in enumerate(folds.keys):
        base=dict(case=tag,parent=key)
        c=cov[f]
        ids=np.ix_(folds.test[f]>0,folds.train[f]>0)
        delta=algebra.diagnostics(c,K)
        extra={}
        for k,name in enumerate(b.FEATURES):
            extra['ty_'+name]=c[k+K,k+2*K]/np.sqrt(c[k+K,k+K]*c[k+2*K,k+2*K])
            extra['tb_'+name]=(c[k+K,k]-c[k,k])/np.sqrt(c[k+K,k+K]*c[k,k])
        out['diagnostic'].append(dict(**base,n_train=raw[f,0,0],n_test=test[f],
                cells=folds.test[f].sum(),separation=d[ids].min(),**delta,**extra))
        for j,model in enumerate(MODELS):
            for k,name in enumerate(b.FEATURES):
                if tag=='main' and j>0:
                    coefs={side+'_'+u:value for side,weights in zip('BY',np.split(w[f,j,k],2),strict=True)
                           for u,value in zip(b.FEATURES,weights,strict=True)}
                    out['weights'].append(dict(**base,model=model,term=name,**coefs))
                if name not in m.TERMS:
                    continue
                for i,label in enumerate(survey.labels):
                    if label in m.SAMPLES:
                        y=sums[f,i,T[k]]
                        error=residual[f,i,j,k]
                        out['block'].append(dict(**base,band=label,model=model,term=name,
                                   n=count[f,i],truth_sum=y,predicted_sum=y-error,error_sum=error))


def family(out):
    x=pd.DataFrame(out['main']+out['coarse'])
    x=x[(x['case']=='main')&x.band.isin(m.SAMPLES)&x.term.isin(m.TERMS)&(x.model=='full')].copy()
    x['p']=2*t.sf(abs(x.value/x.se),x.blocks-1)
    for _,g in x.groupby(['width','offset']):
        if len(g)!=6:
            raise ValueError('family')
        x.loc[g.index,'holm']=b.rs.holm(g.p.values)
    for (label,term),g in x.groupby(['band','term']):
        h=g[g.width==6].iloc[0]
        out['test'].append(dict(band=label,term=term,n=h.n,truth=h.truth,predicted=h.predicted,
            value=h.value,se=h.se,max_se=g.se.max(),low=g.low.min(),high=g.high.max(),
            p=h.p,holm=h.holm,max_holm=g.holm.max(),min_delete=g.lo_delete.min(),
            max_delete=g.hi_delete.max()))


def compare(out):
    """Match the Z68 reference subtraction at fixed positions and fixed cuts."""
    ref=pd.read_csv(b.o.ROOT/'results/radio_blackbody_feature.csv')
    x=pd.DataFrame(out['main'])
    for key,which in [('truth','T'),('predicted','B'),('value','change')]:
        y=x[(x.model=='B')&(~x['case'].isin(['guard','train_low','train_bright']))]
        q=ref[ref['map']==which].rename(columns={'cut':'case','value':'reference'})
        g=y.merge(q[['case','band','term','n','reference']],on=['case','band','term','n'],
                  validate='1:1')
        if len(g)!=len(y):
            raise ValueError('sample disagreement')
        np.testing.assert_allclose(g[key],g.reference,rtol=1.e-9,atol=2.e-10)


def run():
    out={key:[] for key in ['main','coarse','loss','diagnostic','weights','block','test']}
    data=b.collect()
    s=survey(data)
    folds=Folds(s.cells)
    print(len(s.cells),len(folds.keys),s.n.sum(axis=0),flush=True)
    for tag in ['main','guard','train_low','train_bright','stable','all4','ten']:
        train=tag[6:] if tag.startswith('train_') else 'all'
        cut=tag if tag in ['stable','all4','ten'] else 'main'
        current=s if tag in ['main','guard'] else survey(data,cut,train,m.SAMPLES)
        f=Folds(s.cells,guard=18.) if tag=='guard' else folds
        if cut=='main':
            diagnose(current,f,tag,out)
        scales=[(6,0),*m.SCALES] if tag=='main' else [(6,0)]
        describe(current,f,tag,out,scales)
    family(out)
    compare(out)
    print(pd.DataFrame(out['test']).to_string(index=False),flush=True)
    for key,rows in out.items():
        write(key,rows)


if __name__=='__main__':
    run()
