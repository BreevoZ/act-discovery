"""M. Common support in four populations, with refitting after each sky omission."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .fetch import raw,DERIVED
from .measure import sky_blocks
from .sky_fit import FOLDS,fold
from .sky_jack import fit_delete
from .sky_basis import NCOL
from .sky_gram import KEYS
from .seam_audit import disjoint

SIGNS=np.array([1.,-1.,-1.,1.])
GROUPS=['compact_mid','compact_far','wide_mid','wide_far']


def bcg_table(w):
    """Extra WH24 Table 2 columns, one-based inclusive limits."""
    fields={'id':(1,7),'zmag':(60,65),'w1mag':(67,72),'bcg':(75,79),'source':(122,122)}
    dtype=np.dtype(dict(names=list(fields),formats=[f'S{b-a+1}' for a,b in fields.values()],
                        offsets=[a-1 for a,b in fields.values()],itemsize=133))
    with raw('wh').open('rb') as s:
        for _ in range(56):
            s.readline()
        buf=np.frombuffer(s.read(),dtype=dtype)
    np.testing.assert_equal(w.id.values,buf['id'].astype(int))
    return {k:buf[k].astype(int if k=='source' else float) for k in fields if k!='id'}


def oriented(w,p):
    u=p[['idxa','idxb']].values
    i,j=u.ravel(),u[:,::-1].ravel()
    a=pd.DataFrame(dict(i=i,j=j,first=np.arange(len(i))%2==0))
    for key in ['q','ra','dec','sep','eta']:
        a[key]=np.repeat(p[key].values,2)
    a['dv']=np.repeat(p.dv.values,2)*np.where(a['first'],1.,-1.)
    for key in ['z','mass','Ngal','r500','richness']:
        a[key]=w[key].values[i]
        a['other_'+key]=w[key].values[j]
    for key,v in bcg_table(w).items():
        a[key]=v[i]
        a['other_'+key]=v[j]
    a['logmass']=np.log10(a.mass)
    a['logN']=np.log10(a.Ngal)
    a['logR']=np.log10(a.r500)
    a['color']=a.zmag-a.w1mag
    assert np.isfinite(a.values.astype(float)).all()
    return a


def inside(x,bounds):
    return (x>=bounds[0])&(x<bounds[1])


def common(a,mid=(5000.,11000.),far=(24000.,36000.),compact=(1.65,3.),wide=(4.,6.5),
           use=None,unique=False,fine=False,radius=False,variable='q',extra_mass=()):
    q=a[variable].values
    dv=abs(a.dv.values)
    b=inside(q,wide)
    d=inside(dv,far)
    c=inside(q,compact)
    e=inside(dv,mid)
    assert not np.any(b&c) and not np.any(d&e)
    mask=(b|c)&(d|e)
    if use is not None:
        mask&=np.asarray(use)
    if unique:
        u=np.flatnonzero(mask[::2]|mask[1::2])
        take=disjoint(a.i.values[2*u],a.j.values[2*u],seed=205624)
        mask[2*u[~take]]=False
        mask[2*u[~take]+1]=False
    k=np.flatnonzero(mask)
    group=2*b[k].astype(int)+d[k].astype(int)
    cuts=[
        ('z',[.2,.3,.4,.5,.6]),('mass',[.7,.9,1.2,1.6,2.2]),('other_mass',[.8,1.3])]
    if extra_mass:
        cuts[1]=('mass',sorted(cuts[1][1]+list(extra_mass)))
    if fine:
        cuts[0]=('z',np.arange(.15,.66,.05).round(2))
        cuts[1]=('mass',[.57,.67,.77,.9,1.,1.25,1.5,1.85,2.25,2.6])
    if radius:
        cuts.append(('r500',[.55,.65,.75]))
    labels=[np.searchsorted(limits,a[key].values[k],side='right') for key,limits in cuts]
    labels.extend([a.dv.values[k]>0,q[k]>=np.where(b[k],np.mean(wide),np.mean(compact))])
    _,s=np.unique(np.stack(labels,axis=1),axis=0,return_inverse=True)
    s=s.ravel()
    n=np.bincount(4*s+group,minlength=4*(s.max()+1)).reshape(-1,4)
    valid=(n>0).all(axis=1)[s]
    if not valid.any():
        raise ValueError('No common support')
    _,r=np.unique(s[valid],return_inverse=True)
    return k[valid],group[valid],r.ravel(),n.sum(axis=0)


def weights(s,group,block,cells):
    """All four groups sum to 1 each. Recompute support after every deletion."""
    lost=np.searchsorted(cells,block)+1
    np.testing.assert_array_equal(cells[lost-1],block)
    hist=np.zeros((len(cells)+1,s.max()+1,4),dtype=np.int32)
    np.add.at(hist,(lost,s,group),1)
    n=hist.sum(axis=0,dtype=np.int32)-hist
    inv=1./np.maximum(n,1)
    h=np.all(n>0,axis=2)/inv.sum(axis=2)
    if not (h.sum(axis=1)>0).all():
        raise ValueError('Empty common support after a deletion')
    u=inv*(h/h.sum(axis=1,keepdims=True))[:,:,None]
    w=np.empty((len(cells)+1,len(s)))
    for i in range(0,len(s),2048):
        m=slice(i,i+2048)
        w[:,m]=u[:,s[m],group[m]]
    w[lost,np.arange(len(s))]=0.
    for j in range(4):
        np.testing.assert_allclose(w@(group==j),1.,atol=1.e-11)
    return w


def geography(a,tiles,width=6.,offset=0.):
    blocks=sky_blocks(a.ra.values,a.dec.values,width,offset)
    train=sky_blocks(tiles['ra'],tiles['dec'],width,offset)
    cells=np.union1d(blocks,train)
    beta=fit_delete(tiles,train,cells)
    return blocks,cells,beta


def forecast(a,data):
    """All maps in the same units as the observations and the sky fits."""
    with np.load(DERIVED/'sky_fit.npz') as z:
        ref=z['baseline']
    f=fold(a.ra.values)
    predicted=np.empty_like(data['Y'])
    target=np.empty_like(predicted)
    for k in range(FOLDS):
        i=np.flatnonzero(f==k)
        predicted[i]=data['X'][i]@ref[k]
        target[i]=np.einsum('nij,njk->nik',data['own'][i],ref[k][data['first'][i,None]+np.arange(3)])
    return predicted,target


def refit(k,data,f,w,sg,beta):
    """Project aggregate signed designs and unsigned target-only designs for each delete-one fit."""
    top=np.zeros((len(w),2))
    den=np.zeros_like(top)
    for j in range(FOLDS):
        index=np.flatnonzero(f==j)
        if not len(index):
            continue
        i=k[index]
        W=np.ascontiguousarray(w[:,index])
        X=data['X'][i].reshape(len(i),-1)
        X*=sg[index,None]
        total=(W@X).reshape(len(w),2,NCOL)
        top+=np.einsum('bqk,bk->bq',total,beta[:,j])
        X.fill(0.)
        col=data['first'][i,None]+np.arange(3)
        X.reshape(len(i),2,NCOL)[np.arange(len(i))[:,None],:,col]=data['own'][i].swapaxes(1,2)
        typical=(W@X).reshape(len(w),2,NCOL)
        den+=np.einsum('bqk,bk->bq',typical,beta[:,j])/4.
    if not (den>0).all():
        raise ValueError('Nonpositive control means')
    return top,den


def summary(value,dof):
    x=value[0]
    v=value[1:]-value[1:].mean()
    ss=v@v
    se=np.sqrt((len(v)-1)/len(v)*ss)
    q=t.ppf(.975,dof)
    return dict(estimate=x,se=se,lo=x-se*q,hi=x+se*q,p=2*t.sf(abs(x/se),dof) if se else np.nan,
                leave_min=value[1:].min(),leave_max=value[1:].max(),
                max_fraction=(v*v).max()/ss if ss>0 else np.nan)


def evaluate(tag,a,data,pred,target,geo,**opts):
    k,g,s,raw=common(a,**opts)
    block,cells,beta=geo
    w=weights(s,g,block[k],cells)
    sg=SIGNS[g]
    dof=len(np.unique(block[k]))-1
    base=dict(variant=tag,n=len(k),n_targets=len(np.unique(a.i.values[k])),
              strata=int(s.max()+1),blocks=dof+1)
    size=[]
    means=[]
    rows=[]
    draws={}
    for j,label in enumerate(GROUPS):
        ok=g==j
        u=w[0,ok]
        size.append(dict(**base,group=label,prior=raw[j],matched=ok.sum(),effective=1/(u@u),
                         max_weight=u.max(),targets=len(np.unique(a.i.values[k[ok]]))))
    pred_jk,den=refit(k,data,fold(a.ra.values[k]),w,sg,beta)
    full_prediction=np.einsum('i,ij->j',sg*w[0],pred[k,:,0])
    np.testing.assert_allclose(pred_jk[0],full_prediction,atol=1.e-11)
    np.testing.assert_allclose(den[0],.25*w[0]@target[k,:,0],atol=1.e-11)
    covars=['z','mass','other_z','other_mass','logmass','Ngal','logN','r500','logR','richness',
            'other_Ngal','other_r500','q','sep','eta','dv','dec','source','other_source',
            'bcg','w1mag','zmag','color','other_bcg']
    cov={name:a[name].values[k] for name in covars}
    cov.update(dv_abs=abs(cov['dv']),target_front=a.dv.values[k]>0,first=a['first'].values[k])
    fields=dict(cov)
    for m,key in enumerate(KEYS):
        for u,order in enumerate([1,3]):
            prefix=f'{key}_p{order}'
            fields[prefix]=data['Y'][k,u,m]
            fields[prefix+'_fixed']=pred[k,u,m]
            fields[prefix+'_target']=target[k,u,m]
            fields[prefix+'_fixed_res']=data['Y'][k,u,m]-pred[k,u,m]
    y=np.array(list(fields.values())).T
    groupmeans=np.zeros((4,y.shape[1]))
    sd=np.zeros(y.shape[1])
    for j in range(4):
        use=g==j
        groupmeans[j]=w[0,use]@y[use]
        sd+=.25*(w[0,use]@(y[use]-groupmeans[j])**2)
    for j,key in enumerate(fields):
        vals=groupmeans[:,j]
        D=SIGNS@vals
        means.append(dict(variant=tag,quantity=key,**dict(zip(GROUPS,vals)),contrast=D,
                          sd=np.sqrt(sd[j]),standardized=D/np.sqrt(sd[j]) if sd[j] else np.nan))
    D=w@(sg[:,None]*y)
    np.testing.assert_allclose(D[0],SIGNS@groupmeans,atol=1.e-9)
    draws.update(zip(fields,D.T))
    for u,order in enumerate([1,3]):
        label=f'cib4_p{order}'
        draws[label+'_model']=pred_jk[:,u]
        draws[label+'_denominator']=den[:,u]
        draws[label+'_residual']=draws[label]-pred_jk[:,u]
        draws[label+'_fraction']=draws[label+'_residual']/den[:,u]
        draws[label+'_fit_only']=pred_jk[:,u]-draws[label+'_fixed']
    for key,value in draws.items():
        rows.append(dict(**base,quantity=key,**summary(value,dof)))
    return pd.DataFrame(rows),pd.DataFrame(size),pd.DataFrame(means),draws
