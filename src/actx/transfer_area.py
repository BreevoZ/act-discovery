"""Y2. Uniform-direction performance, derivative checks and paired differences of gains."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t
from .tomo_fit import equations,SECTORS,folds,add,Prediction,gain
from .transfer_grid import read_grid,tracers
from .transfer_checks import setup
from .transfer_score import load,LABELS,OUT

KEYS=['gain','slope','correlation','rms_pred','rms_actual']


def transform(h):
    xy,xx,yy=h
    return np.array([(2.*xy-xx)/yy,xy/xx,xy/np.sqrt(xx*yy),np.sqrt(xx),np.sqrt(yy)])


def risk(cal,b,X,y,verify=False):
    # Demean both the prediction and truth in the evaluation regions.
    blocks,region,n=np.unique(b,return_inverse=True,return_counts=True)
    A,d,c=equations(X,y,region,n)
    k=folds(blocks)
    def raw(theta):
        beta=theta[k]
        return np.column_stack([(d*beta).sum(axis=1),np.einsum('gi,gij,gj->g',beta,A,beta),c])
    local=raw(cal.beta)
    h=local.sum(axis=0)/len(b)
    value=transform(h)
    W=np.zeros((SECTORS,3,X.shape[1]))
    W[:,0]=add(k,d,SECTORS)
    W[:,1]=2.*add(k,np.einsum('gij,gj->gi',A,cal.beta[k]),SECTORS)
    union=np.union1d(cal.blocks,blocks)
    direct=np.zeros((len(union),3))
    trained=np.zeros_like(direct)
    direct[np.searchsorted(union,blocks)]=(local-n[:,None]*h)/len(b)
    trained[np.searchsorted(union,cal.blocks)]=cal.change(W)/len(b)
    eps=1.e-20
    J=np.array([transform(h+1.j*eps*u).imag/eps for u in np.eye(3)])
    r=Prediction(KEYS,value,(direct+trained)@J,union,direct@J,trained@J)
    ref=gain(cal,b,X,y)
    np.testing.assert_allclose(r.values[0],ref['gain'],atol=1.e-12)
    np.testing.assert_allclose(r.se()[0],ref['se'],atol=1.e-12)
    if verify:
        def change(delta):
            beta=cal.refit(delta[np.searchsorted(union,cal.blocks)])
            w=1.+delta[np.searchsorted(union,blocks)]
            return transform((w@raw(beta))/(w@n))
        scale=np.eye(len(union))*.0001
        z=np.unique(np.r_[0:len(r.blocks):7,np.argmax(abs(r.scores),axis=0)])
        for j in z:
            measured=(change(scale[j])-change(-scale[j]))/.0002
            assert np.max(abs(r.scores[j]-measured)/r.se())<1.e-6
    return r


def table(r,n,g,label):
    se=r.se()
    fixed=np.linalg.norm(r.direct,axis=0)*np.sqrt(g/(g-1))
    fit=np.linalg.norm(r.learned,axis=0)*np.sqrt(len(r.blocks)/(len(r.blocks)-1))
    v=r.scores*r.scores
    eff=v.sum(axis=0)**2/(v*v).sum(axis=0)
    for j,key in enumerate(KEYS):
        z=(r.values[j]-float(key=='slope'))/se[j]
        p=t.sf(z,g-1) if key=='gain' else 2.*t.sf(abs(z),g-1)
        yield dict(variant=label,n=n,groups=g,union=len(r.blocks),quantity=key,value=r.values[j],
                   se=se[j],fixed=fixed[j],trained=fit[j],effective=eff[j],t=z,p=p)


def changes(r):
    baselines=pd.read_csv(OUT/'transfer_primary.csv').set_index(['cohort','quantity'])
    scores=pd.read_csv(OUT/'transfer_scores.csv')
    out=[]
    for label in LABELS:
        u=scores[(scores.cohort==label)&(scores.part=='full')].set_index('block')
        b=np.union1d(u.index,r.blocks)
        for i,key in enumerate(KEYS[:3]):
            delta=baselines.loc[(label,key),'value']-r.values[i]
            x=u.reindex(b).fillna(0.)[key].values
            y=np.zeros(len(b))
            y[np.searchsorted(b,r.blocks)]=r.scores[:,i]
            s=np.linalg.norm(x-y)*np.sqrt(len(b)/(len(b)-1))
            out.append(dict(cohort=label,quantity=key,value=delta,se=s,t=delta/s,
                    correlation=x@y/(np.linalg.norm(x)*np.linalg.norm(y))))
    return out


def checks(name,q):
    yield 'base',q.res==256
    if name=='base':
        yield 'sparse',q.res==128
        yield 'dense',q.res==512
        for k in [3.,5.,10.]:
            yield f'guard{int(k)}',(q.res==256)&(q.guard>k)
        yield 'north',(q.res==256)&(q.dec>20.)
        yield 'south',(q.res==256)&(q.dec<=20.)
        yield 'interior',(q.res==256)&(q.guard8>.8)&(q.guard30>.85)


def grid_input(q,name):
    choice={'raw':0,'tiles':3,'uniform':4}.get(name,1)
    band={'two_cross':'both'}.get(name,name[5:] if name.startswith('band_') else 'long')
    split=name[6:] if name.startswith('split_') else 'mean'
    return tracers(q,choice,band,split)


def run():
    a,b,u,lab=load()
    q=read_grid()
    q['MV_sub']=q.MV_long-q.MV_mf
    q['MV_add']=q.MV_long+q.MV_mf
    results=[]
    start=monotonic()
    for name,X,y,fitmask,cal,key in setup(a,b,u,lab):
        data=grid_input(q,name)
        for cut,k in checks(name,q):
            label=name if cut=='base' else cut
            part=q[k]
            r=risk(cal,part.block.values,data[k],part[key].values,verify=label=='base')
            results.extend(table(r,len(part),part.block.nunique(),label))
            if label=='base':
                pd.DataFrame(changes(r)).to_csv(OUT/'transfer_pair_minus_area.csv',index=False,float_format='%.12g')
                s=pd.DataFrame(r.scores,columns=r.names).assign(block=r.blocks)
                s.to_csv(OUT/'transfer_area_scores.csv',index=False,float_format='%.12g')
        if name in ['base','PR4']:
            print(name,round(monotonic()-start,1),flush=True)
    s=pd.DataFrame(results)
    s.to_csv(OUT/'transfer_area.csv',index=False,float_format='%.12g')
    print(s.query('quantity=="gain"')[['variant','n','groups','value','se','effective','t','p']].round(6).to_string(index=False))


if __name__=='__main__':
    run()
