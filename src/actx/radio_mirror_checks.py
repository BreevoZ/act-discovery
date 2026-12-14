"""Z79b. Fixed threshold path and explicit astrometric displacement checks."""
import numpy as np
import pandas as pd
from . import radio_mirror_covariance as c

b,m=c.b,c.m
SCALES=2.**(np.arange(-2,7)/4.)


def select(v,tag,cut):
    mir,axis,good=v['main']
    dec=v['dec']
    ok=good&(abs(mir)>20.)&(abs(v['lat'])>20.)&(dec>=-40.)&(dec< -30.)
    i=np.flatnonzero(ok&(v['flux']>=cut/b.STEP))
    return b.Sample(cut,i,v['q'][i],axis[i],v['flux'][i],v['row'][i],ok.sum())


def scale(data,ratio,step):
    z=[select(data[tag],tag,ratio*b.FLUX[tag]) for tag in c.TAGS]
    a,r=[m.fit(k,step) for k in z]
    d=m.paired(a,r)
    n=[np.count_nonzero(k.f>=k.threshold) for k in z]
    return n,a,r,d


def combine(models):
    """Share deletions across all cuts. A missing region has zero impact."""
    parent=np.unique(np.concatenate([f.parent for f in models]))
    y=np.array([z.value for z in models])
    leave=np.repeat(y[None,:,:],len(parent),axis=0)
    for j,z in enumerate(models):
        rows=np.searchsorted(parent,z.parent)
        leave[rows,j]=z.delete
    return parent,y,leave


def path(data,out):
    for step in b.STEPS:
        base=dict(width=step[0]*b.P,offset=step[1]*b.P)
        all_fits=[scale(data,x,step) for x in SCALES]
        models=[]
        for x,(n,a,r,d) in zip(SCALES,all_fits,strict=True):
            for key,fit in zip([*c.TAGS,'difference'],[a,r,d],strict=True):
                for st in m.summary(fit):
                    out['curve'].append(dict(**base,scale=x,tag=key,n_sumss=n[0],n_nvss=n[1],**st))
            models.append(d)
        labels,y,z=combine(models)
        k=len(labels)
        u=np.log2(SCALES)
        u-=u.mean()
        for key,weights in [('average',np.ones(len(u))/len(u)),('octave',u/(u@u))]:
            estimate=weights@y
            deletions=weights@z
            se=deletions.std(axis=0)*np.sqrt(k-1.)
            for j,term in enumerate(['beta','gamma','gain']):
                out['trend'].append(dict(**base,summary=key,term=term,n=k,value=estimate[j],
                      se=se[j],minimum=deletions[:,j].min(),maximum=deletions[:,j].max()))
        for j,term in enumerate(['beta','gain']):
            w=z[:,:,2*j]
            cov=np.cov(w,rowvar=False,ddof=0)*(k-1.)
            for i,x in enumerate(SCALES):
                for l,x2 in enumerate(SCALES):
                    out['cov'].append(dict(**base,term=term,scale=x,scale2=x2,value=cov[i,l]))


def shift(v,a):
    """Westward local offset in arcsec per Q. Keep declination unchanged."""
    ra=(v['ra']-a*v['q']/(3600.*np.cos(np.deg2rad(v['dec']))))%360.
    t=b.geometry(ra,v['dec'])
    return dict(v,**t)


def perturb(data,out):
    q={}
    for tag in c.TAGS:
        v=data[tag]
        z=select(v,tag,b.FLUX[tag])
        k=z.i[z.f>=z.threshold]
        base=m.root(v['q'][k])[0]
        q[tag]={}
        for direction in ['inclusive','strict']:
            i=k if direction=='inclusive' else z.i[z.f>z.threshold]
            q[tag][direction]=m.root(v['q'][i])[0]
            out['ties'].append(dict(tag=tag,cut=direction,n=len(i),tied=np.sum(z.f==z.threshold),
                        beta=q[tag][direction]))
        if tag=='nvss':
            continue
        for a in [-4.,-.4,0.,.4,4.]:
            other=shift(v,a)
            u=select(other,tag,b.FLUX[tag])
            j=u.i[u.f>=u.threshold]
            for name,index in [('fixed',k),('updated',j)]:
                beta=m.root(other['q'][index])[0]
                out['displace'].append(dict(a=a,case=name,n=len(index),before=base,beta=beta,
                    change=beta-base,swaps=len(np.setxor1d(index,k)),
                    max_q_change=abs(other['q'][index]-v['q'][index]).max()))
    for sk,us in q['sumss'].items():
        for nk,un in q['nvss'].items():
            out['ties'].append(dict(tag='difference',cut=sk+'_'+nk,n=0,tied=0,beta=us-un))


def run():
    out={k:[] for k in ['chain','block','score','curve','cov','trend','ties','displace']}
    data={tag:b.data(tag) for tag in c.TAGS}
    c.audit(data,out)
    print('chaining and sky scores complete',flush=True)
    path(data,out)
    print('paired threshold path complete',flush=True)
    perturb(data,out)
    for key,rows in out.items():
        c.h.write('check_'+key,rows)
    for key in ['chain','block','trend','ties','displace']:
        print(pd.DataFrame(out[key]).to_string(index=False))


if __name__=='__main__':
    run()
