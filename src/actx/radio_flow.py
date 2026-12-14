"""Z48b. Resolve the phase discrepancy by parity and by changes of label."""
import numpy as np
import pandas as pd
from . import radio_external_centers as ec

a=ec.a
s=ec.s
rp=ec.rp
ERR=1.e-6
NAMES=['assigned','counterpart','prediction','even','odd','loss','even_less_odd']
FLOW=['aa','ab','ba','bb','w_act','w_radio','difference','tie']


def probability(x,mode='split'):
    """Probability that an external coordinate occupies class 1 at half-step centers."""
    k=np.rint(x)
    hit=abs(x-k)<=ERR
    low=(k-1.)%3==1
    high=k%3==1
    if mode not in ('split','low','high','exact'):
        raise ValueError('tie strategy')
    tie=dict(split=.5*(low.astype(float)+high),low=low,high=high,exact=np.floor(x)%3==1)
    return np.where(hit,tie[mode],np.floor(x)%3==1).astype(float),hit


def flow(mask_a,x,y,mode='split'):
    h,u=probability(x,mode)
    g,v=probability(y,mode)
    true_b=(1.-h)*(1.-g)
    true_a=1.-true_b
    aa=true_a*mask_a
    ab=true_a*~mask_a
    ba=true_b*mask_a
    bb=true_b*~mask_a
    c=5.-9.*mask_a
    d=5.-9.*true_a
    np.testing.assert_allclose(c-d,9.*(ab-ba),atol=1.e-12)
    return np.column_stack([aa,ab,ba,bb,c,d,c-d,u|v])


def terms(c,z):
    """Rows by harmonic moments by axis."""
    e=z*c.conj()
    return np.stack([np.ones_like(z.real),c.real,c.imag,e.real,e.imag,c.real*e.real,
                          c.imag*e.imag,z.real],axis=1)


def decomposition(v):
    """Sum within-stratum covariances with excess-count weights."""
    n,c,f,e,g,cross,odd,y=np.moveaxis(v,-2,0)
    if (n<=0.).any():
        raise ArithmeticError('strata')
    mean=lambda q:q.sum(axis=-2)/n.sum(axis=-2)
    even=mean(c*e/n-cross)
    direction=mean(odd-f*g/n)
    expected=mean(c*e/n-f*g/n)
    ext=mean(y)
    np.testing.assert_allclose(expected-ext,even+direction,rtol=0.,atol=1.e-11)
    w=np.stack([mean(c),ext,expected,even,direction,expected-ext,even-direction],axis=-1)
    return np.concatenate([w,w.mean(axis=-2,keepdims=True)],axis=-2)


def accum(block,band,weight,x):
    b,i=np.unique(block,return_inverse=True)
    labels,j=np.unique(band,return_inverse=True)
    rows=x*weight.reshape((-1,)+(1,)*(x.ndim-1))
    t=np.zeros((len(b),len(labels))+x.shape[1:])
    np.add.at(t,(i,j),rows)
    return np.concatenate([t.sum(axis=0)[None],t.sum(axis=0)-t])


def parities(out,key,block,band,w,terms):
    v=accum(block,band,w,terms)
    minimum=v[:,:,0,0].min()
    base=dict(**key,blocks=len(v)-1,bands=v.shape[1],net=v[0,:,0,0].sum(),minimum=minimum,
              valid=int(minimum>0.))
    if minimum<=0.:
        out['parity'].append(base)
        return
    sol=decomposition(v)
    err=s.lm.jack(sol)
    for i,k in enumerate(['x','y','both']):
        row=dict(**base,axis=k)
        for j,name in enumerate(NAMES):
            row[name]=sol[0,i,j]
            row[name+'_se']=err[i,j]
        out['parity'].append(row)


def labels(out,key,block,w,counts):
    t=accum(block,np.zeros(len(w)),w,counts)[:,0]
    n=t[:,:4].sum(axis=1)
    if (n<=0).any():
        raise ArithmeticError('missing support')
    vals=t/n[:,None]
    err=s.lm.jack(vals)
    np.testing.assert_allclose(vals[:,4]-vals[:,5],9.*(vals[:,1]-vals[:,2]),atol=1.e-12)
    out['flow'].append(dict(**key,blocks=len(t)-1,net=n[0],**dict(zip(FLOW,vals[0])),
                       **dict(zip((v+'_se' for v in FLOW),err))))


def analysis(out,tag):
    radio=tag!='xray'
    t=rp.targets(tag) if radio else ec.p.sample()[0]
    z=rp.data(t,tag) if radio else ec.p.data(t)
    q=ec.r.project(t,z,'both')
    ra,dec,x,y,u,v=ec.transport(t,z,q)
    source=z['center']
    where=(t['mask'].values=='S')&(t.group.values=='single')
    inside=where[source]&(np.hypot(q['west'],q['north'])<=60.)
    point=source[inside]
    target=t.iloc[point]
    cal=s.a.assignment(target.x.values,target.y.values)
    c=a.harmonic(ra[point],dec[point])
    r=a.harmonic(x[inside],y[inside])
    tab=terms(c,r)
    external=a.pixel(x[inside],y[inside])
    native=a.pixel(u[inside],v[inside])
    raw=flow(cal,*external)
    wt=np.where(z['slot'][inside]==0,1.,-1./ec.p.NCTRL)
    rad=np.hypot(q['west'][inside],q['north'][inside])
    dec0=target.dec.values
    region=a.sky_blocks(target.ra.values,dec0)
    bands=np.floor(dec0/10.).astype(int)
    keep=np.ones(len(wt),bool)
    selections={'all':keep,'40arcsec':rad<=40.,'only_on':wt>0.}
    strat={'10deg':bands,'5deg':np.floor(dec0/5.),'global':np.zeros(len(bands))}
    if radio:
        faint=q['flux'][inside]<20.
        compact=q['compact'][inside]>0.
        selections.update(faint=faint,bright=~faint,compact=compact,extended=~compact)
        strat.update(flux=bands*2+faint,size=bands*2+compact,joint=bands*4+2*compact+faint)
    for case,k in selections.items():
        key=dict(tag=tag,case=case)
        labels(out,dict(**key,mode='split'),region[k],wt[k],raw[k])
        for name,group in strat.items():
            if name!='10deg' and case!='all':
                continue
            parities(out,dict(**key,strata=name),region[k],group[k],wt[k],tab[k])
    for name in ['low','high','exact','absolute']:
        values=flow(cal,*native) if name=='absolute' else flow(cal,*external,name)
        labels(out,dict(tag=tag,case='all',mode=name),region,wt,values)


def run():
    out=dict(flow=[],parity=[])
    for key in [*rp.TAGS,'xray']:
        analysis(out,key)
    tab=pd.DataFrame(out['parity'])
    old=pd.read_csv(ec.p.OUT/'radio_external_model.csv')
    for tag in [*rp.TAGS,'xray']:
        here=tab[(tab.tag==tag)&(tab.case=='all')&(tab.strata=='10deg')&(tab.axis=='both')].iloc[0]
        goal=old[(old.tag==tag)&(old.case=='main')&(old.pitch==10)&(old.axis=='both')].iloc[0]
        np.testing.assert_allclose([here.assigned,here.counterpart,here.prediction,here.loss],
                          [goal.center,goal.external,goal.independent,-goal.residual],atol=1.e-10,rtol=0.)
    for k,v in out.items():
        rp.write(k,v)
    print(tab[(tab.axis=='both')&(tab.strata=='10deg')][['tag','case','even','even_se','odd','odd_se','loss','loss_se']].to_string(index=False))


if __name__=='__main__':
    run()
