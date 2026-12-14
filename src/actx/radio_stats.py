"""Z47. Radio tests frozen at 8355fb4. Keep rates, amplitudes and controls separate."""
import numpy as np
import pandas as pd
from . import radio_pairs as rp,lattice_marks as lm

st=lm.st
r,p=rp.r,rp.p
a=lm.a


def project(t,z,shift='both',radius=p.FIRST):
    """Rebuild exactly shifted control positions at the specified radius."""
    if radius==p.FIRST:
        q=r.project(t,z,shift)
    else:
        x,y=p.positions(*r.locations(t,shift),shift=radius)
        u,v=p.positions(t.ra.values,t.dec.values,shift=radius)
        if 60.*np.max(abs(p.geo.vector(x,y,u,v)))+r.RF>p.LIMIT-1.e-7:
            raise ValueError('aperture coverage')
        i=z['center'],z['slot']
        d=60.*p.geo.vector(x[i],y[i],z['ra'],z['dec'])
        q=dict(z,west=d.real,north=d.imag)
    return dict(q,cts=np.ones(len(z['source'])))


def blocks(t,value,width=6.,offset=0.):
    """One record for each geography, including unpaired regions."""
    aclass=a.assignment(t.x.values,t.y.values)
    block=st.sky_blocks(t.ra.values,t.dec.values,width,offset)
    b,j=np.unique(block,return_inverse=True)
    total=np.zeros((len(b),2,4))
    np.add.at(total,(j,(~aclass).astype(int)),np.column_stack([np.ones(len(t)),value]))
    counts=total[:,:,0]
    use=counts.min(axis=1)>0
    w=counts.prod(axis=1)/counts.sum(axis=1)
    va,vb=total[:,0,1:],total[:,1,1:]
    local=(va*counts[:,1,None]-vb*counts[:,0,None])/counts.sum(axis=1)[:,None]
    np.testing.assert_array_equal(local[~use],0.)
    signed_count=5.*counts[:,1]-4.*counts[:,0]
    signed=5.*vb-4.*va
    return b,total,{'AvB':(w,local),'periodic':(signed_count,signed)}


def distribution(w,s,seed,reps=9999):
    rng=np.random.default_rng(seed)
    n=len(w)
    out=[]
    for i in range(0,reps,1000):
        b=rng.multinomial(n,np.full(n,1./n),size=min(reps-i,1000))
        norm=b@w
        out.append((b[norm>0]@s)/norm[norm>0])
    return np.concatenate(out)


def summary(w,s,primary=False):
    d=w.sum()
    if d<=0. or np.any(d-w<=0.):
        raise ArithmeticError('unstable ratio')
    mean=s.sum(axis=0)/d
    loo=(s.sum(axis=0)-s)/(d-w[:,None])
    delta=loo-loo.mean(axis=0)
    se=np.sqrt(np.mean(delta**2,axis=0)*(len(w)-1.))
    np.testing.assert_allclose(mean[0],mean[1]-mean[2],atol=1.e-12)
    row=dict(blocks=len(w),active=np.count_nonzero(s[:,0]),denominator=d,
             numerator=s[:,0].sum(),value=mean[0],se=se[0],on=mean[1],on_se=se[1],
             control=mean[2],control_se=se[2],min_delete=loo[:,0].min(),max_delete=loo[:,0].max())
    if primary:
        norm=np.linalg.norm(s[:,0])
        draws=distribution(w,s[:,0],77346)
        if len(draws)<9600 or norm==0.:
            raise ArithmeticError('weak denominator')
        low,high=np.percentile(draws,[2.5,97.5])
        prob=st.sign(s[:,0:1]/norm,n=99999)[0]
        row.update(lo95=low,hi95=high,draws=9999,valid=len(draws),
                   signs=99999,p=prob,stat=s[:,0].sum()/norm)
    return row


def estimate(out,tag,case,t,value,width=6.,offset=0.):
    b,tot,stats=blocks(t,value,width,offset)
    na,nb=tot[:,:,0].T
    use=(na>0)&(nb>0)
    primary=case=='main'
    for name,(w,v) in stats.items():
        ok=use if name=='AvB' else np.ones(len(b),bool)
        est=summary(w[ok],v[ok],primary)
        key=dict(tag=tag,test=name,case=case,width=width,offset=offset,fields=len(t),
                 nA=int(na[ok].sum()),nB=int(nb[ok].sum()))
        if name=='AvB':
            pa,pb=(w[ok,None]*tot[ok,j,1:]/tot[ok,j,0,None] for j in range(2))
            mean=lambda z:z.sum(axis=0)/w.sum()
            est.update(A=mean(pa)[0],B=mean(pb)[0])
            np.testing.assert_allclose(est['A']-est['B'],est['value'])
        if primary:
            out['test'].append(dict(**key,**est))
        else:
            out['sensitivity'].append(dict(**key,**est))
    if primary:
        for j,code in enumerate(b):
            out['blocks'].append(dict(tag=tag,block=code,nA=int(na[j]),nB=int(nb[j]),
               onA=tot[j,0,2],controlA=tot[j,0,3],onB=tot[j,1,2],controlB=tot[j,1,3],
               paired_weight=stats['AvB'][0][j],paired_score=stats['AvB'][1][j,0],
               signed_weight=stats['periodic'][0][j],signed_score=stats['periodic'][1][j,0]))


def unique(z,n,rad=40.):
    k=np.hypot(z['west'],z['north'])<=rad
    i=z['center']*(p.NCTRL+1)+z['slot']
    size=np.bincount(i[k],minlength=n*(p.NCTRL+1)).reshape(n,-1)
    on=size[:,0]==1
    off=(size[:,1:]==1).mean(axis=1)
    return np.column_stack([on-off,on,off])


def run():
    out={k:[] for k in ['test','sensitivity','blocks','rates','aligned','weights','marks']}
    for tag in rp.TAGS:
        t=rp.targets(tag)
        mask=(t['mask'].values=='S')&(t.group.values=='single')
        fields=t[mask]
        z=rp.data(t,tag)
        n=len(t)
        q=project(t,z)
        disk=a.aperture(q,n)
        values=dict(main=disk,native=a.aperture(project(t,z,'native'),n),
          small=a.aperture(q,n,25.),large=a.aperture(q,n,60.),gauss=r.score(q,n),
          narrow=r.score(q,n,sigma=9.),wide=r.score(q,n,sigma=20.),unique=unique(q,n))
        for control in [7.,18.]:
            v=rp.data(t,tag,control)
            values['offset'+str(int(control))]=a.aperture(project(t,v,radius=control),n)
        for label,test in [('compact',q['compact']>0.),('bright',q['flux']>=20.),
                           ('strong',q['flux']>=100.),('faint',q['flux']<20.)]:
            values[label]=a.aperture(dict(q,cts=test.astype(float)),n,threshold=.5)
        np.testing.assert_allclose(values['bright']+values['faint'],disk)
        for key,v in values.items():
            estimate(out,tag,key,fields,v[mask])
            if key in ('main','gauss','bright','faint','strong','compact','small','large'):
                a.hist(out,t,tag,key,mask,v)
                lm.report(out,tag,key,'all',fields,v[mask],detail=True)
        for w,o in [(1.,0.),(3.,0.),(6.,3.),(12.,0.),(18.,9.)]:
            estimate(out,tag,'grid',fields,disk[mask],w,o)
        for key,sel in [('east',fields.lon.values<180.),('west',fields.lon.values>=180.),
                  ('ra0',fields.ra.values<180.),('ra180',fields.ra.values>=180.)]:
            estimate(out,tag,key,fields[sel],disk[mask][sel])
    if len(out['test'])!=4:
        raise ValueError('primary family')
    for row,q in zip(out['test'],st.holm([row['p'] for row in out['test']])):
        row['holm']=q
    for k,v in out.items():
        rp.write(k,v)
    print(pd.DataFrame(out['test']).to_string(index=False))


if __name__=='__main__':
    run()
