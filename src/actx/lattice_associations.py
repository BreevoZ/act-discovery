"""Z46b. Test a rule on integer coordinates fixed before the DESI split.

Apertures and controls move by the Z45 half steps, while the group labels
always use zero-based native mask pixels. Preserve all eligible components.
"""
import numpy as np
import pandas as pd
from astropy.io import fits
from . import lattice_classes as lc, registration_stats as st, registration_mode as mode

r=st.r
m=lc.m
p=r.p
write=lc.a.write


def assignment(x,y,u=1,v=1):
    if np.any((x!=np.floor(x))|(y!=np.floor(y))):
        raise ValueError('integer sites only')
    return (x%3==u)|(y%3==v)


def pool(sky,group,value):
    """Aggregate A and B within cells. Drop only cells with no overlap."""
    cell,code=np.unique(sky,return_inverse=True)
    totals=np.zeros((len(cell),2,1+value.shape[1]))
    np.add.at(totals,(code,(~group).astype(int)),np.column_stack([np.ones(len(sky)),value]))
    match=(totals[:,:,0]>0.).all(axis=1)
    return cell[match],totals[match]


def estimate(total):
    """A, B and difference. Weight by the harmonic mean count divided by two."""
    counts=total[:,:,0]
    w=np.prod(counts,axis=1)/counts.sum(axis=1)
    a,b=(total[:,:,1:]/counts[:,:,None]).transpose(1,0,2)
    scores=w[:,None,None]*np.stack([a,b,a-b],axis=1)
    val,err,loo=st.summarize(w,scores)
    return w,scores,val,err,loo


def statistic(out,t,area,test,keep,data,width=6.,offset=0.,u=1,v=1,draw=False):
    block=st.sky_blocks(t.ra.values[keep],t.dec.values[keep],width,offset)
    k=assignment(t.x.values[keep],t.y.values[keep],u,v)
    x=data[keep]
    b,total=pool(block,k,x)
    w,s,mean,se,loo=estimate(total)
    a=total[:,0,0]
    d=total[:,1,0]
    z=s[:,2,0]
    base=dict(sample=area,test=test,width=width,offset=offset,x=u,y=v,
          fields=len(x),blocks=len(b),matched=int(a.sum()+d.sum()),nA=int(a.sum()),nB=int(d.sum()),
          active=int(np.count_nonzero(z)),weight=w.sum())
    row=dict(**base,A=mean[0,0],B=mean[1,0],A_se=se[0,0],B_se=se[1,0],diff=mean[2,0],
          se=se[2,0],on=mean[2,1],on_se=se[2,1],control=mean[2,2],control_se=se[2,2],
          loo_min=loo[:,2,0].min(),loo_max=loo[:,2,0].max(),
          crude=x[k,0].mean()-x[~k,0].mean(),frac=(z>0.).sum()/max(1,np.count_nonzero(z)))
    out['contrast'].append(row)
    if draw:
        norm=np.linalg.norm(z)
        if norm<=0.:
            raise ArithmeticError('zero scores')
        distr=st.bootstrap(w,z[:,None],n=9999)[:,0]
        lo,hi=np.percentile(distr,[2.5,97.5])
        # The self-normalizer sqrt(sum of squares) is unchanged by sign flips.
        tail=st.sign(z[:,None]/norm,n=99999)[0]
        out['test'].append(dict(**row,lo95=lo,hi95=hi,reps=len(distr),student=z.sum()/norm,
                     p=tail,signs=99999,primary=int(area=='lrg_east' and test=='gaussian')))
        for j,code in enumerate(b):
            out['blocks'].append(dict(sample=area,test=test,block=code,nA=int(a[j]),nB=int(d[j]),
                  weight=w[j],effect=z[j],onA=total[j,0,2],onB=total[j,1,2],
                  controlA=total[j,0,3],controlB=total[j,1,3]))


def hist(out,t,area,test,keep,data):
    for v in range(3):
        for u in range(3):
            k=keep&(t.x.values%3==u)&(t.y.values%3==v)
            block=st.sky_blocks(t.ra.values[k],t.dec.values[k])
            _,n,g=st.counts(block,data[k])
            val,se,_=st.summarize(n,g)
            out['rates'].append(dict(sample=area,test=test,x=u,y=v,fields=int(n.sum()),
                blocks=len(n),on=g[:,1].sum(),chance=g[:,2].sum(),excess=g[:,0].sum(),
                rate=val[0],se=se[0]))


def redshift(tag,z):
    """Resolve local row IDs without loading a second galaxy catalog."""
    r.c.x.pr.check_inputs([tag+'_ngc',tag+'_sgc'])
    red=np.full(len(z['source']),np.nan)
    for j,side in enumerate(['ngc','sgc']):
        use=(z['source']//10**9)==j
        i=z['source'][use]%10**9
        with fits.open(r.vd.raw(tag+'_'+side),memmap=True) as f:
            a=f[1].data
            np.testing.assert_array_equal(a['RA'][i],z['ra'][use])
            np.testing.assert_array_equal(a['DEC'][i],z['dec'][use])
            red[use]=a['Z'][i]
    lo,hi=r.vd.DOMAIN[tag]
    if not ((red>lo)&(red<hi)).all():
        raise ValueError('redshift selection')
    return red


def aperture(z,n,rad=40.,threshold=0.):
    k=m.moments(z,n,rad,threshold=threshold)
    return k[:,[3,1,2]]


def analysis(out,t,z,tag):
    optical=tag in ('lrg','elg')
    n=len(t)
    field=(t['mask'].values=='S')&(t.group.values=='single')
    shifted=r.project(t,z,'both')
    if optical:
        shifted['cts']=np.ones(len(z['center']))
    score=r.score(shifted,n)
    disk=aperture(shifted,n)
    tests=dict(gaussian=score,disk40=disk,disk25=aperture(shifted,n,25.),
          disk60=aperture(shifted,n,60.),native=r.score(r.project(t,z,'native'),n),
          narrow=r.score(shifted,n,9.),wide=r.score(shifted,n,20.),
          isolated=r.score(shifted,n,unique=True))
    if optical:
        # A nearby exposure proxy from control-position spectra only.
        exposed=np.bincount(z['center'][z['slot']!=0],minlength=n)>0
        tests['weighted']=r.score(shifted,n,survey=True)
        red=redshift(tag,z)
        for label,use in [('low_z',red<r.vd.PIVOT[tag]),('high_z',red>=r.vd.PIVOT[tag])]:
            tests[label]=r.score({k:v[use] for k,v in shifted.items()},n)
        np.testing.assert_allclose(tests['low_z']+tests['high_z'],score,atol=1.e-10)
    else:
        for cts in [10.,30.,100.]:
            tests['counts'+str(int(cts))]=aperture(shifted,n,40.,cts)
    for west in ([False,True] if optical else [True]):
        area=tag+('_west' if west else '_east')
        k=field&(t.west.values==west)
        for key,x in tests.items():
            statistic(out,t,area,key,k,x,draw=key in ('gaussian','disk40') and tag!='raw')
            if key in ('gaussian','disk40','counts30'):
                hist(out,t,area,key,k,x)
        if optical:
            statistic(out,t,area,'exposed',k&exposed,score)
        for width,offset in [(1.,0.),(2.,0.),(3.,1.5),(6.,3.),(12.,0.),(18.,9.)]:
            statistic(out,t,area,'cells',k,score,width,offset)
        for x in range(3):
            for y in range(3):
                statistic(out,t,area,'phase',k,score,u=x,v=y)
        for theta in [0,90,180,270]:
            a=k&(t.ra.values>=theta)&(t.ra.values<theta+90.)
            if a.sum()>=120:
                statistic(out,t,area,'ra'+str(theta),a,score)
    if not optical:
        fit_table(out,t,tag,field,z,shifted)


def fit_table(out,t,tag,field,z,shifted):
    block=st.sky_blocks(t.ra.values,t.dec.values)
    values=m.moments(shifted,len(t),40.)
    values[:,4]/=np.cos(np.deg2rad(t.dec.values+.5/120.))
    tests={}
    for key in ['x','y']:
        for i in range(3):
            tests[key+str(i)]=t[key].values%3==i
    choice=assignment(t.x.values[field],t.y.values[field])
    use=np.zeros(len(t),bool)
    use[field]=choice
    tests.update(A=use,B=~use)
    for key,k in tests.items():
        take=field&k
        fit=mode.fit(t,z,take,block)
        _,n,y=st.counts(block[take],values[take])
        raw=m.scale(y.sum(axis=0))
        err=m.jack(raw,m.scale(y.sum(axis=0)-y))
        out['positions'].append(dict(sample=tag,group=key,**fit,rate=raw[4],rate_se=err[4],
          excess=raw[3],mean_w=raw[5],mean_n=raw[6],err_w=err[5],err_n=err[6]))


def run():
    out={k:[] for k in ['test','rates','blocks','contrast','positions']}
    t,_=p.sample()
    for key in ['corrected','raw']:
        analysis(out,t,p.data(t,key),key)
    t=r.optical_targets()
    for tag in ('lrg','elg'):
        analysis(out,t,r.data(t,tag),tag)
    for k,v in out.items():
        write(k,pd.DataFrame(v))
    print(pd.DataFrame(out['test'])[['sample','test','matched','A','B','diff','se','lo95','hi95','p']])


if __name__=='__main__':
    run()
