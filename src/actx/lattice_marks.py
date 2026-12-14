"""Z46c. Marked periodic amplitudes and checks of a common response.

Marks may be signed, for example on counts less the mean of control counts.
The descriptive modulation ratio does not require a two-population model.
"""
import numpy as np
import pandas as pd
from scipy.stats import chi2
from . import lattice_mixture as mix,lattice_associations as a

r,st,p=a.r,a.st,a.p
LABELS=['constant','BvA','zx','zy','qx','qy','zz','zq','qz','qq']
REDUCED=[2,3,4,5,7,8,9]


def design(x,y):
    f=mix.moments(x,y)
    h=np.where((x==1)|(y==1),-4.,5.)
    np.testing.assert_array_equal(h,4.*(f[:,1]+f[:,2]+f[:,5]))
    return np.column_stack([f[:,0],h,f[:,1:]])


def aggregate(block,x,y,v):
    """Spatial cells by nine phase classes by field count, on, control."""
    cells,j=np.unique(block,return_inverse=True)
    sums=np.zeros((len(cells),9,3))
    np.add.at(sums,(j,x+3*y),np.column_stack([np.ones(len(v)),v[:,1],v[:,2]]))
    np.testing.assert_allclose(v[:,0],v[:,1]-v[:,2],atol=1.e-11)
    return sums


def collapse(s):
    y,x=np.indices((3,3)).reshape(2,-1)
    w=design(x,y)
    return w.T@s


def jack(v):
    d=v[1:]-v[1:].mean(axis=0)
    return np.sqrt((len(d)-1.)/len(d)*np.sum(d**2,axis=0))


def test(g):
    z=g[1:]-g[1:].mean(axis=0)
    cov=(len(z)-1.)/len(z)*(z.T@z)
    if np.linalg.matrix_rank(cov)!=len(cov):
        raise ArithmeticError('unsupported phase components')
    stat=g[0]@np.linalg.solve(cov,g[0])
    return stat,chi2.sf(stat,g.shape[1])


def response(s):
    """Return normalized quantities for full data and all regional deletions."""
    cells=np.concatenate([s.sum(axis=0)[None],s.sum(axis=0)-s])
    table=collapse(cells)
    count=table[...,0]
    signal=table[...,1]-table[...,2]
    scale=count[:,:1]
    prob=count/scale
    marked=signal/scale
    if (count[:,1]<=0).any():
        raise ArithmeticError('weak primary count contrast')
    rho=signal[:,1]/count[:,1]
    f=prob[:,2]*prob[:,3]/prob[:,6]
    if np.any((f<=0)|(f>=1)):
        raise ArithmeticError('invalid mixture')
    uniform=(marked[:,0]-f*rho)/(1.-f)
    y=marked[:,2:]
    common=marked[:,REDUCED]-rho[:,None]*prob[:,REDUCED]
    scale_null=y-marked[:,:1]*prob[:,2:]
    values=np.column_stack([marked[:,0],rho,f,uniform,uniform-rho])
    return cells,table,values,(y,common,scale_null)


def report(out,tag,mark,where,t,xv,width=6.,offset=0.,detail=False):
    x,y=mix.labels(t)
    if np.any((x%1!=0)|(y%1!=0)):
        raise ValueError('integer sites')
    x,y=x.astype(int),y.astype(int)
    block=st.sky_blocks(t.ra.values,t.dec.values,width,offset)
    s=aggregate(block,x,y,xv)
    cells,z,values,tests=response(s)
    mean,rho,f,uniform,gap=values[0]
    se=jack(values)
    base=dict(sample=tag,mark=mark,selection=where,width=width,offset=offset,blocks=len(s),fields=len(t))
    row=dict(**base,mean=mean,periodic=rho,fraction=f,uniform=uniform,gap=gap,
         mean_se=se[0],periodic_se=se[1],fraction_se=se[2],uniform_se=se[3],gap_se=se[4],
         low=values[1:,1].min(),high=values[1:,1].max())
    for k,testval in zip(('zero','common','equal'),tests):
        stat,tail=test(testval)
        row[k]=stat
        row[k+'_p']=tail
    out['marks'].append(row)
    if not detail:
        return
    for j,key in enumerate(LABELS):
        n,on,off=z[:,j].T
        num=on-off
        count=n/z[:,0,0]
        rn=num/z[:,0,0]
        valid=(n>0.).all() or (n<0.).all()
        fine=dict(**base,pattern=key,numerator=num[0],denominator=n[0],
              count=count[0],count_se=jack(count),marked=rn[0],marked_se=jack(rn),defined=int(valid))
        if valid:
            for name,v in [('response',num/n),('on',on/n),('chance',off/n)]:
                fine[name]=v[0]
                fine[name+'_se']=jack(v)
        out['weights'].append(fine)
    for j in range(9):
        fields,on,off=cells[:,j,:].T
        rate=(on-off)/fields
        out['aligned'].append(dict(**base,x=j%3,y=j//3,n=int(fields[0]),on=on[0],
                        chance=off[0],excess=on[0]-off[0],rate=rate[0],se=jack(rate)))


def run():
    out=dict(marks=[],weights=[],aligned=[])
    for tag in ['corrected','raw','lrg','elg']:
        optical=tag in ('lrg','elg')
        t=r.optical_targets() if optical else p.sample()[0]
        z=r.data(t,tag) if optical else p.data(t,tag)
        shifted=r.project(t,z,'both')
        n=len(t)
        use=(t['mask'].values=='S')&(t.group.values=='single')
        if optical:
            shifted['cts']=np.ones(len(z['source']))
        marks=dict(disk40=a.aperture(shifted,n),gaussian=r.score(shifted,n),
             disk25=a.aperture(shifted,n,25.),disk60=a.aperture(shifted,n,60.))
        views=dict(all=use)
        if optical:
            marks['weighted']=r.score(shifted,n,survey=True)
            n_off=np.bincount(z['center'][z['slot']!=0],minlength=n)
            views['exposure']=use&(n_off>0)
        else:
            for thr in [10,20,30,100]:
                marks['above'+str(thr)]=a.aperture(shifted,n,40.,thr)
            marks['below20']=marks['disk40']-marks['above20']
            views['south']=use&(t.dec.values< -30.)
            views['north']=use&(t.dec.values>= -30.)
        for west in ([True,False] if optical else [True]):
            sample=tag+('_west' if west else '_east')
            for where,base in views.items():
                good=base&(t.west.values==west)
                for key,v in marks.items():
                    main=key in ['gaussian','disk40']
                    if not main and where!='all':
                        continue
                    report(out,sample,key,where,t[good],v[good],detail=where=='all')
                    if main and where=='all':
                        for w,o in [(6.,3.),(12.,0.),(18.,9.)]:
                            report(out,sample,key,where,t[good],v[good],w,o)
    for key,rows in out.items():
        mix.write(key,pd.DataFrame(rows))
    tab=pd.DataFrame(out['marks'])
    main=tab[(tab.selection=='all')&(tab.width==6.)&(tab.offset==0.)]
    print(main[main.mark.isin(['disk40','gaussian'])][['sample','mark','mean','periodic',
              'periodic_se','uniform','uniform_se','zero_p','common_p','equal_p']].to_string(index=False))


if __name__=='__main__':
    run()
