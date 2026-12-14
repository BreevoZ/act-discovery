"""Z59. Concentration of the paired change by NVSS component, holding assignments fixed."""
import numpy as np
from . import companion_retention_checks as c

r,m,a=c.r,c.m,c.a


def coefficients(frame,n):
    """Contribution to the near minus projected difference per unit outcome."""
    w=np.zeros(n)
    w[frame.row]=(1.-2.*frame.arm)*frame.weight/frame.mass.sum()
    return w


def concentrate(v,n,full,clean):
    before=coefficients(full,n)
    after=coefficients(clean,n)
    take=(v['dist']<=10.)&v['win']&(before[v['row']]!=0.)
    row=v['row'][take]
    s=v['slot'][take]
    factor=np.where(s==0,1.,-1./8.)
    code,first,j=np.unique(v['source'][take],return_index=True,return_inverse=True)
    flux=v['flux'][take][first]
    np.testing.assert_equal(v['flux'][take],flux[j])
    unit=(after[row]-before[row])*factor
    dropped=[]
    largest=[]
    for label,weight in [('count',np.ones(len(code))),('cap100',np.minimum(100.,flux)),('raw',flux)]:
        x=np.bincount(j,unit)*weight
        _,_,y=r.measure(v,n,take,np.where(take,1.,0.) if label=='count' else
              (np.minimum(100.,v['flux']) if label=='cap100' else v['flux']))
        np.testing.assert_allclose(x.sum(),(after-before)@y,atol=1.e-11)
        for sort,key in [('brightest',flux),('largest',abs(x))]:
            order=np.argsort(-key,kind='stable')
            for k in (0,1,3,5,10,20,50,100,300):
                if k>=len(x):
                    break
                idx=order[k:]
                dropped.append(dict(outcome=label,order=sort,removed=k,components=len(x),
                      total=x.sum(),remainder=x[idx].sum(),abs_total=abs(x).sum(),
                      abs_fraction=abs(x[order[:k]]).sum()/abs(x).sum(),
                      max_remaining_mjy=flux[idx].max()))
        for k,i in enumerate(np.argsort(-abs(x),kind='stable')[:20]):
            largest.append(dict(outcome=label,rank=k+1,nvss_row=code[i],flux=flux[i],
                   effect=x[i],on=((j==i)&(s==0)).sum(),control=((j==i)&(s>0)).sum(),
                   without=x.sum()-x[i]))
    return dropped,largest


def table(h,g,v,keep):
    w=coefficients(h,len(keep))
    t=(v['slot']==0)&(v['dist']<=10.)&v['win']
    idx=v['row']
    available=keep[idx]
    mask=g['mask'][idx,0]
    fs=v['flux']
    rows=[]
    for arm,inside in [('near',w[idx]>0.),('projected',w[idx]<0.)]:
        for label,band in [('all',np.ones(len(t),bool)),*c.bands(fs)]:
            k=t&band&inside
            coeff=abs(w[idx[k]])
            flow=coeff*fs[k]
            z=available[k]
            if not k.any() or np.unique(v['source'][k]).size!=k.sum():
                raise ValueError('empty or nonunique source')
            rows.append(dict(arm=arm,bin=label,count=k.sum(),kept=z.sum(),
                  s_pixel=((mask[k]&1)>0).sum(),i_pixel=((mask[k]&2)>0).sum(),
                  required=(g['required'][idx[k],0]<=40000).sum(),
                  rate=coeff.sum(),retention=coeff[z].sum()/coeff.sum(),
                  flux=flow.sum(),retained_flux=flow[z].sum(),
                  highest=fs[k].max(),peak_share=flow.max()/flow.sum(),
                  flux_eff=flow.sum()**2/np.square(flow).sum()))
    return rows


def run():
    q,s,g,v=a.inputs()
    keep=(g['mask'][:,0]&12)==0
    h=m.design(q,s)
    full,clean=r.support(h,keep)
    drop,largest=concentrate(v,len(q),full,clean)
    a.write('drop',drop)
    a.write('largest',largest)
    a.write('bands',table(full,g,v,keep))


if __name__=='__main__':
    run()
