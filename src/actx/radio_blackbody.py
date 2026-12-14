"""Z68. Blackbody versus tSZ-deprojected temperature at the same radio positions."""
import numpy as np
import pandas as pd
from . import radio_blackbody_data as b,radio_hull as u

rs,z,e,r=b.rs,u.z,u.e,u.r
SAMPLES=['low','bright']
TERMS=b.FEATURES[1:4]
MAPS=b.MAPS+['change']
BINS=b.s.LABELS+['perimeter']
SCALES=e.GRIDS


def subset(data,label,cut):
    j=b.CUTS.index(cut) if cut!='stable' else 0
    band=data['band']
    if label=='all':
        good=band>=0
    elif label=='bright':
        good=band>=4
    elif label=='under20':
        good=band<3
    else:
        good=band==b.a.BANDS.index(label)
    if cut=='stable':
        good&=data['stable']==1
    return j,good&(data['n'][:,j]>0)


def inputs(data,label,cut):
    j,h=subset(data,label,cut)
    cell=data['cell'][h]
    k,_,mass=rs.counts(cell,data['n'][h,j])
    v=rs.counts(cell,data['values'][h,j])[2]
    temp=np.concatenate([v,(v[:,:,1]-v[:,:,0])[:,:,None]],axis=2)
    return k,mass,np.concatenate([temp,(temp[:,0]-temp[:,1])[:,None]],axis=1)


def limits(m,x,size=r.SIZE,seed=r.SEED,n_test=6):
    # Only the contrasts with the artificial zero are used.
    y,empty=z.means(m,np.column_stack([np.zeros(len(m)),x]),size,seed)
    i,j,lo,hi,ranks=z.limits(y,empty,[.05/n_test])
    np.testing.assert_equal(j[i==0],np.arange(1,x.shape[1]+1))
    return lo[0,i==0],hi[0,i==0],len(y)+empty,ranks[0]


def inference(label,k,m,x):
    y,se,_=rs.summarize(m,x)
    rows=[]
    pool=[]
    for scale in SCALES:
        kk,n,v=r.regroup(k,m,x,scale)
        lo,hi,total,rank=limits(n,v)
        g=e.radius(e.p.group(k,scale),m,x,.5,.05/6)['width']
        pool.append((lo,hi,g))
        for l,name in enumerate(TERMS):
            rows.append(dict(band=label,term=name,width=scale[0],offset=scale[1],
                  blocks=len(kk),rank=rank,draws=total,value=y[l],se=se[l],lower=lo[l],
                  upper=hi[l],glow=y[l]-g[l],ghigh=y[l]+g[l]))
    low,high=u.union(pool)
    rad=np.max([p[2] for p in pool],axis=0)
    main=[dict(band=label,term=name,blocks=len(k),n=m.sum(),value=y[l],se=se[l],
               lower=low[l],upper=high[l],glow=y[l]-rad[l],ghigh=y[l]+rad[l])
          for l,name in enumerate(TERMS)]
    return rows,main


def estimates(label,cut,m,v,terms):
    mu,se,loo=rs.summarize(m,v)
    rows=[]
    for j,key in enumerate(MAPS):
        for i,term in enumerate(terms):
            on,ref,paired=mu[:,j,i]
            so,sr,sp=se[:,j,i]
            rows.append(dict(band=label,cut=cut,n=m.sum(),cells=len(m),largest=m.max()/m.sum(),
                         map=key,term=term,on=on,on_se=so,ref=ref,ref_se=sr,value=paired,se=sp,
                         lo_delete=loo[:,2,j,i].min(),hi_delete=loo[:,2,j,i].max()))
    return rows


def run():
    out={k:[] for k in ['profile','feature','block','grid','test']}
    data=b.collect()
    for label in ['all','bright','under20',*b.a.BANDS]:
        for cut in b.CUTS+['stable'] if label in SAMPLES else ['main']:
            k,m,v=inputs(data,label,cut)
            if len(k)<3:
                continue
            y=b.contrasts(v)
            out['feature'].extend(estimates(label,cut,m,y,b.FEATURES))
            out['profile'].extend(estimates(label,cut,m,v-v[...,16:17],BINS))
            if label in SAMPLES and cut=='main':
                changed=y[:,2,3,1:4]
                grid,primary=inference(label,k,m,changed)
                out['grid'].extend(grid)
                out['test'].extend(primary)
                out['block'].extend(dict(band=label,cell=c,n=f,**dict(zip(TERMS,h,strict=True)))
                               for c,f,h in zip(k,m,changed,strict=True))
    print(pd.DataFrame(out['test']).to_string(index=False),flush=True)
    for k,rows in out.items():
        b.write(k,rows)


if __name__=='__main__':
    run()
