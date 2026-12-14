"""Z60. Repeat at fixed sky with shifted radio vetoes and optical or radio cuts."""
import numpy as np
import pandas as pd
from . import radio_aperture as g,companion_mask_checks as c

m,d,p=g.m,g.d,g.p


def masks(info,limit):
    lo,hi=d.bins()
    j=d.MAIN
    peak=info['peak']
    return (peak[:,:lo[j]]>=limit).any(axis=1),(peak[:,lo[j]:hi[j]]>=limit).any(axis=1)


def variants(q,s):
    yield 'survey',dict(survey=True)
    yield 'fine_z',dict(dz=50)
    yield 'depth',dict(depth='kind')
    yield 'inner',dict(extra=list(s['inner'][:,:2].T))
    yield 'empty2',dict(use=s['inner'][:,:2].sum(axis=1)==0)
    yield 'disjoint',dict(use=c.selected_pairs(s))
    yield 'inside10',dict(use=s['cluster_mas']<=600000)
    for r in [5,10,20]:
        yield 'outside'+str(r),dict(use=s['cluster_mas']>60000*r)
    yield 'no_mutual',dict(use=s['central_flux']==0.)
    for r in [10,20,60]:
        yield 'no_radio'+str(r),dict(use=s['nvss'][:,0]>1000*r)
    yield 'intermediate',dict(groups=((s['speed']>1500.)&(s['speed']<5000.),s['speed']>=5000.))
    for label,k in c.splits(q,s):
        if label in ('ngc','sgc','one','several','shallow','deep','z0.45','z0.65','z0.85'):
            yield label,dict(use=k)


def examine(test,h,y,disk,ann):
    group,t=g.compare(h,y,disk,ann)
    base=group['all']
    rows=[]
    na=(base.arm==0).sum()
    for key in ('all','D','A','joint','D_change','A_change','joint_change','exchange'):
        x=t[key][:,:,:,0]
        a,b,_=g.rs.summarize(base.mass,g.project(x))
        for j,label in enumerate(g.NAMES):
            rows.append(dict(test=test,near_n=na,projected_n=len(base.arm)-na,
                     blocks=len(base.cells),mass=base.mass.sum(),stage=key,map=label,
                     near=a[j,0],projected=a[j,1],gap=a[j,2],gap_se=b[j,2],
                     mean=a[j,3],mean_se=b[j,3]))
    return rows,base.cells,base.mass,g.targets(t)


def shifted(h,y,data):
    all_rows=[]
    ctrl=np.zeros((len(h.cells),len(g.FAMILY)))
    for j in range(9):
        out,b,w,t=examine('slot'+str(j),h,y,*p.flags(data,slot=j))
        all_rows.extend(out)
        rows=np.searchsorted(h.cells,b)
        if j==0:
            obs=np.zeros_like(ctrl)
            obs[rows]=t/w.sum()
            terms=np.zeros_like(ctrl)
            weights=np.zeros(len(h.cells))
            terms[rows]=t
            weights[rows]=w
            actual=(terms.sum(axis=0)-terms)/(weights.sum()-weights[:,None])
        else:
            ctrl[rows]+=t/w.sum()/8.
            sums=np.zeros_like(ctrl)
            denom=np.zeros(len(h.cells))
            sums[rows]=t
            denom[rows]=w
            loo=(sums.sum(axis=0)-sums)/(denom.sum()-denom[:,None])
            if j==1:
                deletes=np.zeros_like(ctrl)
            deletes+=loo/8.
    observed=obs.sum(axis=0)
    avg=ctrl.sum(axis=0)
    err=np.sqrt(len(h.cells)-1.)*np.std(deletes,axis=0)
    se=np.sqrt(len(h.cells)-1.)*np.std(actual-deletes,axis=0)
    contrast=[]
    for i,(key,label,kind) in enumerate(g.FAMILY):
        contrast.append(dict(stage=key,map=label,term=kind,observed=observed[i],
                    shifted=avg[i],shifted_se=err[i],delta=observed[i]-avg[i],se=se[i]))
    return all_rows,contrast


def run():
    q,s,z,info=g.inputs()
    h=m.design(q,s)
    y=g.maps(z)
    del z
    rows,contrast=shifted(h,y,info)
    d.write('shift',rows)
    d.write('paired',contrast)
    print(pd.DataFrame(contrast).to_string(index=False),flush=True)
    rows=[]
    disk,ann=p.flags(info)
    for threshold in [2.,5.,15.,50.,100.]:
        rows.extend(examine('peak'+str(int(threshold)),h,y,*masks(info,threshold))[0])
    for label,opts in variants(q,s):
        frame=m.design(q,s,**opts)
        rows.extend(examine(label,frame,y,disk,ann)[0])
    d.write('check',rows)


if __name__=='__main__':
    run()
