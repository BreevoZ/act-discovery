"""Z58. Sensitivity, concentration and dependence for the four matched comparisons."""
import numpy as np
import pandas as pd
from . import companion_mask as m

o,rs=m.o,m.rs
SEED=754820
DETAIL=['required_on','required_off','nvss_on','nvss_off','coincidence_diff',
        'other_required','nvss10','nvss5']


def selected_pairs(s,seed=SEED):
    """Greedy vertex-disjoint subset in a fixed random order, blind to outcomes."""
    candidates=np.flatnonzero((s['speed']<=1500.)|(s['speed']>=5000.))
    order=np.random.default_rng(seed).permutation(candidates)
    a,b=s['index'],s['companion']
    used=np.zeros(1+max(a.max(),b.max()),bool)
    keep=np.zeros(len(a),bool)
    for i in order:
        if not used[a[i]] and not used[b[i]]:
            keep[i]=True
            used[a[i]]=used[b[i]]=True
    if len(np.unique(np.r_[a[keep],b[keep]]))!=2*keep.sum():
        raise ValueError('reused vertex')
    return keep


def settings(q,s):
    small=s['inner'].astype(int)
    inner=small.sum(axis=1)
    yield 'primary',{}
    yield 'survey',dict(survey=True)
    yield 'tiles',dict(depth='tile')
    yield 'fraction',dict(depth='kind')
    yield 'fine_z',dict(dz=50)
    yield 'coarse_z',dict(dz=10)
    yield 'fine_angle',dict(angle=6)
    yield 'angle_sep',dict(extra=[np.floor(2.*(s['companion_sep']-4.)).astype(int)])
    yield 'angular_shape',dict(extra=[s['hist'][:,:3].sum(axis=1,dtype=int)])
    yield 'no_count',dict(count=False)
    yield 'no_angle',dict(angle=0)
    yield 'no_depth',dict(depth='none')
    yield 'inner_total',dict(extra=[inner])
    yield 'inner1',dict(extra=[small[:,0]])
    yield 'inner1_2',dict(extra=[small[:,0],small[:,1]])
    yield 'inner4_all',dict(extra=list(small.T))
    yield 'limited_weight',dict(use=(q.weight.values>=.5)&(q.weight.values<=1.5))
    yield 'joint',dict(dz=40,depth='kind',extra=[small[:,0],np.minimum(inner,10)//2])
    yield 'disjoint',dict(use=selected_pairs(s))
    yield 'close500',dict(low=500.)
    yield 'close1000',dict(low=1000.)
    yield 'close2500',dict(low=2500.)
    yield 'far10000',dict(high=10000.)
    yield 'far15000',dict(high=15000.)
    yield 'intermediate',dict(groups=((s['speed']>1500.)&(s['speed']<5000.),s['speed']>=5000.))
    for w,k in [(3,0),(6,3),(12,0),(18,9)]:
        yield f'grid{w}_{k}',dict(width=w,offset=k)


def splits(q,s):
    yield 'ngc',q.north.values
    yield 'sgc',~q.north.values
    z=q.z.values
    for start in [.45,.65,.85]:
        end=round(start+.2,2)
        yield 'z'+str(start), (z>=start)&(z<end)
    yield 'deep',q.deep.values
    yield 'shallow',~q.deep.values
    yield 'obs90',q.kind.values>=20
    yield 'other',q.kind.values<20
    for a,b in [(1,7),(7,12),(12,500)]:
        yield 'n'+str(a),(s['count']>=a)&(s['count']<b)
    for k in [1,2,3]:
        yield 'empty'+str(k),s['inner'][:,:k].sum(axis=1)==0
    yield 'isolated',s['inner'].sum(axis=1)==0
    yield 'one',s['nclose']<=1
    yield 'several',s['nclose']!=1
    yield 'angular',s['companion']==s['angular_id']


def measures(g):
    y=m.outcomes(g,True)
    y['other_required']=y['required']-y['coincidence_diff']
    for k in [5,10]:
        y['nvss'+str(k)]=m.contrast(g['nvss']<=1000*k)
    return {k:y[k] for k in m.PRIMARY+DETAIL}


def coarse(h,y,width=12,offset=0):
    """Assign entire matched blocks to coarser regions by their sky centers."""
    band=h.cells//1000
    dec=(band+.5)*6.-90.
    sectors=np.maximum(1,np.rint(60.*np.cos(np.deg2rad(dec))))
    ra=(h.cells%1000+.5)*360./sectors
    cell=rs.sky_blocks(ra,dec,width,offset)
    t=h.aggregate(y)
    b,n,f=rs.counts(cell,np.column_stack([h.mass,t[:,0]-t[:,1]]))
    mass,x=f[:,0],f[:,1:]
    mean,se,loo=rs.summarize(mass,x)
    signs=rs.sign(x/np.maximum(1.e-12,np.linalg.norm(x,axis=0)),n=m.SIGNS)
    adjusted=rs.holm(signs)
    rows=[]
    for i,key in enumerate(y):
        rows.append(dict(width=width,offset=offset,blocks=len(b),outcome=key,delta=mean[i],
             se=se[i],lo_delete=loo[:,i].min(),hi_delete=loo[:,i].max(),
             p=signs[i],holm=adjusted[i],largest=mass.max()/mass.sum()))
    return rows


def forms(g):
    b=g['mask']
    r=g['required']<=40000
    n=g['nvss']<=20000
    kind=g['kind']
    grouped=dict(required=r,nvss=n,pixel=(b&3)>0,aperture=(b&12)>0,joint=r&n,
        S_only=r&~n,R_only=n&~r,isolated=r&(kind%2==0),merged=r&(kind%2==1),
        A=r&(kind>=3),B=r&(kind<=2),joint_isolated=r&n&(kind%2==0),
        joint_merged=r&n&(kind%2==1),S_rest=(~r)&((b&1)>0))
    return grouped

def diagnostics(h,g):
    rows=[]
    for k,v in forms(g).items():
        y={'on':v[:,0],'off':v[:,1:].mean(axis=1),'diff':m.contrast(v)}
        for j in range(1,v.shape[1]):
            y['offset_'+str(j)]=v[:,0].astype(float)-v[:,j]
        metrics=m.profile(h,y)[0]
        for r in metrics:
            rows.append(dict(term=k,**r))
    return rows


def radial(h,g):
    rows=[]
    for k in ['required','nvss']:
        for edge in range(5,61,5):
            flag=g[k]<=edge*1000
            ann=flag&(g[k]>(edge-5)*1000) if edge>5 else flag
            y=dict(on=flag[:,0],off=flag[:,1:].mean(axis=1),diff=m.contrast(flag),ann=m.contrast(ann))
            rows.extend(dict(term=k,sec=edge,**r) for r in m.profile(h,y)[0])
    return rows


def reuse(h,s,g):
    rows=[]
    both=forms(g)
    for key,index,flag in [('required',g['required_id'],both['required'][:,0]),
                           ('nvss',g['nvss_id'],both['nvss'][:,0]),
                           ('companion',s['companion'],np.ones(len(s['index']),bool))]:
        for name,keep in [('near',h.arm==0),('projected',h.arm==1),('all',h.arm>=0)]:
            eligible=keep&flag[h.row]
            j=h.row[eligible]
            values,idx,n=np.unique(index[j],return_inverse=True,return_counts=True)
            if (values<0).any():
                raise ValueError('negative index')
            w=np.bincount(idx,h.weight[eligible])
            a=h.block[eligible]
            lo=np.full(len(values),a.max())
            hi=np.full(len(values),a.min())
            np.minimum.at(lo,idx,a)
            np.maximum.at(hi,idx,a)
            rows.append(dict(term=key,arm=name,rows=len(j),distinct=len(values),
                       cross=(lo<hi).sum(),reused=(n>1).sum(),max_count=n.max(),
                       mass=w.sum(),mass_reused=w[n>1].sum(),max_weight=w.max()))
    return rows


def run():
    q,s,g=m.inputs()
    y=measures(g)
    h=m.design(q,s)
    main={k:y[k] for k in m.PRIMARY}
    out=[]
    for case,opts in settings(q,s):
        match=h if case=='primary' else m.design(q,s,**opts)
        out.extend(dict(test=case,**match.info(),**v) for v in m.profile(match,y)[0])
    print('rematched',len(out),flush=True)
    o.write('check',out)
    out=[]
    for label,use in splits(q,s):
        match=m.design(q,s,use=use)
        out.extend(dict(split=label,**match.info(),**v) for v in m.profile(match,y)[0])
    o.write('split',out)
    print('splits',len(out),flush=True)
    rows=[]
    for w,k in [(6,0),(12,0),(12,6),(18,0),(18,9),(24,0),(24,12)]:
        rows.extend(coarse(h,main,w,k))
    o.write('coarse',rows)
    o.write('components',diagnostics(h,g))
    o.write('radial',radial(h,g))
    o.write('reuse',reuse(h,s,g))
    print(pd.DataFrame(rows).query("outcome=='required'").to_string(index=False))


if __name__=='__main__':
    run()
