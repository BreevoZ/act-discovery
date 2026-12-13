"""Z26d. Paired decomposition of sensitivity to close and outer neighbors."""
from concurrent.futures import ThreadPoolExecutor
from itertools import permutations
from time import monotonic
import numpy as np
import pandas as pd
from . import cylinder_xray as cx
from .inference import group_sum
from .compact import write_csv

d,c,a=cx.d,cx.c,cx.a
SETS='CSW'
BUNDLES=[(''.join(key for k,key in enumerate(SETS) if i&(1<<k)) or 'main') for i in range(8)]
EXTRA=['joint','zero','positive','clear_joint']
FIELDS=['y4','cib4','B','T']
CAT=['any3','best','unmatched_z']
GROUPS=[(6.,0.),(18.,0.)]


def shapley(values):
    """Average slope losses along the six paths through a three-cube."""
    if values.shape[0]!=8:
        raise ValueError('expected 8 models')
    out=np.zeros((3,)+values.shape[1:])
    for order in permutations(range(3)):
        i=0
        for j in order:
            k=i|(1<<j)
            out[j]+=(values[i]-values[k])/6.
            i=k
    np.testing.assert_allclose(out.sum(axis=0),values[0]-values[7],atol=1.e-12)
    return out


def source_units(n,i,j):
    """One unit per represented detection, split among its eligible galaxies."""
    _,inverse,count=np.unique(j,return_inverse=True,return_counts=True)
    y=np.bincount(i,weights=1./count[inverse.ravel()],minlength=n)
    if (len(y)!=n or not np.isclose(y.sum(),len(count),rtol=1.e-12)):
        raise ValueError('source weights')
    return y.astype(float)


def projection(tab,t,x,case):
    controls=d.design(tab,t,'core')
    n=t[:,0]
    counts=n
    if case in ('joint','clear_joint'):
        _,counts=np.unique(t[:,[0,6]],axis=0,return_inverse=True)
        counts=counts.ravel()
        extras='SW'
    elif case in ('zero','positive'):
        extras=SETS
    elif case in BUNDLES:
        extras=case
    else:
        raise ValueError('optical adjustment')
    mask=np.array([key in extras for key in 'CCSSW'])
    z=np.column_stack([controls[:,:-5],controls[:,-5:][:,mask]])
    res,r=d.partial(z,x,counts,np.ones(len(t)))
    g=res['gram']
    h=r@((g@cx.VECTOR)/res['d'])
    net=np.column_stack([r,h])
    p=np.r_[res['d'],cx.VECTOR@g@cx.VECTOR]
    np.testing.assert_allclose((net*net).sum(axis=0),p,rtol=2.e-10,atol=1.e-8)
    if case in ('joint','clear_joint'):
        np.testing.assert_allclose(net.T@t[:,6],0.,atol=1.e-7)
    return net,p,res['rank']


def load(tag,place,xray,act):
    if place=='act':
        full,idx,tab,t,block=d.populations(tag)
        ref=act
        mark,clear,ij=d.catalog_sky(tab,d.cp.Catalogs.read())
        plate=d.m.plate(tag,full)
        sky={s:plate[idx,a.OBS.index((s,2.1))] for s in FIELDS}
        i,j=ij.T
        sky.update(zip(CAT,mark.T))
    elif place=='north':
        tab,t=cx.north(tag)
        use,block=c.subset(tab,t)
        tab=tab.iloc[use].reset_index(drop=True)
        t=t[use]
        ref=xray
        vals,i,j=cx.xr.matches(tab,ref)
        sky={s:vals[s] for s in CAT+['photo']}
        clear=None
    else:
        raise ValueError('footprint')
    z=tab.z.values[i]
    linked=abs(z-ref.z[j])<.03*(1.+z)
    pairs={'any3':(i,j),'best':(i[linked],j[linked])}
    for key,(ic,jc) in pairs.items():
        sky['unit_'+key]=source_units(len(tab),ic,jc)
        np.testing.assert_array_equal(sky['unit_'+key]>0.,sky[key]>0.)
    return tab,t,block,sky,clear,pairs


def area(tab,t,x,y,clear,cases):
    n=len(t)
    main=np.ones(n,bool)
    selections=dict(zero=t[:,6]==0.,positive=t[:,6]>0.,clear_joint=clear)
    size=np.zeros(len(cases),int)
    rank=np.zeros_like(size)
    power=np.zeros((len(cases),4))
    score=np.zeros((len(cases),4,y.shape[1]))
    total=np.zeros((len(cases),y.shape[1]))
    exact=None
    for k,case in enumerate(cases):
        q=selections.get(case,main)
        if q.sum()<c.MIN:
            if case in BUNDLES+['joint']:
                raise ValueError('ineligible area')
            continue
        net,power[k],rank[k]=projection(tab.iloc[q],t[q],x[q],case)
        size[k]=q.sum()
        total[k]=y[q].sum(axis=0)
        score[k]=net.T@y[q]
        if case=='joint':
            exact=net
    return size,rank,power,score,total,exact


def fits(tab,t,block,sky,clear,pairs):
    y=np.column_stack(list(sky.values()))
    x=c.evaluate(t)
    cases=BUNDLES+(EXTRA if clear is not None else EXTRA[:-1])
    by=tab.groupby('block').indices
    def job(b):
        i=by[b]
        return area(tab.iloc[i],t[i],x[i],y[i],None if clear is None else clear[i],cases)
    with ThreadPoolExecutor(max_workers=3) as pool:
        data=list(pool.map(job,block))
    n,rank,power,score,total=(np.stack(z) for z in list(zip(*data))[:-1])
    net=np.empty((len(tab),4))
    for b,row in zip(block,data):
        net[by[b]]=row[-1]
    joint=cases.index('joint')
    leave={}
    for key,(i,j) in pairs.items():
        info,drop=cx.deletions(net,power[:,joint],i,j)
        if info['galaxies']!=sky[key].sum() or not len(drop):
            raise ValueError('source coverage')
        leave[key]=(info,drop)
    np.testing.assert_allclose(net.T@y,score[:,joint].sum(axis=0),atol=2.e-8)
    if (n[:,0].sum()!=len(tab) or (rank[n>0]+3>n[n>0]).any() or
        (power[n==0]!=0.).any() or (power[n>0]<=0.).any()):
        raise ArithmeticError('inconsistent selection')
    return cases,n,rank,power,score,total,leave


def errors(u,group):
    w=group_sum(u,group)
    if len(w)<2:
        return np.full(u.shape[1:],np.nan)
    e=np.linalg.norm(w,axis=0)*np.sqrt(len(w)/(len(w)-1.))
    return np.where(e>1.e-14,e,np.nan)


def contrasts(beta,influence,deletes):
    """Include the paired loss of the full nested fit and the three allocations."""
    def stack(x):
        return np.concatenate([(x[0]-x[7])[None],shapley(x[:8])])
    return tuple(map(stack,(beta,influence,deletes)))


def summaries(tab,t,block,sky,clear,pairs):
    cases,n,rank,power,score,total,leave=fits(tab,t,block,sky,clear,pairs)
    for k,term in enumerate(cx.TERMS):
        base=[a.scalar(power[:,i,k],score[:,i,k]) for i in range(len(cases))]
        beta,inf,loo=(np.stack(v) for v in zip(*base))
        contrast,u,drop=contrasts(beta,inf,loo)
        for width,offset in GROUPS:
            group=a.merge_blocks(block,width,offset)
            for i,case in enumerate(cases):
                ok=n[:,i]>0
                se=errors(inf[i,ok],group[ok])
                delta=errors(inf[i]-inf[0],group)
                for f,field in enumerate(sky):
                    mean=total[:,i,f].sum()/n[:,i].sum()
                    row=dict(width=width,term=term,case=case,field=field,
                        n=n[:,i].sum(),areas=ok.sum(),groups=np.unique(group[ok]).size,
                        min_df=(n[ok,i]-rank[ok,i]-3).min(),exposure=power[:,i,k].sum(),
                        mean=mean,value=beta[i,f],se=se[f],change=beta[i,f]-beta[0,f],
                        change_se=delta[f],relative=beta[i,f]/mean if field not in FIELDS and mean>0. else np.nan,
                        low=loo[i,ok,f].min(),high=loo[i,ok,f].max())
                    if case=='joint' and field in leave:
                        info,trial=leave[field]
                        row.update(**info,source_min=trial[:,k].min(),source_max=trial[:,k].max())
                    yield row
            for i,label in enumerate(['all',*SETS]):
                se=errors(u[i],group)
                for f,field in enumerate(sky):
                    yield dict(width=width,term=term,case='loss_'+label,field=field,
                         n=n[:,0].sum(),areas=len(n),groups=np.unique(group).size,
                         value=contrast[i,f],se=se[f],low=drop[i,:,f].min(),high=drop[i,:,f].max())


def verify(result):
    """Compare both ends of the cube to the independently saved Z26b and c outputs."""
    for place in ['act','north']:
        key='fits' if place=='act' else 'xray'
        ref=pd.read_csv(c.OUT/f'cylinder_{key}.csv')
        if place=='act':
            ref=ref[(ref.radius==2.1)|(ref.radius==3.)&ref.field.isin(['any3','matched3','unmatched3'])]
            ref=ref.replace({'field':{'matched3':'best','unmatched3':'unmatched_z'}})
        else:
            ref=ref[ref.place==place]
        fields=['survey','term','width','field']
        for case,model in [('main','main'),('CSW','core')]:
            trial=result[(result.place==place)&(result.case==case)&(result.width==6)]
            old=ref[(ref.width==6)&(ref.model==model)]
            merged=trial.merge(old,on=fields,validate='one_to_one')
            if len(merged)!=(42 if place=='act' else 32):
                raise ValueError(('reference size',len(merged)))
            for suffix in ['value','se']:
                np.testing.assert_allclose(merged[suffix+'_x'],merged[suffix+'_y'],atol=1.e-11)


def run():
    start=monotonic()
    data=[]
    xray,act=cx.xr.catalogs()
    for tag in cx.TAGS:
        for place in ['act','north']:
            inputs=load(tag,place,xray,act)
            data.extend(dict(survey=tag,place=place,**row) for row in summaries(*inputs))
            print(tag,place,len(inputs[0]),round(monotonic()-start,1),flush=True)
            del inputs
    frame=pd.DataFrame(data)
    verify(frame)
    print(frame[(frame.width==6)&frame['case'].isin(['main','CSW','joint','loss_C','loss_S','loss_W'])&
        (((frame.term=='U')&(frame.field=='y4'))|((frame.term=='H')&(frame.field=='any3')))]
        [['survey','place','term','case','field','value','se']].round(8).to_string(index=False))
    write_csv(c.OUT/'cylinder_controls.csv',frame)


if __name__=='__main__':
    run()
