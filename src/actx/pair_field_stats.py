"""Z31. Connected-integral candidates and explicit lower-order components."""
import numpy as np
import pandas as pd
from . import pair_field as p,pair_field_estimator as m,moving_stats as ms
from .compact import write_csv
from .inference import group_sum,holm

a,al,grid=ms.a,p.al,p.grid
VARIANTS=p.VARIANTS+['high']
MAIN=['near','far','near_minus_far']
SHELLS=MAIN+['r0_12','r12_24','r24_48','r48_72']
Y=ms.Y
NULL=ms.NULL
FILES=['support','audit','matrix','tests','components','sensitivity']
TERMS={**m.TERMS,'data_anchor':m.D_ALL,'synthetic_anchor':m.R_ALL,'connected':m.CROSS,
       'first':m.LEFT,'second':m.RIGHT,'pooled':m.FULL}


def select(z,case,key):
    if case=='high':
        return z[key][:,0]-z[key][:,p.VARIANTS.index('low')]
    return z[key][:,p.VARIANTS.index(case)]


def keep(z,case):
    return (select(z,case,'n')>=p.c.MIN).all(axis=1)


def get(z,case,chosen,full=False):
    w=select(z,case,'norm')[chosen]
    y=select(z,case,'obs')[chosen]
    if full:
        if case!='main':
            raise ValueError('full moments only for main')
        return w,y,z['full_optical'][chosen],z['full_cross'][chosen]
    t,x=[select(z,case,key)[chosen] for key in ['optical','cross']]
    return w,y,t[:,:,:,:,None],x[:,:,:,:,None]


def inventory(z):
    check=pd.read_csv(p.c.OUT/'pair_field_catalog.csv')
    for j,name in enumerate(grid.LISTS):
        row=check[check['sample'].eq(name)].iloc[0]
        np.testing.assert_equal(row.anchors,z['initial'][:,j].sum())
        for case in VARIANTS:
            use=keep(z,case)
            if use.sum()<2:
                raise ValueError(('empty design',case))
            q=select(z,case,'norm')[use,j]
            q2=select(z,case,'norm2')[use,j]
            red=select(z,case,'redshift')[use,j]
            available=select(z,case,'n')[:,j]
            n=available[use].sum()
            e=select(z,case,'empty')[use,j].sum(axis=0)
            yield 'support',dict(case=case,catalog=name,prior=int(row.anchors),
                candidates=available.sum(),used=n,groups=use.sum(),weight=q.sum(),
                effective=q.sum()**2/q2.sum(),average_z=red.sum()/q.sum(),peak=q.max()/q.sum(),
                zero8=e[0],zero12=e[1],zero16=e[2])
    ok=z['audit'][:,0]>0.
    for h,block in enumerate(z['block'][ok]):
        x=z['audit'][ok][h]
        yield 'audit',dict(block=block,anchor=grid.LISTS[int(x[3])],sky=x[1],optical=x[2],
                           catalog=int(x[4]))


def reduce_axis(arr,key,axis,kernel=0):
    def use(i):
        return np.take(np.take(arr,kernel,axis=axis+1),i,axis=axis)
    full=arr.shape[axis]==5
    if key in MAIN:
        near=use(0)+use(1) if full else use(0)
        far=use(4) if full else use(1)
        return {'near':near,'far':far,'near_minus_far':near-far}[key]
    if not full:
        raise ValueError('no smaller windows available')
    return use(SHELLS.index(key)-3)


def mode(est,key,kernel=0):
    return tuple(reduce_axis(v,key,int(i!=0),kernel) for i,v in enumerate(est))


def checks(data,ref):
    vals={label:m.fit(data,coef) for label,coef in TERMS.items()}
    vals['uncentered']=m.fit(data,center=False)
    vals['orientation_change']=m.contrast(vals['first'],vals['second'])
    vals['pool_change']=m.contrast(vals['pooled'],vals['connected'])
    vals['mean_change']=m.contrast(vals['connected'],vals['uncentered'])
    for i,v in enumerate(vals['connected']):
        np.testing.assert_allclose(v,ref[i],rtol=2.e-8,atol=5.e-10)
        for q in [vals['data_anchor'][i]-vals['synthetic_anchor'][i],
               .5*(vals['first'][i]+vals['second'][i]),
               vals['DD'][i]-vals['DR'][i]-vals['RD'][i]+vals['RR'][i]]:
            np.testing.assert_allclose(v,q,atol=1.e-10)
    return vals


def matrices(n,info,val,u):
    se=ms.grouped(u)
    for i,h in np.ndindex((3,3)):
        yield dict(**info,groups=n,optical=al.RADII[i],measured=al.RADII[h],value=val[i,h],se=se[i,h])


def entries(estimate,blocks,metadata,kind,complete=False):
    val,u,leave=estimate
    for i,filt in enumerate(p.FILTERS):
        for j,field in enumerate(p.FIELDS):
            info=dict(**metadata,filter=filt,field=field)
            v,q,drop=val[i,j],u[:,i,j],leave[:,i,j]
            if complete:
                for line in matrices(len(blocks),info,v,q):
                    yield 'matrix',line
            for width,offset in a.GEO if complete or kind=='sensitivity' else a.GEO[:1]:
                delta=group_sum(q,a.merge_blocks(blocks,width,offset))
                tag=dict(**info,width=width,offset=offset,groups=len(delta))
                yield kind,dict(**tag,test='trace',**ms.measure(v,delta,drop,'trace'))
                if (complete and metadata['window'] in MAIN and metadata['kernel']=='quadratic'
                    and field in Y+['matched']):
                    yield kind,dict(**tag,test='all',**ms.full(v,delta,drop,width==6))


def survey_results(z):
    yield from inventory(z)
    use=keep(z,'main')
    blocks=z['block'][use]
    main=m.fit(get(z,'main',use,True))
    compressed=get(z,'main',use)
    ref=m.fit(compressed)
    for j,kernel in enumerate(grid.KERNELS):
        for key in SHELLS:
            current=mode(main,key,j)
            if j==0 and key in MAIN:
                for x,y in zip(current,mode(ref,key)):
                    np.testing.assert_allclose(x,y,rtol=1.e-8,atol=5.e-10)
            yield from entries(current,blocks,dict(kernel=kernel,window=key),'tests',True)
    for name,fit in checks(compressed,ref).items():
        for key in MAIN:
            yield from entries(mode(fit,key),blocks,dict(term=name,window=key),'components')
    for case in VARIANTS[1:]:
        active=keep(z,case)
        fit=m.fit(get(z,case,active))
        for key in MAIN:
            yield from entries(mode(fit,key),z['block'][active],dict(case=case,window=key),'sensitivity')
    for left,right in [('strict','main'),('mask5','select5'),('select5','main'),
                       ('high','low'),('deep','main')]:
        shared=keep(z,left)&keep(z,right)
        fit=m.contrast(m.fit(get(z,left,shared)),m.fit(get(z,right,shared)))
        key=left+'_minus_'+right
        for h in MAIN:
            yield from entries(mode(fit,h),z['block'][shared],dict(case=key,window=h),'sensitivity')


def adjust(t):
    main=t.kernel.eq('quadratic')&t.test.eq('trace')
    near=t.window.isin(['near','near_minus_far'])
    y=t.field.isin(Y)
    controls=(near&t.field.isin(NULL))|(t.window.eq('far')&y)
    for name,mask,prob,n in [('maps',main&near&y,'one',8),
                ('clusters',main&near&t.field.eq('matched'),'one',4),
                ('controls',main&controls,'two',16)]:
        groups=t[mask].groupby(['width','offset'])
        if len(groups)!=len(a.GEO) or (groups.size()!=n).any():
            raise ValueError('family size')
        t.loc[mask,'family']=name
        t.loc[mask,'adjusted']=groups[prob].transform(holm)


def run():
    z=p.collect(read_only=True)
    out={k:[] for k in FILES}
    for key,row in survey_results(z):
        out[key].append(row)
    data={key:pd.DataFrame(v) for key,v in out.items()}
    t=data['tests']
    adjust(t)
    print(data['support'].query("case=='main'").to_string(index=False))
    print(t[t.width.eq(6)&t.family.notna()][['filter','field','window','value','se','stat',
               'adjusted']].to_string(index=False))
    for key,v in data.items():
        write_csv(p.c.OUT/f'pair_field_{key}.csv',v)


if __name__=='__main__':
    run()
