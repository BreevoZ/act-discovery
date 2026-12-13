"""Z22. Angular response, paired tests and minimum-foreground amplitudes."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import patch_data as d
from .cmass_moments import GEO,merge_blocks
from .inference import group_sum,holm
from .compact import write_csv

px=d.px
OUT=d.d.OUT
METHODS=['baseline','local','discarded','change','half','local_minus_discarded']
FIELDS=d.FIELDS+['B_minus_T']
MAIN=['local','half']
INDEX={name:np.flatnonzero(np.array(d.SLOT)==j) for j,name in enumerate(d.POOLS)}


def augmented(a):
    return np.concatenate([a,a[...,0:1,:]-a[...,1:2,:]],axis=-2)


def combine(z,role,m,j):
    info=z['info'][:,m][:,INDEX[role],j,:]
    total=z['totals'][:,m][:,INDEX[role],j]
    use=info[:,:,0].sum(axis=1)>0.
    block=z['block'][use]
    raw=info[use].sum(axis=1)
    w=dict(zip(d.COUNTS,raw.T))
    # The maximum is across roles in the region, not a sum of maxima.
    w['max_weight']=info[use][...,d.COUNTS.index('max_weight')].max(axis=1)
    t=augmented(total[use].sum(axis=1))
    x=w['exposure']
    y=w['retained']
    u=t[:,0]
    v=t[:,1]
    return block,w,x,y,u,v


def linearize(x,y,u,v):
    den=np.column_stack([x,y,x-y])
    if (den<-(1.+x[:,None])*1.e-9).any() or den.sum(axis=0).min()<=0.:
        raise ValueError('exposure')
    num=np.stack([u,v,u-v],axis=1)
    fit=num.sum(axis=0)/den.sum(axis=0)[:,None,None]
    g=(num-den[:,:,None,None]*fit)/den.sum(axis=0)[None,:,None,None]
    np.testing.assert_allclose(g.sum(axis=0),0.,atol=1.e-9)
    f=y.sum()/x.sum()
    np.testing.assert_allclose(fit[0],f*fit[1]+(1-f)*fit[2],atol=1.e-10)
    extra=np.array([[1,0,0],[0,1,0],[0,0,1],[-1,1,0],[-.5,1,0],[0,1,-1]])
    fit=np.einsum('ab,bfr->afr',extra,fit)
    g=np.einsum('ab,gbfr->gafr',extra,g)
    return fit,g


def analyze(z,role,m,j,tables,primary):
    width,shift=px.GRIDS[j]
    meta=dict(sample=role,mask=d.d.MASKS[m],patch=width,shift=shift)
    block,w,x,y,u,v=combine(z,role,m,j)
    fit,g=linearize(x,y,u,v)
    ratio=y.sum()/x.sum()
    delta=(y-ratio*x)/x.sum()
    count=len(x)
    n=int(w['n'].sum())
    k=np.sqrt(n*w['patch_power'].sum())/x.sum()
    stats=np.sqrt(count/(count-1))
    tables['support'].append(dict(**meta,n=n,regions=count,exposure=x.sum(),retained=y.sum(),share=ratio,
                                   share_se=np.linalg.norm(delta)*stats,patches=int(w['patches'].sum()),
                                   singletons=int(w['singletons'].sum()),zero_regions=int((y<1.e-9).sum()),
                                   effective=y.sum()**2/w['fourth'].sum(),peak=w['max_weight'].max()/y.sum(),
                                   abs_sum=w['absolute'].sum()/y.sum(),sensitivity=k,
                                   largest_cell=y.max()/y.sum(),strict_refit=int(m==1)))
    nominal=(j==px.PRIMARY and m==0)
    if j==px.PRIMARY:
        for b,h in enumerate(block):
            row=dict(**meta,block=h,n=int(w['n'][b]),exposure=x[b],retained=y[b],
                     patch_power=w['patch_power'][b],singletons=int(w['singletons'][b]))
            for i,name in enumerate(FIELDS[:2]):
                row['q_'+name]=u[b,i,0]
                row['r_'+name]=v[b,i,0]
            tables['regions'].append(row)
    if nominal:
        for i,key in enumerate(METHODS):
            if key in MAIN+['change']:
                for f,field in enumerate(FIELDS[:2]):
                    primary[(key,role,field)]=block,fit[i,f,0],g[:,i,f,0]
    for group,off in (GEO if nominal else [(6.,0.)]):
        h=merge_blocks(block,group,off)
        a=group_sum(g,h)
        regions=len(a)
        se=np.linalg.norm(a,axis=0)*np.sqrt(regions/(regions-1))
        if (se<=0.).any() or not np.isfinite(se).all():
            raise ArithmeticError('regional errors')
        t=fit/se
        p=student.sf(t,regions-1)
        p2=2.*student.sf(abs(t),regions-1)
        for i,method in enumerate(METHODS):
            for f,field in enumerate(FIELDS):
                for r,rad in enumerate(d.d.RADII[:2]):
                    if group!=6. and (r or f>=2):
                        continue
                    ix=i,f,r
                    row=dict(**meta,method=method,field=field,radius=rad,width=group,offset=off,
                          regions=regions,n=n,value=fit[ix],se=se[ix],t=t[ix],upper=p[ix],p=p2[ix])
                    if not i and k>0:
                        row['required_rms']=abs(fit[ix])/k
                    tables['estimates'].append(row)


def assess(t,primary):
    """Rademacher perturbations of the centered paired influence on shared sky."""
    selected=(t.patch==15.)&(t['mask']=='main')&(t['shift']==0.)&(t.radius==1.5)&t.field.isin(FIELDS[:2])
    for condition,keys in [(selected,MAIN+['change']),
                            ((t.width==6.)&(t.radius==1.5)&t.field.isin(FIELDS[:2]),MAIN+['change'])]:
        rows=t[condition&t.method.isin(keys)]
        groups=['mask','patch','shift','method','width','offset']
        for _,a in rows.groupby(groups):
            if len(a)!=6:
                raise ValueError('family')
            col='p' if a.method.iloc[0]=='change' else 'upper'
            output='adjusted' if condition is selected else 'diagnostic_adjusted'
            t.loc[a.index,output]=holm(a[col].values)
    union=np.unique(np.concatenate([v[0] for v in primary.values()]))
    x=np.zeros((len(union),len(primary)))
    for i,(b,value,v) in enumerate(primary.values()):
        x[np.searchsorted(union,b),i]=v
    rng=np.random.default_rng(94612)
    for width,off in GEO:
        y=group_sum(x,merge_blocks(union,width,off))
        idx=[]
        for (method,role,field) in primary:
            rows=t[selected&(t.width==width)&(t.offset==off)&(t['sample']==role)&
                   (t.field==field)&(t.method==method)]
            if len(rows)!=1:
                raise ValueError('score key')
            idx.append(rows.index[0])
        u=t.loc[idx]
        n=u.regions.to_numpy()
        se=np.sqrt(n/(n-1))*np.linalg.norm(y,axis=0)
        np.testing.assert_allclose(se,u.se,atol=1.e-12)
        y*=np.sqrt(n/(n-1))
        two=(u.method=='change').values
        truth=u.value.values
        k=np.zeros(len(idx),int)
        draws=65535 if width==6 else 16383
        for first in range(0,draws,2048):
            signs=2*rng.integers(0,2,size=(min(draws-first,2048),len(y)))-1
            scores=signs@y
            k+=np.sum(np.where(two,abs(scores)>=abs(truth),scores>=truth),axis=0)
        t.loc[idx,'sign']=(1.+k)/(draws+1.)
        for method in MAIN+['change']:
            sub=t.loc[idx]
            a=sub[sub.method==method]
            t.loc[a.index,'sign_adjusted']=holm(a.sign.values)


def bounds(z,t,tables):
    for m,mask in enumerate(d.d.MASKS):
        for j,(patch,shift) in enumerate(px.GRIDS):
            raw=z['info'][:,m,:,j].sum(axis=0)
            n=raw[d.UNION,0].sum()
            denom=np.array([raw[cols,4].sum() for cols in INDEX.values()])
            g=z['gram'][:,m,j].sum(axis=0)
            s=n*g/np.outer(denom,denom)
            precision=px.inverse(s)
            a=t[(t.patch==patch)&(t['shift']==shift)&(t.width==6.)&(t['mask']==mask)
                &(t.method=='baseline')&(t.radius==1.5)]
            form=dict(mask=mask,patch=patch,shift=shift,union=n)
            for k,role in enumerate(d.POOLS):
                for l,other in enumerate(d.POOLS):
                    tables['metric'].append(dict(**form,sample=role,other=other,value=s[k,l],
                        cosine=s[k,l]/np.sqrt(s[k,k]*s[l,l]),unit_response=np.sqrt(s[k,k])))
            lo=[]
            hi=[]
            for f in FIELDS[:2]:
                h=a[a.field==f].set_index('sample').loc[d.POOLS]
                b=h.value.values
                delta=student.ppf(1.-.05/12.,h.regions-1)*h.se.values
                rms=np.sqrt(b@precision@b)
                lower,fit=px.box(s,b,delta)
                coef=n*(precision@b)/denom
                np.testing.assert_allclose((g@coef)/denom,b,atol=1.e-12)
                np.testing.assert_allclose(coef@g@coef/n,rms*rms,atol=1.e-12)
                values={key+'_'+name:x for key,row in [('coef',coef),('band',delta),('fit',fit)]
                        for name,x in zip(d.POOLS,row)}
                tables['bounds'].append(dict(**form,field=f,minimum=rms,lower=lower,**values))
                lo.append(b-delta)
                hi.append(b+delta)
            low=np.maximum(*lo)
            high=np.minimum(*hi)
            if (low<=high).all():
                val,fit=px.box(s,(high+low)/2.,(high-low)/2.)
                tables['bounds'].append(dict(**form,field='common_interval',lower=val,
                                        **{'fit_'+k:x for k,x in zip(d.POOLS,fit)}))
            else:
                tables['bounds'].append(dict(**form,field='common_interval',lower=np.inf))


def modes(z,tables):
    for role,cols in INDEX.items():
        v=z['wave'][:,cols].sum(axis=(0,1))
        info=z['info'][:,0][:,cols].sum(axis=(0,1))
        y0=info[0,4]
        ref=None
        for i,j in enumerate(d.WAVE_GRIDS):
            power=y0 if j<0 else info[j,5]
            response=v[i]/power
            amp=np.linalg.norm(response,axis=-1)
            sd=np.sqrt(np.mean(amp**2,axis=-1))
            if j<0:
                ref=sd
            ratio=sd/ref
            patch,shift=px.GRIDS[j] if j>=0 else (0.,0.)
            for k,wave in enumerate(px.WAVE):
                tables['wave'].append(dict(sample=role,patch=patch,shift=shift,wavelength=wave,
                       directions=px.DIRECTIONS,rms=sd[k],relative=ratio[k],max_phase=np.sqrt(2.)*amp[k].max(),
                       reference=ref[k],mean_mode_power=(amp[k]**2).mean(),
                       direction_mc=np.std(amp[k]**2,ddof=1)/np.sqrt(px.DIRECTIONS)))


def verify(t):
    a=pd.read_csv(OUT/'velocity_shape_profiles.csv')
    b=pd.read_csv(OUT/'shell_profiles.csv')
    base=t[(t.method=='baseline')&(t.width==6.)&(t['mask']=='main')]
    a=a[(a.tag=='lrg')&(a.part=='all')&(a.proxy=='primary')&(a.radius<=2.1)].copy()
    a['sample']='original'
    b=b[b['sample'].isin(['red','reverse'])&(b['mask']=='main')&(b.kind=='value')&
        (b.proxy=='cross_primary')&(b.radius<=2.1)]
    ref=pd.concat([a,b])
    ref.field=ref.field.replace({'tsznull':'T','difference':'B_minus_T'})
    q=base.merge(ref,on=['sample','field','radius'],suffixes=('','_ref'),validate='many_to_one')
    if len(q)!=len(ref)*len(px.GRIDS):
        raise ValueError('historical matches')
    for name in ['n','regions','value','se']:
        np.testing.assert_allclose(q[name],q[name+'_ref'],rtol=1.e-8,atol=1.e-10)


def run():
    z=d.collect()
    tables={k:[] for k in ['estimates','regions','support','bounds','metric','wave']}
    primary={}
    for name in d.POOLS:
        for m in range(2):
            for j in range(d.M):
                analyze(z,name,m,j,tables,primary)
    t=pd.DataFrame(tables['estimates'])
    verify(t)
    assess(t,primary)
    bounds(z,t,tables)
    modes(z,tables)
    tables['estimates']=t
    for name,v in tables.items():
        write_csv(OUT/f'patch_{name}.csv',pd.DataFrame(v))
    print(t[(t.width==6)&t.adjusted.notna()][
        ['sample','field','method','value','se','t','adjusted','sign_adjusted']].round(6).to_string(index=False))
    for name in ['bounds','support']:
        h=pd.DataFrame(tables[name])
        print(h[(h['mask']=='main')&(h['shift']==0)&(h.patch==15)].round(6).to_string(index=False))


if __name__=='__main__':
    run()
