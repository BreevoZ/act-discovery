"""Z26f. Cylinder perturbations with paired, fixed-support errors."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from . import cylinder_controls as m
from .pair_reference import cached
from .compact import signature,write_csv
from .square_local_stats import standard

d,c,cx,a=m.d,m.c,m.cx,m.a
DEFS={'base':(12.,24.,3.),'R8':(8.,24.,3.),'R16':(16.,24.,3.),'L12':(12.,12.,3.),
      'L48':(12.,48.,3.),'A0':(12.,24.,0.),'A6':(12.,24.,6.)}
SUPPORT=['native','common']
MODELS=['main','joint']
BASE=c.BASE/'perturb'


def boundary(tag,place,length):
    limit=max(c.L,length)
    if place=='north':
        return cx.boundaries(tag)+np.array([limit-c.L,c.L-limit])
    if place!='act':
        raise ValueError('footprint')
    return c.linear.radial()(c.cd.DOMAIN[tag])+np.array([limit,-limit])


def alternate(src,tab,radius,length,angle):
    grid=c.Grid(src,tab.chi.min(),radius,length)
    t=grid.evaluate(tab,angle)
    idx=np.unique(np.r_[np.linspace(0,len(tab)-1,12,dtype=int),t[:,0].argmax()])
    test=np.stack([c.brute(row,grid.points,radius,length,angle) for row in c.coords(tab.iloc[idx])])
    np.testing.assert_allclose(t[idx],test,atol=2.e-10,rtol=1.e-10)
    return t,len(idx),abs(t[idx]-test).max()


def nested(data):
    base=data['base']
    for key,t in data.items():
        if (key in ('R8','L12','A6') and np.any(t[:,0]>base[:,0]) or
            key in ('R16','L48','A0') and np.any(t[:,0]<base[:,0])):
            raise ValueError('nested counts')
        if key in ('A0','A6'):
            np.testing.assert_array_equal(t[:,0]+t[:,6],base[:,0]+base[:,6])
    np.testing.assert_array_equal(data['A0'][:,6],0.)


def inputs(tag,place,xray):
    if place=='act':
        full,idx,tab,t,_,_=c.collect(tag)
        plate=d.m.plate(tag,full)
        sky={f:plate[idx,a.OBS.index((f,2.1))] for f in ['y4','cib4']}
        mark,_,_=d.catalog_sky(tab,d.cp.Catalogs.read())
        sky.update(zip(m.CAT,mark.T))
    else:
        tab,t=cx.north(tag)
        all_fields,_,_=cx.xr.matches(tab,xray)
        sky={f:all_fields[f] for f in m.CAT}
    return tab,t,sky


def fits(tab,data,eligible,sky,block):
    nested(data)
    common=np.logical_and.reduce(list(eligible.values()))
    common,common_blocks=c.subset(tab,data['base'],mask=common)
    ng=len(block)
    shape=(len(DEFS),len(SUPPORT),ng)
    n=np.zeros(shape,int)
    hits=np.zeros(shape,int)
    rank=np.zeros(shape+(2,),int)
    power=np.zeros(shape+(2,4))
    raw=np.zeros(power.shape+(len(sky),))
    y=np.column_stack(list(sky.values()))
    by=tab.groupby('block').indices
    core=data['base'][:,6]
    for j,(key,t) in enumerate(data.items()):
        u=eligible[key]
        x=np.zeros((len(t),3))
        x[u]=c.evaluate(t[u])
        if (common&~u).any():
            raise ValueError('support')
        def one(i):
            idx=by[block[i]]
            for s,q in enumerate([u,common]):
                rows=idx[q[idx]]
                if not len(rows):
                    continue
                if len(rows)<c.MIN:
                    raise ArithmeticError('area selection')
                n[j,s,i]=len(rows)
                hits[j,s,i]=t[rows,0].sum()
                part=t[rows]
                part[:,6]=core[rows]
                for h,model in enumerate(MODELS):
                    net,power[j,s,i,h],rank[j,s,i,h]=m.projection(
                        tab.iloc[rows],part,x[rows],model)
                    raw[j,s,i,h]=net.T@y[rows]
        with ThreadPoolExecutor(max_workers=3) as pool:
            list(pool.map(one,range(ng)))
        np.testing.assert_equal(n[j,0].sum(),u.sum())
        np.testing.assert_array_equal(block[n[j,1]>0],common_blocks)
    np.testing.assert_array_equal(n[:,1],np.broadcast_to(n[0,1],n[:,1].shape))
    return dict(block=block,n=n,hits=hits,rank=rank,power=power,raw=raw)


def collect(tag,place,xray):
    start=monotonic()
    tab,t,sky=inputs(tag,place,xray)
    block=np.unique(tab.block.values)
    stamp=signature(Path(__file__),*[Path(v.__file__) for v in (d,m,cx,cx.xr,d.pv,c.ss)],
                    Path(c.ss.__file__).with_suffix('.cpp'),c.key(tag),tab.id.values,tab.chi.values,
                    tab.kind.values,tab.ra.values,tab.dec.values,tab.block.values,block,
                    t,list(sky),*sky.values(),place,DEFS,MODELS)
    def build():
        src=c.sources(tag)
        data={'base':t}
        audit=np.zeros((len(DEFS),2))
        eligible={}
        for j,(key,(r,l,b)) in enumerate(DEFS.items()):
            if j:
                data[key],audit[j,0],audit[j,1]=alternate(src,tab,r,l,b)
            left,right=boundary(tag,place,l)
            ok=tab.chi.between(left,right).values
            if l<=c.L and not ok.all():
                raise ValueError('redshift clearance')
            eligible[key]=c.subset(tab,data[key],mask=ok)[0]
            print(tag,place,key,eligible[key].sum(),round(monotonic()-start,1),flush=True)
        del src
        return dict(audit=audit,**fits(tab,data,eligible,sky,block))
    z=cached(BASE/f'{tag}_{place}.npz',stamp,build)
    np.testing.assert_array_equal(z['block'],block)
    if ((z['n'][...,None]<(z['rank']+3)*(z['n'][...,None]>0)).any() or
        (z['power'][z['n']>0]<=0.).any() or (z['raw'][z['n']==0]!=0.).any() or
        not all(np.isfinite(v).all() for v in z.values())):
        raise ArithmeticError('regional information')
    print(tag,place,'verified',round(monotonic()-start,1),flush=True)
    return z,list(sky)


def slopes(n,p,y):
    ok=n>0
    value,u,loo=a.scalar(p,y)
    rms,v,refit=standard(n[ok],p[ok],y[ok])
    vv=np.zeros_like(u)
    vv[ok]=v
    return value,u,loo,rms,vv


def series(z,fields,s,h,k):
    for j,(key,(r,l,b)) in enumerate(DEFS.items()):
        n=z['n'][j,s]
        ok=n>0
        p=z['power'][j,s,:,h,k]
        y=z['raw'][j,s,:,h,k]
        value,u,loo,rms,v=slopes(n,p,y)
        if j==0:
            sel=ok
            base,base_u,base_rms,base_v=value,u,rms,v
        both=sel|ok
        for w,offset in m.GROUPS:
            reg=a.merge_blocks(z['block'],w,offset)
            se=m.errors(u[ok],reg[ok])
            std_se=m.errors(v[ok],reg[ok])
            diff=m.errors((u-base_u)[both],reg[both])
            diff_rms=m.errors((v-base_v)[both],reg[both])
            for f,field in enumerate(fields):
                yield dict(support=SUPPORT[s],model=MODELS[h],term=cx.TERMS[k],width=w,field=field,
                   variation=key,radius=r,length=l,inner=b,areas=ok.sum(),groups=len(np.unique(reg[ok])),
                   n=n.sum(),min_df=(n-z['rank'][j,s,:,h]-3)[ok].min(),
                   neighbors=z['hits'][j,s].sum(),rms=np.sqrt(p.sum()/n.sum()),
                   value=value[f],se=se[f],change=value[f]-base[f],change_se=diff[f],
                   low=loo[ok,f].min(),high=loo[ok,f].max(),standard=rms[f],standard_se=std_se[f],
                   delta=rms[f]-base_rms[f],delta_se=diff_rms[f])


def run():
    xray,_=cx.xr.catalogs()
    rows=[]
    checks=[]
    for tag in cx.TAGS:
        for place in ['act','north']:
            z,fields=collect(tag,place,xray)
            for j,key in enumerate(DEFS):
                checks.append(dict(survey=tag,place=place,variation=key,checks=z['audit'][j,0],
                  error=z['audit'][j,1],eligible=z['n'][j,0].sum(),common=z['n'][j,1].sum()))
            for s,_ in enumerate(SUPPORT):
                for h,_ in enumerate(MODELS):
                    for k,_ in enumerate(cx.TERMS):
                        rows.extend(dict(survey=tag,place=place,**row) for row in series(z,fields,s,h,k))
    frame=pd.DataFrame(rows)
    ref=pd.read_csv(c.OUT/'cylinder_controls.csv')
    sel=frame[(frame.variation=='base')&(frame.support=='native')]
    old=ref[ref['case'].isin(MODELS)].rename(columns={'case':'model'})
    test=sel.merge(old,on=['survey','place','model','term','field','width'],validate='one_to_one')
    if len(test)!=len(sel):
        raise ValueError('prior fit coverage')
    for col in ['n','value','se']:
        np.testing.assert_allclose(test[col+'_x'],test[col+'_y'],atol=1.e-10)
    print(frame[(frame.support=='common')&(frame.width==6)&(frame.term=='H')&(frame.field=='any3')][
        ['survey','place','model','variation','n','standard','standard_se','delta','delta_se']
        ].round(7).to_string(index=False))
    write_csv(c.OUT/'cylinder_scales.csv',frame)
    write_csv(c.OUT/'cylinder_scale_checks.csv',pd.DataFrame(checks))


if __name__=='__main__':
    run()
