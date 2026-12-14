"""Z39. Regional contrasts of translated gates, translated tags and their interaction."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import translation_model as m,coverage_stats as s
from .inference import group_sum,holm
from .compact import write_csv

v,e,t,ex=m.v,m.e,m.t,m.ex
FILES=['support','audit','response','matrix','effects','primary','derivative']
X={'xmatch','xother'}


def inventory(area,b,z):
    n=z['n']
    for i,u in enumerate(m.OFFSETS):
        for j,design in enumerate(ex.DESIGNS):
            for key,idx,div in [('D',0,1.),('R',slice(1,3),2.)]:
                def val(label):
                    return z[label][:,i,j,idx].sum()
                w=val('q')
                yield dict(area=area,regions=len(b),gate=u,design=design,list=key,n=val('n'),
                    weight=w/div,effective=w*w/val('q2'),mean_z=val('z')/w,deep=val('deep')/w,
                    retained=w/z['q'][:,i,0,idx].sum())


def audit(z,err):
    for j,h in enumerate(z['block']):
        line=dict(cell=h,mask_error=z['audit'][j,0],catalog_error=z['audit'][j,1],
                  prior_max=err,ties=z['ties'][j])
        for k,key in enumerate(e.grid.LISTS):
            line['before_'+key]=z['n_input'][j,k]
            line['common_'+key]=z['n_common'][j,k]
            line['minimum_'+key]=z['n'][j,0,1:,2,k].min()
        yield line


def select_fields(area):
    return [f for f in m.FIELDS if area=='west' or f not in X]


def entries(area,val,u):
    se=s.scale(u)
    for k,window in enumerate(m.WIN):
        for j,name in enumerate(m.NAMES):
            for field in select_fields(area):
                start=m.column(field)
                meta=dict(area=area,window=window,design=name,field=field)
                for i,a in enumerate(m.OFFSETS):
                    idx=i,j,k,start
                    yield 'response',dict(**meta,gate=a,value=val[idx],se=se[idx])
                    if field in t.FIELDS and window=='near_minus_far':
                        for col,b in enumerate(m.OFFSETS):
                            cell=i,j,k,start+col+1
                            yield 'matrix',dict(**meta,gate=a,tag=b,value=val[cell],se=se[cell])
                if window!='near_minus_far' and name not in ['local','main']:
                    continue
                x,dx=[m.projections(y,name,field,window) for y in [val,u]]
                for mode,y in x.items():
                    if window!='near_minus_far' and mode not in ['total','same','coupling']:
                        continue
                    for kind,coef in m.EFFECT.items():
                        if (window!='near_minus_far' or name!='local') and kind not in (
                              'zero','moved','extra'):
                            continue
                        score=dx[mode]@coef
                        yield 'effects',dict(**meta,projection=mode,effect=kind,
                                  **s.inference(y@coef,score))


def primary(b,val,u):
    point,score=[m.primary(y) for y in [val,u]]
    for width,offset in s.a.GEO:
        delta=group_sum(score,s.a.merge_blocks(b,width,offset))
        lines=[]
        for j,(key,proj,eff) in enumerate(m.TESTS):
            lines.append(dict(field=key,projection=proj,effect=eff,width=width,
              offset=offset,groups=len(delta),**s.inference(point[j],delta[:,j])))
        for row,adj in zip(lines,holm(np.array([r['p'] for r in lines]))):
            yield dict(**row,holm=adj)


def prior(z,area):
    b,raw=m.select(z,area,old=True)
    val,u=m.estimate(m.parts(raw))
    err,se=0.,0.
    ref=pd.read_csv(s.OUT/'coverage_alignment.csv')
    cols=dict(main='main',compose='compose',strict='strict',change='change',
              mix='mix_compose',local='local_compose')
    names={f:(f,0) for f in ['matched','other']+v.COUNT}
    if area=='west':
        names.update(xmatch=('xmatch',0),xother=('xother',0))
    names.update({near:(f,1) for f,near in ex.CHECK.items() if f in names})
    ref=ref[(ref.area==area)&ref.field.isin(names)&ref.design.isin(cols.values())]
    if len(ref)!=len(names)*len(cols)*3:
        raise ArithmeticError('previous cells')
    for row in ref.itertuples():
        field,j=names[row.field]
        idx=(0,list(cols.values()).index(row.design),m.WIN.index(row.window),m.column(field)+j)
        err=max(err,abs(val[idx]-row.value))
        se=max(se,abs(s.scale(u[(slice(None),)+idx])-row.se))
    if max(err,se)>1.e-10:
        raise ArithmeticError(('Z38 contrast',err,se))
    return dict(previous_groups=len(b),checked=len(ref),old_val=err,old_se=se)


def derivatives(b,raw,y,u,area):
    data=m.parts(raw)
    w=np.random.default_rng(798513).uniform(-1.,1.,(12,len(b)))
    step=1.e-4
    diff=[m.fits(data,1.+k*step*w) for k in (1.,-1.,.5,-.5)]
    numeric=(8.*(diff[2]-diff[3])-diff[0]+diff[1])/(6.*step)
    model=np.einsum('ag,gudwf->audwf',w,u)
    np.testing.assert_allclose(numeric,model,atol=5.e-9)
    primary=abs(m.primary(numeric)-m.primary(model)).max()
    np.testing.assert_allclose(m.fits(data,np.ones((1,len(b))))[0],y,atol=1.e-12)
    return dict(area=area,groups=len(b),size=len(w),step=step,maximum=abs(numeric-model).max(),
                catalog=abs(numeric[...,:m.COUNT_START]-model[...,:m.COUNT_START]).max(),
                primary=primary)


def finish(out):
    for name,rows in out.items():
        write_csv(s.OUT/('translation_'+name+'.csv'),pd.DataFrame(rows))


def run():
    z,err=ex.collect(read_only=True)
    out={k:[] for k in FILES}
    out['audit'].extend(audit(z,err))
    for area in t.CAPS:
        b,raw=m.select(z,area)
        print(area,len(b),'anchors',raw['n'][:,0,:,0].sum(axis=0))
        out['support'].extend(inventory(area,b,raw))
        y,u=m.estimate(m.parts(raw))
        old=prior(z,area)
        out['derivative'].append(dict(**old,**derivatives(b,raw,y,u,area)))
        if area=='full':
            out['primary'].extend(primary(b,y,u))
        for k,v0 in entries(area,y,u):
            out[k].append(v0)
    print(pd.DataFrame(out['primary']).head(8).to_string(index=False))
    finish(out)


if __name__=='__main__':
    run()
