"""Z38. Geographic inference on mask fields and within-composition changes."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import coverage_model as v,pair_field_checks as old
from .inference import group_sum,holm
from .compact import write_csv
from .ratios import fieller

e,g,p,ms,a=v.e,v.g,v.p,old.ms,old.a
X=['xmatch','xother','x_near','x_other_near','x_clear','x_other_clear','x_partial']
OUT=p.c.OUT
LOCAL='local_compose'
TESTS=[('full','parent','S'),('full','share_S','matched')]+[
    ('full',LOCAL,key) for key in ['y4','cib4','matched','other','act_near']]+[
    ('west',LOCAL,'xmatch')]
SUMMARY=['main','strict','change','compose',LOCAL,'mix_compose','parent','share_S']
FOCUS=['y4','cib4','matched','other','act_near','act_clear','S','union','T','excess12']
RATIOS=[('loss','main','change'),('S_of_change','change','share_S'),
        ('composition','change','mix_compose')]
FILES=['support','audit','derivative','alignment','components','primary','ratios']


def inventory(area,block,z):
    for k,design in enumerate(v.DESIGNS):
        for j,tag in enumerate(e.grid.LISTS+['R']):
            sel=slice(1,3) if tag=='R' else j
            n=int(z['n'][:,k,sel].sum())
            w=z['norm'][:,k,sel].sum()
            d=z['norm2'][:,k,sel].sum()
            yield dict(area=area,design=design,list=tag,groups=len(block),n=n,
                weight=w/(2 if tag=='R' else 1),effective=w*w/d,
                z=z['z'][:,k,sel].sum()/w,deep=z['deep'][:,k,sel].sum()/w,
                fraction=w/z['norm'][:,0,sel].sum())


def diagnostics(z,errors):
    b=z['block'][z['audit'][:,1]>0.]
    audit=z['audit'].reshape(len(b),e.BATCH,4)
    flags=z['ties'].reshape(len(b),e.BATCH,7)
    for j,k in enumerate(b):
        yield dict(first=k,checks=audit[j,:,1].sum(),union=audit[j,:,0].max(),
            disk=audit[j,:,2].max(),catalog=audit[j,:,3].max(),ties=flags[j].sum(),
            survey_optical=errors[:,0].max(),survey_sky=errors[:,1].max(),
            survey_product=errors[:,2].max())


def valid(area,design,field):
    if design=='parent' and field in e.cell.FIELDS:
        return False
    return area=='west' or field not in X


def scale(score):
    return np.sqrt(np.sum(score**2,axis=0)*len(score)/(len(score)-1.))


def inference(val,u):
    se=scale(u)
    ok=se>1.e-14
    t=val/se if ok else np.nan
    pval=2.*student.sf(abs(t),len(u)-1) if ok else 1.
    return dict(value=val,se=se,t=t,p=pval,peak=max(abs(u))/se if ok else np.nan)


def fitted(z):
    data={}
    for mode in v.PARTS:
        full=v.parts(z,mode)
        val,u=v.estimate(full)
        data[mode]=(v.contrast(val),v.contrast(u))
    for k in [0,1]:
        np.testing.assert_allclose(data['real'][k]-data['random'][k],data['net'][k],
                                   atol=1.e-11)
        np.testing.assert_allclose(np.take(data['net'][k],0,axis=-3),
                      np.take(data['original'][k],0,axis=-3),atol=1.e-12)
    return data


def derivative(z,area,est):
    for mode in v.PARTS:
        full=v.parts(z,mode)
        b,u=est[mode]
        n=len(u)
        w=np.random.default_rng(571073).uniform(-1.,1.,size=(8,n))
        ref=np.einsum('bg,gdwf->bdwf',w,u)
        h=1.e-4
        moved=[v.contrast(v.fits(full,1.+k*h*w)) for k in [1.,-1.,.5,-.5]]
        test=(8.*(moved[2]-moved[3])-moved[0]+moved[1])/(6.*h)
        np.testing.assert_allclose(test,ref,atol=5.e-9)
        yield dict(area=area,mode=mode,groups=n,step=h,draws=len(w),
            response=abs(test[...,:-3]-ref[...,:-3]).max(),count=abs(test[...,-3:]-ref[...,-3:]).max())


def alignment(area,est):
    val,u=est['net']
    se=scale(u)
    ok=se>1.e-14
    t=np.divide(val,se,out=np.full_like(val,np.nan),where=ok)
    pval=np.where(ok,2.*student.sf(abs(t),len(u)-1),1.)
    for idx in np.ndindex(val.shape):
        d,w,f=idx
        label,window,key=v.NAMES[d],v.WINDOWS[w],v.FIELDS[f]
        if not valid(area,label,key):
            continue
        row=dict(area=area,design=label,window=window,field=key)
        yield 'alignment',dict(**row,value=val[idx],se=se[idx],t=t[idx],p=pval[idx])
        if label in SUMMARY and (key in FOCUS or (area=='west' and key in X)):
            for mode in v.PARTS[1:]:
                point,score=est[mode]
                yield 'components',dict(**row,mode=mode,value=point[idx],
                                  se=scale(score[(slice(None),)+idx]))


def pick(data,design,field,window='near_minus_far'):
    return data[...,v.NAMES.index(design),v.WINDOWS.index(window),v.FIELDS.index(field)][()]


def grouped(rows):
    for width,offset in a.GEO:
        tests=[]
        for area,design,field in TESTS:
            b,(val,u)=rows[area]
            score=group_sum(pick(u,design,field),a.merge_blocks(b,width,offset))
            tests.append(dict(area=area,design=design,field=field,
                 width=width,offset=offset,groups=len(score),
                 **inference(pick(val,design,field),score)))
        for line,h in zip(tests,holm(np.array([row['p'] for row in tests]))):
            yield dict(**line,holm=h)


def ratios(area,est):
    val,u=est
    extras=['xmatch','x_near','x_clear'] if area=='west' else []
    def make(label,field,numer,denom,sign=1.):
        n=sign*pick(val,*numer)
        d=pick(val,*denom)
        z=np.column_stack([sign*pick(u,*numer),pick(u,*denom)])
        cov=z.T@z*len(u)/(len(u)-1.)
        kind,left,right=fieller(n,d,cov,len(u))
        return dict(area=area,ratio=label,field=field,numerator=n,
            num_se=np.sqrt(cov[0,0]),denominator=d,den_se=np.sqrt(cov[1,1]),
            value=n/d if d!=0 else np.nan,interval=kind,left=left,right=right)
    for key in ['matched','act_near','act_clear','y4','cib4','excess12']+extras:
        for label,den,num in RATIOS:
            yield make(label,key,(num,key),(den,key),-1. if label=='loss' else 1.)
    for key,tag in [('matched','act_near'),('xmatch','x_near')]:
        if valid(area,'main',key):
            for design in ['main','strict','change',LOCAL]:
                yield make('near_'+design,key,(design,tag),(design,key))


def compare(est):
    table=pd.read_csv(OUT/'pair_field_sensitivity.csv')
    subset=table[table.case.isin(['strict','strict_minus_main'])&table['filter'].eq('broad')
             &table.width.eq(6)&table.test.eq('trace')]
    np.testing.assert_equal(len(subset),2*len(p.FIELDS)*3)
    peak=np.zeros(2)
    for row in subset.itertuples():
        field='union' if row.field=='usable' else row.field
        sign=-1. if row.field=='usable' else 1.
        design='change' if row.case=='strict_minus_main' else 'strict'
        value,score=[pick(y,design,field,row.window) for y in est['net']]
        now=np.array([sign*value,scale(score)])
        before=np.array([row.value,row.se])
        np.testing.assert_allclose(now,before,rtol=2.e-10,atol=2.e-12)
        peak=np.maximum(peak,abs(now-before))
    print('Z31 aggregate audit',len(subset),peak)


def finish(tables):
    for label,rows in tables.items():
        write_csv(OUT/('coverage_'+label+'.csv'),pd.DataFrame(rows))


def run():
    z,err=e.collect(read_only=True)
    tables={key:[] for key in FILES}
    tables['audit'].extend(diagnostics(z,err))
    net={}
    for area in e.AREAS:
        b,raw=v.select(z,area)
        if area=='full':
            np.testing.assert_equal(len(b),188)
        tables['support'].extend(inventory(area,b,raw))
        est=fitted(raw)
        if area=='full':
            compare(est)
        tables['derivative'].extend(derivative(raw,area,est))
        net[area]=b,est['net']
        for key,line in alignment(area,est):
            tables[key].append(line)
        tables['ratios'].extend(ratios(area,est['net']))
    tables['primary'].extend(grouped(net))
    print(pd.DataFrame(tables['primary']).head(len(TESTS)).to_string(index=False))
    finish(tables)


if __name__=='__main__':
    run()
