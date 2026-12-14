"""Z104. Conditional 20 GHz incidence, missing-data bounds and microwave event accounting."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_at20_sample as m,racs_mid_odds as o

r,d,c=o.r,o.d,o.c
PRIMARY=['at20','compact']
CASES=['main','fine','coarse','shift','location','shape','change','first','second',
       'beam','noise','instrument','bright','faint','mid_compact','S','M','south_radio','north_radio']
OUTCOMES=['at20','compact','diffuse','unknown','absent','lower','upper','minimum',
          'fraction','any_compact','radius5','radius20','high5','high20','nocrowd10',
          'shift_average','quality','clean','no_negative','no_e','f50','f100',
          'upper_flat','upper_steep','upper_absent']
OUTCOMES+=[k+'_compact' for k in OUTCOMES[-9:]]


def sample(w,area,case):
    v=w if area=='radio' else d.area_table(w,area)
    if case=='north_radio':
        v=v[v.dec>=-40.]
    if case=='south_radio':
        v=v[v.dec< -40.]
    v,f,index,code=r.comparison(v,case)
    if case in ['beam','noise','instrument']:
        axes=[np.floor((v.p_beam1.values-13.)/1.),np.floor((v.p_beam2.values-12.)/1.)]
        noise=[np.floor(np.log(v.p_noise.values/.25)/.2)]
        extra={'beam':axes,'noise':noise,'instrument':axes+noise}[case]
        code=np.unique(np.column_stack([code,*extra]),axis=0,return_inverse=True)[1]
    if not v.r1.is_unique or (case=='main' and area=='radio' and len(v)!=len(w)):
        raise ValueError('radio selection')
    return v,f,index,code


def microwave(h):
    """Account for central events, displaced events, and the residual in each disjoint class."""
    on=h.site_on.values
    off=h.site_off.values
    fields={k:h[k].to_numpy(dtype=float) for k in PRIMARY}
    fields.update(central=on,offset=off,excess=on-off)
    for key in ['at20',*m.CLASS,'minimum','lower','upper','f50','f100']:
        q=h[key].values.astype(float)
        for name,data in [('central',on),('excess',on-off),('miss',1.-on)]:
            fields[name+'_'+key]=data*q
    for name in ['central','excess']:
        np.testing.assert_allclose(sum(fields[name+'_'+k] for k in m.CLASS),fields[name],atol=1.e-12)
    np.testing.assert_allclose(fields['central_compact']+fields['miss_compact'],fields['compact'])
    return pd.DataFrame(fields)


def compute(code,z,index,y,odds=False):
    wt,_=r.weights(z,index,code)
    values=100.*(wt@y)
    if not odds:
        return values
    parts=[values]
    for col in [0,1]:
        result,keys,_=o.one(code,z,y[:,col],index>=-.5)
        np.testing.assert_allclose(result[:,keys.index('observed')],values[:,col],atol=1.e-8)
        parts.append(result[:,[keys.index(k) for k in ['log_or','mantel','common','residual']]])
    return np.column_stack(parts)


def support(out,meta,v,f,index,code,y,terms):
    z=v.resolved.values
    mat,details=r.weights(z,index,code)
    x=np.column_stack([np.log(f),index,v.wide,v.p_wide,v.mid_wide,v.p_beam1,v.p_beam2,
                       v.p_noise,np.abs(v.D),v.dec,v.code])
    factors=['logf','index','wide','low2','mid','major','minor','noise','change','dec','code']
    for j,(mass,cells,use) in enumerate(details):
        if abs(np.bincount(code,mat[j])).max()>1.e-9:
            raise ValueError('imbalanced cells')
        for flag in [0,1]:
            ok=use&(z==flag)
            w=mat[j,ok]*(2*flag-1)
            if w.min()<0. or abs(w.sum()-1.)>1.e-9:
                raise ValueError('imbalanced groups')
            row=dict(**meta,band=r.BANDS[j],flag=flag,eligible=ok.sum(),retained=(w>0.).sum(),
                     effective=1./(w@w),mass=mass,cells=cells,max_weight=w.max())
            out['support'].append(dict(**row,**dict(zip(factors,w@x[ok],strict=True))))
            if meta['case']=='main':
                for k,(key,rate) in enumerate(zip(terms,w@y[ok],strict=True)):
                    out['rates'].append(dict(**row,term=key,raw=y[ok,k].sum(),value=100.*rate))


def summarize(out,meta,runs,names):
    record=meta['case']=='main'
    vals=runs[0][3][0]
    grids=[]
    for width,phase,ids,arr in runs:
        if len(ids)<3 or not np.isfinite(arr).all():
            raise ArithmeticError('region support')
        se=arr[1:].std(axis=0)*np.sqrt(len(ids)-1)
        critical=t.isf(.0125,len(ids)-1)
        grids.append(np.stack([se,vals-critical*se,vals+critical*se,
                               arr[1:].min(axis=0),arr[1:].max(axis=0)]))
    all_grids=np.stack(grids)
    min_count=min(len(h[2]) for h in runs)
    for j,band in enumerate(r.BANDS):
        for k,term in enumerate(names):
            identity=dict(**meta,band=band,term=term)
            primary=int(record and band=='flat' and meta['area']=='radio' and term in PRIMARY)
            block=all_grids[:,:,j,k]
            row=dict(**identity,primary=primary,minimum=min_count,value=vals[j,k],
                     se=block[0,0],max_se=block[:,0].max(),low=block[:,1].min(),
                     high=block[:,2].max(),min_delete=block[:,3].min(),max_delete=block[:,4].max())
            if term.startswith(('log_or_','mantel_')):
                row.update(ratio=np.exp(row['value']),lower=np.exp(row['low']),upper=np.exp(row['high']))
            out['main'].append(row)
            if not record:
                continue
            for (width,phase,ids,arr),stats in zip(runs,block,strict=True):
                lab=dict(**identity,width=width,phase=phase)
                out['grid'].append(dict(**lab,regions=len(ids),value=vals[j,k],se=stats[0],
                         low=stats[1],high=stats[2],min_delete=stats[3],max_delete=stats[4]))
                if primary or (band=='flat' and term in ['central','central_compact','central_absent']):
                    out['delete'].extend(dict(**lab,reg=reg,value=v) for reg,v in
                                        zip(ids,arr[1:,j,k],strict=True))

def analyze(w,area,case):
    out={k:[] for k in ['main','grid','delete','support','rates']}
    v,f,index,code=sample(w,area,case)
    meta=dict(area=area,case=case,n=len(v))
    z=v.resolved.values
    if area=='radio':
        tab=v[OUTCOMES if case=='main' else [*PRIMARY,'lower','upper','minimum','f50','f100']]
    else:
        tab=microwave(v)
    terms=list(tab)
    y=tab.to_numpy(dtype=float)
    if not np.isfinite(y).all() or terms[:2]!=PRIMARY:
        raise ValueError('outcomes')
    support(out,meta,v,f,index,code,y,terms)
    odds=case=='main' and area=='radio'
    if odds:
        terms.extend(k+'_'+label for label in PRIMARY for k in ['log_or','mantel','common','residual'])
    point=compute(code,z,index,y,odds)
    runs=o.spatial(v.ra.values,point,lambda k:compute(code[k],z[k],index[k],y[k],odds))
    for _,_,_,vals in runs:
        if area=='radio':
            low,high,cpt=[vals[:,:3,terms.index(k)] for k in ['lower','upper','compact']]
            if np.any(low>cpt+1.e-9) or np.any(high<cpt-1.e-9):
                raise ArithmeticError('missing bounds')
        else:
            for name in ['central','excess']:
                np.testing.assert_allclose(sum(vals[:,:,terms.index(name+'_'+k)] for k in m.CLASS),
                                           vals[:,:,terms.index(name)],atol=1.e-8)
    summarize(out,meta,runs,terms)
    return out


def run():
    w,_=m.collect()
    jobs=[('radio',case) for case in CASES]+[(area,'main') for area in d.AREAS]
    with ThreadPoolExecutor(max_workers=3) as pool:
        results=list(pool.map(lambda arg:analyze(w,*arg),jobs))
    for name in results[0]:
        rows=[row for h in results for row in h[name]]
        m.write(name,rows)
        if name=='main':
            print(pd.DataFrame(rows).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
