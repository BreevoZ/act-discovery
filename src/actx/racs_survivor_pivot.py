"""Z95. Change the brightness coordinate while holding radio sources and ACT maps fixed."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_survivor_spectrum as m

b=m.b
FREQ=b.b.NORTH
OLD=b.b.LEGACY
PIVOTS=['low','high','middle','askap','linear_low','linear_high','linear_change']
CASES=['main','common','first','second','clear6','clear10','ref24','trim','small','no_cluster',
       'strict','bright','faint','flat','steep','galactic_n','galactic_s','west','east',
       'orientation','field','quiet','no_bins','margin','compact','no_shape']
SAMPLES=['north','both','legacy','extension']


def radios(w):
    v=b.u.b.matched()
    i=w['index'].values
    ra=v['p_ra'][i]
    dec=v['p_dec'][i]
    off=b.u.o.geo.vector(w.ra.values,w.dec.values,ra,dec)*60.
    np.testing.assert_allclose(abs(off),w.sep.values,atol=1.e-8)
    w['west_offset']=off.real
    w['north_offset']=off.imag
    pa=np.deg2rad(v['pa'][i])
    w['ell_cos']=np.cos(2.*pa)
    w['ell_sin']=np.sin(2.*pa)
    return w


def spectrum(w,tag,case):
    if tag=='legacy':
        low=w.s_flux.values
        scale=OLD
    else:
        low=w['flux' if case=='first' else 'p_flux' if case=='second' else 'F'].values
        scale=FREQ
    high=w.n_flux.values
    return low,high,np.log(high/low)/scale,scale


def keep_rows(a,tag,case):
    ok=a.n10.values.copy()
    if tag in ['both','legacy']:
        ok&=a.s10.values
    if tag=='extension':
        ok&=a.dec.values>=-30.
    if case=='common':
        lo,hi=a['s_flux' if tag=='legacy' else 'F'].values,a.n_flux.values
        ok&=(lo>=20.)&(hi>=20.)&(lo<300.)&(hi<300.)
    if case in ['flat','steep','margin']:
        color=a['B' if tag=='legacy' else 'A'].values
        ok&=(abs(color+.5)>.15) if case=='margin' else (color>=-.5 if case=='flat' else color<-.5)
    if case in ['small','quiet']:
        ok&=abs(a.D.values)<(.20 if case=='small' else .05)
    if case in ['galactic_n','galactic_s']:
        ok&=a.lat.values>0 if case=='galactic_n' else a.lat.values<0
    if case in ['east','west']:
        ok&=a.ra.values<180. if case=='east' else a.ra.values>=180.
    return ok


def sample(w,z,tag,case):
    if tag not in SAMPLES or case not in CASES:
        raise ValueError('setting')
    x=case if case in b.CASES and case!='field' else 'main'
    a,v,_,_=b.prepare(w,z,'north',x)
    ok=keep_rows(a,tag,case)
    a=a[ok]
    y=v[ok]
    labels=[(k,r,'pair') for k in b.MAPS for r in b.RADII]+[('y4',2.1,k) for k in ['on','ref']]
    values=np.c_[y[:,2].reshape(len(a),12),y[:,0,0,1],y[:,1,0,1]]
    return a,values,labels


def categories(a,brightness,case):
    e=b.cells.EDGES
    # Keep explicit overflow intervals on either side of the native ASKAP range.
    c=np.searchsorted(e,brightness,side='right')
    cell=b.s.s.region(a.ra.values)*10+np.floor((a.dec.values+55.)/5.).astype(int)
    if case=='field':
        cell=a.p_field.values
    if case=='no_bins':
        c=np.zeros_like(c)
    return (cell*2+a.code.values)*(len(e)+1)+c


def designs(a,tag,case):
    low,high,alpha,ratio=spectrum(a,tag,case)
    u=np.clip(a.D.values,-b.CAP,b.CAP)/.1
    cols=[alpha,abs(u),u]
    if case!='no_shape':
        cols.extend(a[k].values for k in ['wide','p_wide','sep','noise','p_noise','p_radius','n_compact'])
        if tag=='legacy':
            cols.append(a.s_compact.values)
    if case=='orientation':
        cols.extend(a[k].values for k in ['west_offset','north_offset','ell_cos','ell_sin'])
    fixed=np.column_stack(cols)
    axes=dict(low=low,high=high,middle=np.sqrt(low*high),askap=a.F.values)
    result={}
    for key,f in axes.items():
        if key=='askap' and tag!='legacy' and case not in ['first','second']:
            continue
        g=np.log(f/80.)
        x=np.c_[fixed,g,g*g]
        result[key]=x,categories(a,f,case)
    common=categories(a,low,case)
    for k,f in [('linear_low',low),('linear_high',high)]:
        result[k]=np.c_[fixed,np.log(f/80.)],common
    return result,ratio


def solve(x,y,cell,region,a,tag):
    h=m.moments(x,y,cell,region)
    if tag=='legacy' and x.shape[1]>=12:
        # Last optional indicator follows the NVSS compact flag.
        m.absorb_flag(h,x,cell,region,10)
    if x.shape[1]>=11:
        m.absorb_flag(h,x,cell,region,9)
    coef=h.solve(list(range(x.shape[1])))
    np.testing.assert_allclose(coef[:,0,1],coef[:,0,-2]-coef[:,0,-1],atol=1.e-8)
    return coef[:,0],coef[:,-1]


def evaluate(design,ratio,a,y,region,tag):
    values={}
    for k,(x,cell) in design.items():
        slopes,flux=solve(x,y,cell,region,a,tag)
        values[k]=slopes
        if k=='linear_low':
            values['brightness']=flux
            values['linear_change']=-ratio*flux
    np.testing.assert_allclose(values['linear_low']+values['linear_change'],
                              values['linear_high'],atol=1.e-8,rtol=1.e-8)
    values['change']=values['high']-values['low']
    return values


def selected_cases(tag):
    if tag=='north':
        return CASES
    if tag=='legacy':
        return ['main','common','clear10','no_cluster','small','trim','flat','steep','no_shape']
    return ['main','common','clear10','no_cluster','small','trim']


def influence(a,x,cell,y):
    _,i,n=np.unique(cell,return_inverse=True,return_counts=True)
    centered=x.copy()
    avg=np.zeros((len(n),x.shape[1]))
    np.add.at(avg,i,x)
    centered-=avg[i]/n[i,None]
    u=centered[:,0]
    conf=centered[:,1:]
    weight=u-conf@np.linalg.lstsq(conf,u,rcond=None)[0]
    np.testing.assert_allclose(weight@u,weight@weight,atol=1.e-9)
    share=weight**2/(weight@weight)
    val=(weight@y)/(weight@weight)
    return val,dict(effective=1./(share@share),maximum=share.max(),
         top10=np.sort(share)[-10:].sum(),bright=share[a.F.values>=40.].sum(),
         flatter=share[x[:,0]>=-.5].sum(),positive=(weight>0.).sum())


def estimate(out,w,z,tag,case):
    a,y,labels=sample(w,z,tag,case)
    meta=dict(sample=tag,case=case,n=len(a))
    ra=a.ra.values
    if len(a)<50 or min(len(np.unique(b.s.s.region(ra,*step))) for step in b.s.GRID)<3:
        out['support'].append(dict(**meta,valid=0,reason='few_rows_or_sky_regions'))
        return
    design,ratio=designs(a,tag,case)
    grid=[]
    checks=[]
    for width,offset in b.s.GRID:
        region=b.s.s.region(ra,width,offset)
        k=len(np.unique(region))
        crit=t.isf(.0125,k-1)
        try:
            values=evaluate(design,ratio,a,y,region,tag)
        except ValueError as exc:
            if str(exc)!='rank':
                raise
            out['support'].append(dict(**meta,valid=0,reason='rank',width=width,offset=offset))
            return
        for name,coef in values.items():
            if name in design and (width,offset)==b.s.GRID[0]:
                val,record=influence(a,*design[name],y)
                np.testing.assert_allclose(coef[0],val,atol=1.e-8)
                checks.append(dict(**meta,pivot=name,**record))
            se=coef[1:].std(axis=0)*np.sqrt(k-1.)
            for j,(layer,r,slot) in enumerate(labels):
                if j!=1 and not (case=='main' and name in ['low','high','change','askap']):
                    continue
                rec=dict(**meta,pivot=name,layer=layer,radius=r,slot=slot)
                v=coef[0,j]
                err=se[j]
                grid.append(dict(**rec,width=width,offset=offset,regions=k,value=v,se=err,
                     low=v-crit*err,high=v+crit*err,min_delete=coef[1:,j].min(),max_delete=coef[1:,j].max()))
    out['support'].append(dict(**meta,valid=1,reason='ok'))
    out['influence'].extend(checks)
    out['grid'].extend(row for row in grid if row['layer']=='y4' and row['radius']==2.1 and
                       row['slot']=='pair' and case=='main')
    for keys,x in pd.DataFrame(grid).groupby(['pivot','layer','radius','slot'],sort=False):
        name,layer,r,slot=keys
        row=x.iloc[0]
        out['main'].append(dict(**meta,pivot=name,layer=layer,radius=r,slot=slot,
           value=row.value,se=row.se,max_se=x.se.max(),minimum=x.regions.min(),
           low=x.low.min(),high=x.high.max(),min_delete=x.min_delete.min(),max_delete=x.max_delete.max()))


def run():
    w,z=b.d.collect()
    w=radios(b.enrich(w))
    out={k:[] for k in ['main','grid','support','influence']}
    for tag in SAMPLES:
        for case in selected_cases(tag):
            estimate(out,w,z,tag,case)
        print(tag,'complete',flush=True)
    for k,rows in out.items():
        b.d.write('pivot_'+k,rows)
    print(pd.DataFrame(out['main']).query('case=="main" and pivot in ["low","high"] and '
          'layer=="y4" and radius==2.1 and slot=="pair"').to_string(index=False))


if __name__=='__main__':
    run()
