"""Z101. Transport the Z99c contrast to mid-band spectra and two southern instruments."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_mid_sample as d

s,c=d.s,d.cells
CASES=['main','fine','coarse','shift','location','shape','change','first','second',
       'bright','faint','mid_compact','tight','near','far','no_gap','S','M','all_codes']
PAIRED=['matched','nvss','matched_first','nvss_first']
TERMS=['site','site_on','site_off','match20','match60']
BANDS=['all','steep','flat','flat_minus_steep']


def comparison(a,case):
    keep=d.eligible(a,case).copy()
    if case in PAIRED:
        keep&=a.n10.values
    if case=='prior':
        keep=a.n10.values.copy()
    if case in ['bright','faint']:
        keep&=(a.F.values>=40.) if case=='bright' else (a.F.values<40.)
    if case in ['S','M']:
        keep&=a.code.values==d.u.b.GROUPS.index(case)
    v=a[keep]
    f=v.F.values
    alpha=v.Am.values
    if case in ['first','matched_first']:
        f=v.flux.values
        alpha=v.Am1.values
    if case=='second':
        f=v.p_flux.values
        alpha=v.Am2.values
    if case in ['nvss','prior']:
        alpha=v.A.values
    if case=='nvss_first':
        f=v.flux.values
        alpha=np.log(v.n_flux.values/f)/d.b.NORTH
    if not np.isfinite(alpha).all():
        raise ValueError('nonfinite index')
    cells=c.labels(v.assign(code=0) if case=='all_codes' else v,f,alpha,case)
    return v,f,alpha,cells


def weights(z,alpha,cells):
    """All three normalized contrasts. Use a common index for paired sky deletions."""
    result=[]
    groups=[]
    for use in [np.ones(len(z),bool),alpha<-.5,alpha>=-.5]:
        w=np.zeros(len(z))
        w[use],mass,n=c.coarsened(cells[use],z[use])
        result.append(w)
        groups.append((mass,n,use))
    mat=np.array([*result,result[2]-result[1]])
    return mat,groups


def core(out,a,area,case):
    v,f,alpha,cells=comparison(a,case)
    z=v.resolved.values
    y=v[TERMS].values*100.
    extra=(['spt_dust','spt_pure','spt_numeric','spt_all','spt_high'] if area=='spt'
              else ['act_reject','act_remaining','act_inpaint'])
    if case=='main':
        y=np.column_stack([y,v[extra].values*100.])
    meta=dict(area=area,case=case,n=len(v))
    mat,diag=weights(z,alpha,cells)
    value=mat@y
    for j,(mass,groups,sel) in enumerate(diag):
        for flag in [0,1]:
            ok=sel&(z==flag)
            q=mat[j,ok]*(2*flag-1.)
            np.testing.assert_allclose(q.sum(),1.,atol=1.e-10)
            if q.min()<0.:
                raise ArithmeticError('negative weight')
            h=v[ok]
            estimates=q@y[ok]
            out['support'].append(dict(**meta,band=BANDS[j],flag=flag,eligible=ok.sum(),
                 count=(q>0.).sum(),effective=1./(q@q),mass=mass,cells=groups,
                 hits=h.site_on.sum(),offset=h.site_off.sum(),rate=y[ok,0].mean(),value=estimates[0],
                 on=estimates[1],off=estimates[2],index=q@alpha[ok],logf=q@np.log(f[ok]),
                 first_shape=q@h.wide.values,second_shape=q@h.p_wide.values,
                 mid_shape=q@h.mid_wide.values,diff=q@abs(h.D.values),sep=q@h.mid_sep.values))
    if not np.isclose(value[0,0],np.average(value[1:3,0],weights=[g[0] for g in diag[1:]])):
        raise ArithmeticError('mass decomposition')
    cache={}
    runs=[]
    for width,phase in s.GRID:
        region=s.s.region(v.ra.values,width,phase)
        ids=np.unique(region)
        vals=[value]
        for reg in ids:
            keep=region!=reg
            sig=keep.tobytes()
            if sig not in cache:
                w,_=weights(z[keep],alpha[keep],cells[keep])
                cache[sig]=w@y[keep]
            vals.append(cache[sig])
        tab=np.stack(vals)
        np.testing.assert_allclose(tab[:,:,0],tab[:,:,1]-tab[:,:,2],atol=1.e-9)
        runs.append((width,phase,ids,tab))
    print(area,case,len(v),value[:,0],flush=True)
    return v.r1.values.copy(),runs,TERMS+(extra if case=='main' else [])


def diff(trial,ref):
    a,runs,cols=trial
    b,other,names=ref
    np.testing.assert_array_equal(a,b)
    if cols!=names:
        raise ValueError('different outcomes')
    results=[]
    for (w,p,ids,z),(u,v,j,x) in zip(runs,other,strict=True):
        if w!=u or p!=v:
            raise ValueError('different partition')
        np.testing.assert_array_equal(ids,j)
        results.append((w,p,ids,z-x))
    return a,results,cols


def summarize(out,area,case,results):
    index,runs,terms=results
    rows=[]
    for w,p,ids,v in runs:
        crit=t.isf(.0125,len(ids)-1)
        se=v[1:].std(axis=0)*np.sqrt(len(ids)-1)
        for j,band in enumerate(BANDS):
            for i,term in enumerate(terms):
                mark=(case=='main' and band=='flat_minus_steep' and term=='site' and area in ['south','spt'])
                meta=dict(area=area,case=case,band=band,term=term,n=len(index),primary=int(mark))
                value=v[0,j,i]
                sigma=se[j,i]
                rows.append(dict(**meta,width=w,phase=p,regions=len(ids),value=value,se=sigma,
                  low=value-crit*sigma,high=value+crit*sigma,min_delete=v[1:,j,i].min(),
                  max_delete=v[1:,j,i].max()))
                if (case in ['main','matched','nvss','change_index'] and term=='site'):
                    out['delete'].extend(dict(**meta,width=w,phase=p,region=reg,value=t0)
                                      for reg,t0 in zip(ids,v[1:,j,i],strict=True))
    out['grid'].extend(q for q in rows if (case=='main' or q['term']=='site'))
    for (band,term),q in pd.DataFrame(rows).groupby(['band','term'],sort=False):
        h=q.iloc[0]
        out['main'].append(dict(area=area,case=case,band=band,term=term,n=len(index),
             primary=h.primary,minimum=q.regions.min(),value=h.value,se=h.se,max_se=q.se.max(),
             low=q.low.min(),high=q.high.max(),min_delete=q.min_delete.min(),max_delete=q.max_delete.max()))


def run():
    w,audit=d.collect()
    out={k:[] for k in ['main','grid','support','delete']}
    for area in d.AREAS:
        a=d.area_table(w,area)
        pairs={}
        for case in CASES+(PAIRED+['prior'] if area=='north' else []):
            trial=core(out,a,area,case)
            summarize(out,area,case,trial)
            if case in PAIRED:
                pairs[case]=trial
        if area=='north':
            for name,suffix in [('change_index',''),('change_first','_first')]:
                summarize(out,area,name,diff(pairs['matched'+suffix],pairs['nvss'+suffix]))
    tab=pd.DataFrame(out['main'])
    prior=tab.query('area=="north" and case=="prior" and term=="site"')
    np.testing.assert_allclose(prior.set_index('band').loc[BANDS,'value'].values,
                    [2.66828525,.87460215,17.30953610,16.43493395],atol=1.e-7)
    if tab.primary.sum()!=2:
        raise ValueError('wrong primary family')
    for name,records in out.items():
        d.write('replication_'+name,records)
    print(tab.query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
