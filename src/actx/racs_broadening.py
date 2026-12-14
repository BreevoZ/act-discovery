"""Z90. Same-field characteristic functions of the extra radio scatter."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import t
from . import racs_dispersion_sample as b

MODES=np.arange(2.,25.,2.)
L,H=3,7
MIN=.10
CASES=['main','fine','within','faint','bright','compact','precise','S','M','interior','strict']


def write(key,rows):
    b.write('shape_'+key,rows)


def average(p,x):
    return np.column_stack([b.per_cell(p,y) for y in x.T])


def phases(z,within=False):
    d=b.difference(z.ec,z.w.lr.values)[:,None]*MODES
    a=b.difference(z.cc,z.w.lr.values)[:,None]*MODES
    values=dict(real=average(z.ec,np.cos(d)),imag=average(z.ec,np.sin(d)),
                base=average(z.cc,np.cos(a)))
    if within:
        p=b.layout(z.members,'ee')
        h=b.difference(p,z.w.lr.values)[:,None]*MODES
        values['event']=average(p,np.cos(h))
    return values


def fold(values,mass,group=None):
    if group is not None:
        ids=np.unique(group)
        stats={k:b.jackknife(mass,x,group) for k,x in values.items()}
        return {k:np.vstack([st[0],st[2]]) for k,st in stats.items()},ids
    return {k:np.average(x,axis=0,weights=mass)[None,:] for k,x in values.items()}


def diagnostics(w):
    c=w['base']
    valid=c>MIN
    safe=np.where(valid,c,np.nan)
    a=w['real']/safe
    h=w['imag']/safe
    r=np.hypot(a,h)
    curves=dict(**w,ratio=r,cosine=a,sine=h,phase=np.arctan2(h,a))
    stats=dict(curvature=r[:,H]-r[:,L]**4,real_curve=a[:,H]-a[:,L]**4,
       r8=r[:,L],r16=r[:,H],phase8=curves['phase'][:,L],phase16=curves['phase'][:,H])
    if 'event' in w:
        curves['closure']=w['event']-safe*r*r
        stats.update(closure8=curves['closure'][:,L],closure16=curves['closure'][:,H])
    return curves,stats


def gaussian(r8):
    if not (0.<r8<1.):
        raise ValueError('Gaussian boundary')
    return np.sqrt(-2.*np.log(r8))/8.


def mixture(r8,r16):
    """Find the nonzero component and mass from two moments of exp(-32*s^2)."""
    if not (0.<r8<1. and r8**4<r16<r8):
        raise ValueError('mixture boundary')
    value=(1.-r16)/(1.-r8)
    a=brentq(lambda x: 1.+x+x*x+x**3-value,0.,1.,xtol=1.e-14)
    p=(1.-r8)/(1.-a)
    if not (0.<a<1. and 0.<p<1.):
        raise ValueError('mixture root')
    return p,gaussian(a)


def model(p,s,frequencies=MODES):
    return 1.-p+p*np.exp(-.5*(frequencies*s)**2)


def curve_table(rows,meta,curves):
    r=curves['ratio'][0]
    h=np.full_like(MODES,np.nan)
    g=h.copy()
    if 0.<r[L]<1.:
        h[:]=model(1.,gaussian(r[L]))
    try:
        g[:]=model(*mixture(r[L],r[H]))
    except ValueError:
        pass
    for j,k in enumerate(MODES):
        rows.append(dict(**meta,mode=int(k),**{l:v[0,j] for l,v in curves.items()},
                     gaussian=h[j],mixture=g[j]))


def intervals(samples):
    k=len(samples)-1
    if k<3 or not np.isfinite(samples).all():
        return dict(valid=0)
    val=samples[0]
    y=samples[1:]
    se=y.std()*np.sqrt(k-1.)
    bias=(k-1)*(y.mean()-val)
    crit=t.isf(.0125,k-1)
    return dict(valid=1,value=val,se=se,bias=bias,corrected=val-bias,
                low=val-crit*se,high=val+crit*se,min_delete=y.min(),max_delete=y.max())


def estimate(out,z,meta):
    v=phases(z,meta['case']=='within')
    g=fold(v,z.mass)
    curves,terms=diagnostics(g)
    curve_table(out['curve'],meta,curves)
    values=[]
    for block,width,offset,group in b.blocks(z):
        w,ids=fold(v,z.mass,group)
        a,h=diagnostics(w)
        k=len(ids)
        row=dict(**meta,block=block,width=width,offset=offset,regions=k,
                 base_min=w['base'][:,[L,H]].min())
        for name,y in h.items():
            rec=dict(**row,term=name,**intervals(y))
            values.append(rec)
            if meta['case']=='main' or name=='curvature':
                out['grid'].append(rec)
        if meta['case']=='main':
            for j,t0 in enumerate(MODES):
                out['response'].append(dict(**row,mode=int(t0),min_control=w['base'][:,j].min(),
                             **intervals(a['ratio'][:,j])))
            for j,k0 in enumerate(ids,1):
                out['delete'].append(dict(**row,region=k0,curvature=h['curvature'][j],
                    r8=h['r8'][j],r16=h['r16'][j]))
    for name,x in terms.items():
        selected=[r for r in values if r['term']==name]
        valid=[r for r in selected if r['valid']]
        result=dict(**meta,term=name,n=z.mass.sum(),value=x[0],grids=len(valid),
             primary=int(meta['case']=='main' and name=='curvature' and meta['target']!='spt'),
             base_min=min(r['base_min'] for r in selected),minimum=min(r['regions'] for r in selected))
        if len(valid)==len(selected):
            result.update(se=valid[0]['se'],max_se=max(r['se'] for r in valid),
                    low=min(r['low'] for r in valid),high=max(r['high'] for r in valid),
                    min_delete=min(r['min_delete'] for r in valid),max_delete=max(r['max_delete'] for r in valid),
                    min_corrected=min(r['corrected'] for r in valid),max_corrected=max(r['corrected'] for r in valid))
        out['main'].append(result)


def run():
    w=b.collect()
    out={k:[] for k in ['curve','main','grid','response','delete']}
    for z,meta in b.datasets(w):
        estimate(out,z,meta)
    for k,rows in out.items():
        write(k,rows)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
