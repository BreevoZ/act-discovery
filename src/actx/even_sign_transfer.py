"""Z24d. Compare sign calibration on four prior sky displacement designs and Z24."""
import numpy as np
import pandas as pd
from . import even_sign as s,selection_planck as planck,shift_stream as stream
from . import magnitude_shift_data as matched,shell_displaced as displaced,shell_sky as shell
from .compact import write_csv

OUT=s.OUT
FAMILIES=['Z1','Z5','Z18','Z19','Z24']
SEEDS=dict(Z1=982346,Z5=93261,Z18=738457,Z19=246771,Z24=s.off.SEED)
DRAWS=dict(Z1=65536,Z5=65536,Z18=65535,Z19=65535,Z24=65535)
SIZE=dict(Z1=1536,Z5=16,Z18=512,Z19=512,Z24=160)


def align(base,items):
    """Embed varying supports in one common sign basis, in the original test order."""
    names=[]
    y=np.zeros((len(base),len(items)))
    d=np.zeros_like(y)
    if not np.all(np.diff(base)>0):
        raise ValueError('base')
    for j,(key,data) in enumerate(items.items()):
        i,D,Y=data
        k=np.searchsorted(base,i)
        if len(k)!=len(np.unique(k)) or not np.array_equal(base[k],i):
            raise ValueError('alignment')
        names.append(key)
        y[k,j]=Y
        d[k,j]=D
    return base,y,d,names


def original():
    # Run the original signature verification and read only existing per-region results.
    data={}
    for tag in stream.PIVOT:
        tab=stream.sample(tag)
        if not all((stream.REGIONS/f'{tag}_{i}.npz').is_file() for i in np.unique(tab.block)):
            raise ValueError('requires completed Z1 offsets')
        data[tag]=stream.survey(tag)[:3]
    return data


def angular(tag):
    if tag=='Z1':
        data=original()
        ref=pd.read_csv(OUT/'shift_profiles.csv').rename(columns={'survey':'sample','offset_t':'t'})
        masks=stream.MODES
    elif tag=='Z18':
        z=matched.collect()
        data={'lrg':(z['block'],z['den'],z['total'])}
        ref=pd.read_csv(OUT/'magnitude_shift_profiles.csv').assign(sample='lrg').rename(columns={'shift_t':'t'})
        masks=matched.MASKS
    elif tag=='Z19':
        raw={n:(z['block'],z['n'],z['y']) for n,z in displaced.collect()}
        data={k:shell.pool([raw[x] for x in roles]) for k,roles in shell.POOLS.items()}
        ref=pd.read_csv(OUT/'shell_offset_profiles.csv').rename(columns={'shift_t':'t'})
        masks=shell.d.MASKS
    else:
        raise ValueError('family')
    base=np.unique(np.concatenate([z[0] for z in data.values()]))
    items={}
    for sample,(block,n,totals) in data.items():
        for m,mask in enumerate(masks):
            for j,name in enumerate(stream.OFFSETS):
                if name in stream.PAIRS:
                    continue
                for i,rad in enumerate(stream.sp.R):
                    for l,field in enumerate(stream.sp.FIELDS):
                        if tag=='Z19' and field not in ['B','T']:
                            continue
                        items[sample,mask,name,rad,field]=(block,n[:,m,j],totals[:,m,j,1,i,l])
    ref=ref[ref.max_p.notna()].copy()
    ref['offset']=ref.offset.astype(str)
    keys=list(zip(ref['sample'],ref['mask'],ref.offset,ref.radius,ref.field))
    b,y,x,names=align(base,items)
    if keys!=names:
        raise ValueError(('test order',tag,len(keys),len(names)))
    return b,y,x,ref


def external():
    t=planck.run()
    t=t[(t.part=='all')&(t.scheme=='exact')]
    base=np.unique(t.block)
    items={}
    for (name,shift),f in t.groupby(['survey','shift']):
        if shift:
            items[name,shift]=f.block.values,f.n.values,(f.n*f.MV_low).values
    b,y,x,names=align(base,items)
    ref=pd.read_csv(OUT/'selection_shift.csv').rename(columns={'adjusted':'max_p'})
    if list(zip(ref.survey,ref['shift']))!=names:
        raise ValueError('Planck order')
    return b,y,x,ref


def family(tag):
    if tag=='Z5':
        return external()
    if tag=='Z24':
        z=s.off.d.collect()
        y,x,keys=s.controls(z)
        ref=pd.read_csv(OUT/'even_offsets_values.csv')
        ref=ref[(ref.width==6.)&(ref.kind=='control')].reset_index(drop=True)
        for k in keys:
            np.testing.assert_array_equal(keys[k],ref[k])
        return z['block'],y,x,ref
    return angular(tag)


def estimate(tag,block,y,x,ref,width):
    f=s.grid(block,y,x,width,0.)
    t,u=(v[0] for v in f.stats(np.ones((1,f.m))))
    if f.p!=SIZE[tag]:
        raise ValueError('family dimensions')
    j=np.argmax(abs(t))
    draws=DRAWS[tag] if width==6. else 16383
    fixed,q=s.off.max_test(f.centered(np.ones(f.m)),t,draws,SEEDS[tag])
    if width==6.:
        if f.m!=len(block):
            raise ValueError('changed regional coverage')
        np.testing.assert_allclose(ref.t,t,atol=1.e-8,rtol=1.e-8)
        np.testing.assert_allclose(ref.max_p,fixed,atol=1.e-10)
    sim=s.orbit(f,draws=draws,seed=SEEDS[tag]+int(100*width)+17)
    refit=s.tail(sim['t'],abs(t[j]),sim['exact'])
    score=s.tail(sim['raw'],abs(u).max(),sim['exact'])
    ess=1./f.dd
    cap=np.sqrt(f.n.max()-1.)
    return dict(family=tag,width=width,tests=f.p,groups=f.m,min_active=f.n.min(),
            max_active=f.n.max(),min_effective=ess.min(),median_effective=np.median(ess),
            max_share=f.d.max(),peak_test=j,observed=abs(t[j]),fixed=fixed[j],
            fixed_draws=draws,refit=refit,raw=score,reference=len(sim['t']),exact=sim['exact'],
            ceiling=cap,above_cap=(sim['t']>cap).mean(),bonferroni_rate=sim['bonferroni'].mean(),
            fixed_95=q[2],conditional_95=np.quantile(sim['t'],.95),
            n_over=(abs(t)>np.sqrt(f.n-1.)).sum())


def run():
    records=[]
    for tag in FAMILIES:
        source=family(tag)
        for width in (6.,18.,36.):
            r=estimate(tag,*source,width)
            records.append(r)
            print(tag,width,'groups',r['groups'],'median effective',round(r['median_effective'],2),
                  'fixed',round(r['fixed'],5),'refit',round(r['refit'],5),'above cap',round(r['above_cap'],4),
                  'bonferroni',round(r['bonferroni_rate'],4),flush=True)
        del source
    write_csv(OUT/'even_sign_transfer.csv',pd.DataFrame(records))


if __name__=='__main__':
    run()
