"""Z16b. Change in projected agreement and marked residuals under local pair fitting."""
from pathlib import Path
import numpy as np
import pandas as pd
from . import local_pair_data as l
from .compact import signature,write_csv
from .inference import holm

p,r,f,u=l.p,l.r,l.f,l.u
cm=p.cm


def local_cache(o,refs,part,tag,place):
    # Sum derivatives across the full sample. Regional direct losses stay separate.
    mod=[u,l,f,f.m,p]
    key=signature(r.version(),*[Path(m.__file__) for m in mod],part.label,part.distance,
                  part.gap,part.half,o.marks.val,o.marks.ix,o.sky.block,o.hist,
                  *[t.angular for t in refs])
    if tag not in ('high','low') or place not in ('act','north') or part.label not in l.PARTS:
        raise ValueError('sample')
    def build():
        pred,grad,valid=l.contract(o,refs,part)
        return dict(pred=pred,gradient=grad.sum(axis=0),valid=valid)
    z=r.cached(r.BASE/f'local_{place}_{tag}_{part.label}.npz',key,build)
    if not np.array_equal(z['valid'],part.half.min(axis=(2,3))>0.):
        raise ValueError('support')
    return z


def evaluate(data,o,parts,tag='high',place='act'):
    if not np.all(o.weights==1.):
        raise ValueError('unit area weights')
    refs=l.reference(o,data[-1])
    pooled=p.fits(o,data[-1],which=['survey','angles','unit'])
    store={}
    initial={}
    regions=[]
    for name,part in parts.items():
        z=local_cache(o,refs,part,tag,place)
        for j,key in enumerate(l.LAYERS):
            valid=z['valid'][:,j]
            pre='survey' if key=='pooled' else key
            if not valid.all() and key!='angles':
                raise ValueError('unexpected missing random support')
            g=l.restrict(o,(data[1],data[0].block.values),valid)
            for i,band in enumerate(p.BANDS):
                k=(name,key,band)
                pred=z['pred'][:,j,i]
                deriv=z['gradient'][j,i]
                h=u.estimate(g,i,pred,deriv)
                if valid.all():
                    base=pooled[pre,band]
                else:
                    base=f.fit(g,p.group(g),i,{'angles':g.sky})['angles']
                idx=[base.names.index(t) for t in ['sign','pressure']]
                np.testing.assert_allclose(h.value[[0,3]],base.value[idx],atol=1.e-12)
                np.testing.assert_allclose(h.score[:,[0,3]],base.score[:,idx],atol=1.e-12)
                store[k]=h
                initial[k]=base
                if key=='survey':
                    for m,b in enumerate(o.sky.block):
                        row=dict(partition=name,band=band,block=b,eligible=int(valid[m]),
                            galaxies=o.hist[m,0].sum(),left=part.centers[m,0,0],right=part.centers[m,0,1],
                            random_left=part.centers[m,1,0],random_right=part.centers[m,1,1],
                            min_bin=part.half[m,j].min(),W=o.total[m,i,0],P_U=pred[m,0],P_V=pred[m,1])
                        for ix,field in enumerate(f.CORE):
                            row['score_'+field]=h.score[m,ix]
                            row['drop_'+field]=h.deleted[m,ix]
                        regions.append(row)
    return store,initial,regions


def adjust(t):
    main=(t.partition=='main')&(t.reference=='survey')&t.band.isin(p.BANDS)
    t['family']='diagnostic'
    for name,kind,fields in [('prediction','local_minus_global',['pred_sign','pred_pressure']),
                             ('residual','local',p.TAGS)]:
        ix=main&(t.kind==kind)&t.quantity.isin(fields)
        if ix.sum()!=4:
            raise ValueError('family')
        t.loc[ix,'family']=name
        t.loc[ix,'adjusted']=holm(t.loc[ix,'p'].to_numpy())
    return t


def report(store,base,regions):
    out={k:[] for k in ['values','geography','fraction']}
    out['regions']=regions
    for (name,ref,band),e in store.items():
        k=(name,ref,band)
        v=p.difference(e,base[k],['pred_sign','pred_pressure'])
        for label,t in [('local',e),('local_minus_global',v)]:
            key=dict(partition=name,reference=ref,kind=label,band=band)
            out['values'].extend(cm.describe(t,key))
            if name=='main' and ref=='survey':
                out['geography'].extend(cm.describe(t,key,True))
            if label=='local':
                out['fraction'].append(p.fraction(t,key))
        if band=='near':
            change=p.difference(e,store[name,ref,'far'],f.CORE)
            tag=dict(partition=name,reference=ref,kind='local',band='near_minus_far')
            out['values'].extend(cm.describe(change,tag))
    t=adjust(pd.DataFrame(out['values']))
    print(t.loc[t.family!='diagnostic',
          ['band','kind','quantity','value','se','t','adjusted']].to_string(index=False))
    out['values']=t
    for name,rows in out.items():
        write_csv(p.d.OUT/f'local_pair_{name}.csv',pd.DataFrame(rows))


def run():
    data=p.load()
    o=p.observed(data)
    parts=l.divide(data,o)
    report(*evaluate(data,o,parts))


if __name__=='__main__':
    run()
