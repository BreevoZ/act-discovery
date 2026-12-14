"""Z50d. Control dependence, finite geometric approximations and extreme label errors."""
import numpy as np
import pandas as pd
from . import microwave_relabel as b

g=b.g
q,h,s=g.q,g.h,g.s
PAIRS={'core_AB':(0,-1.),'radial_x':(1,1.),'radial_y':(1,1.)}


def alteration(vacant,occ,order):
    if order<0 or order>8 or not np.isin(occ,range(9)).all():
        raise ValueError('occupancy range')
    weights=np.ones(len(occ))
    term=weights.copy()
    for k in range(order):
        term*=(occ-k)/(8.-k)
        weights+=term
    return vacant*weights


def audit(out,tag,counts,block,labels,groups):
    n=len(counts)
    off=(counts[:,1:]>0).astype(float)
    occ=off.sum(axis=1)
    empty=counts[:,0]==0
    np.testing.assert_allclose(alteration(empty,occ,8),g.labels(counts,'correct'),atol=1.e-13)
    which=labels[0]
    for key,sel in [('all',np.ones(n,bool)),('A',which==0),('B',which==1),('empty',empty)]:
        k=occ[sel].astype(int)
        p=k.mean()/8.
        x=off[sel]
        hist=np.bincount(k,minlength=9)
        pair=k*(k-1.)/56.
        d=(x*np.roll(x,1,axis=1)).mean(axis=1)
        vals=[k/8.,pair,d]+[(x*np.roll(x,j,axis=1)).mean(axis=1) for j in [2,3,4]]
        tab,_=s.table(block[sel],[(None,np.column_stack(vals))])
        rec=dict(tag=tag,subset=key,fields=len(k),p=p,independent=p*p,**{'k'+str(i):v for i,v in enumerate(hist)})
        for j,name in enumerate(['occupancy','pair','step1','step2','step3','step4']):
            rec.update({name:tab[j]['value'],name+'_se':tab[j]['se']})
        out['occupancy'].append(rec)
    for test in ['core_AB','radial','transverse']:
        idx=0 if test=='core_AB' else 1
        for order in [0,1,2,3,8]:
            blank=alteration(empty,occ,order)
            code,w,u,v=g.totals(block,groups[test],blank,'pair')
            estimate=g.results(w,u,v)[idx]
            out['geometric'].append(dict(tag=tag,test=test,order=order,change=blank.sum()-empty.sum(),
                 **estimate))


def apply(out,tag,t,counts,z,case,radius=40,width=6.,offset=0.,winsor=0.):
    labels=s.class_labels(t)
    sky=s.rs.sky_blocks(t.ra.values,t.dec.values,width,offset)
    vals=h.groupings(labels,z)
    n=counts[str(radius)]
    blank=n[:,0]==0
    expected=(n[:,1:]>0.).sum()/8.
    correction=g.labels(n,'correct').sum()-blank.sum()
    if case=='main':
        audit(out,tag,n,sky,labels,vals)
    for test,(idx,direction) in PAIRS.items():
        (label,y),=vals[test]
        mark=direction*y[:,idx]
        if winsor>0.:
            mark=np.clip(mark,*np.quantile(mark,[winsor,1.-winsor]))
        for reverse,which in [(False,'remove'),(True,'add')]:
            state,ids,curve=b.solve(sky,label,blank,mark,reverse)
            key=dict(tag=tag,case=case,test=test,direction=which,radius=radius,width=width,offset=offset,
                     winsor=winsor,fields=len(n),all_control=expected,inferred=correction)
            def residual(budget):
                return curve[min(len(curve)-1,int(np.ceil(budget)))]
            if case=='main':
                for i in ids:
                    out['witness'].append(dict(tag=tag,test=test,direction=which,
                      component=t.component.values[i],region=sky[i],group=label[i],signed_mark=mark[i]))
                if not reverse:
                    stop=min(state['kill'],int(np.ceil(1.1*max(state['flips'],expected))))
                    for k,v in enumerate(curve[:stop+1]):
                        out['envelope'].append(dict(tag=tag,test=test,k=k,
                              fraction=v/state['numerator'],margin=v))
            out['relabel'].append(dict(**key,**state,at_total=residual(expected),at_estimate=residual(correction),
                fraction_tested=state['flips']/(state['usable_blank'] if reverse else state['usable_hits'])))


def run():
    t,d=h.m.collect()
    valid,z=h.prepare(d[0])
    out={k:[] for k in ['occupancy','geometric','envelope','witness','relabel']}
    for tag in q.r.rp.TAGS:
        sel,counts=q.radio(t,tag)
        keep=sel&valid[:,0]
        args=out,tag,t[keep].reset_index(drop=True),{k:v[keep] for k,v in counts.items()},z[keep]
        apply(*args,'main')
        for width,offset in [(3.,0.),(12.,0.),(6.,3.)]:
            apply(*args,'grid',width=width,offset=offset)
        for radius in [25,60]:
            apply(*args,'radius',radius=radius)
        apply(*args,'winsor',winsor=.01)
        print(tag,'bounds completed',flush=True)
    old=pd.read_csv(h.OUT/'microwave_interaction.csv')
    for row in out['relabel']:
        if row['case']!='main':
            continue
        idx,direction=PAIRS[row['test']]
        keep=(old.tag==row['tag'])&(old.test==row['test'])&(old.method=='pair')&(old['map']==h.NAMES[idx])
        np.testing.assert_allclose(row['start'],direction*old.loc[keep,'value'].item(),atol=1.e-9,rtol=0.)
    for k,table in out.items():
        h.write(k,table)
    df=pd.DataFrame(out['relabel'])
    print(df[df.case=='main'][['tag','test','direction','start','flips','kill','all_control',
               'inferred','at_total','margin_before','margin_after']].to_string(index=False))


if __name__=='__main__':
    run()
