"""Z50e. Bounds for the mean dipole under common labels in both directions."""
import numpy as np
import pandas as pd
from . import microwave_ratio as r

b=r.b
g=b.g
q,h,s=g.q,g.h,g.s


def bracket(out,tag,t,z,counts):
    block=s.rs.sky_blocks(t.ra.values,t.dec.values)
    blank=counts[:,0]==0
    inferred=int(np.ceil(g.labels(counts,'correct').sum()-blank.sum()))
    background=int(np.ceil((counts[:,1:]>0.).sum()/8.))
    key=dict(tag=tag,fields=len(t),background=background,inferred=inferred)
    group=s.class_labels(t)
    axes=[r.Ratio(block,k,blank,v) for k,v in zip(group,[-z[:,0,0],z[:,1,2],z[:,1,3]])]
    core,x,y=axes
    stop=min(x.kill,y.kill)-1
    limit=min(stop,2*background)
    order,curve=r.greedy([x,y],limit)
    val=curve.mean(axis=1)
    possible=np.flatnonzero(val<=0.)
    if not len(possible):
        raise ArithmeticError('need more moves to obtain a sign change')
    upper=int(possible[0])

    def bound(k,save=False,case=''):
        a=x.minimum(k)
        d=y.minimum(k)
        lower=.5*(a['lower']+d['lower'])
        if save:
            ids=order[:k]
            trial=np.array([axis.evaluate(ids) for axis in (x,y)])
            np.testing.assert_allclose(trial,curve[len(ids)],atol=1.e-9,rtol=0.)
            c=core.minimum(k)
            if lower>trial.mean()+1.e-9:
                raise ArithmeticError('contradictory bounds')
            out['joint'].append(dict(**key,case=case,budget=k,spent=len(ids),lower=lower,
              upper=trial.mean(),west=a['estimate'],north=d['estimate'],west_path=trial[0],
              north_path=trial[1],core=c['estimate'],core_lower=c['lower']))
        return lower

    # The optimal independent interval cannot increase with the budget.
    left,right=0,upper
    if bound(left)<=0. or bound(right)>0.:
        raise ArithmeticError('invalid bracket')
    while right-left>1:
        mid=(left+right)//2
        if bound(mid)>0.:
            left=mid
        else:
            right=mid
    for case,k in [('initial',0),('inferred',inferred),('background',background),
            ('positive',left),('unresolved',right),('greedy',upper)]:
        bound(k,True,case)
    for axis,t1 in zip(['core','west','north'],axes):
        for k,row in sorted(t1.cache.items()):
            out['certificate'].append(dict(tag=tag,axis=axis,kill=t1.kill,budget=k,**row))
    for i in range(max(upper,background)+1):
        out['greedy'].append(dict(tag=tag,changed=i,west=curve[i,0],north=curve[i,1],value=val[i],
                component=t.component.values[order[i-1]] if i else -1))


def run():
    t,d=h.m.collect()
    ok,z=h.prepare(d[0])
    out=dict(joint=[],certificate=[],greedy=[])
    for tag in q.r.rp.TAGS:
        sel,counts=q.radio(t,tag)
        use=ok[:,0]&sel
        bracket(out,tag,t[use],z[use],counts['40'][use])
        print(tag,'directional bounds complete',flush=True)
    for k,values in out.items():
        h.write(k,values)
    print(pd.DataFrame(out['joint'])[['tag','case','budget','lower','upper','core']].to_string(index=False))


if __name__=='__main__':
    run()
