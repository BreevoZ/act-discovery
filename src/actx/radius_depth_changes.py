"""Z30c. Paired changes from the two orders of optical balancing, on common areas."""
import numpy as np
import pandas as pd
from . import radius_depth_stats as s,radius_balance_stats as b
from .compact import write_csv
from .inference import group_sum

p,d,a,ms=s.p,s.d,s.a,s.ms
MODELS=['area','radial','environment','both','joint']


def order(v):
    a,r,e,b,j=v
    r0=r-a
    r1=b-e
    e0=e-a
    e1=b-r
    env=(e0+e1)*.5
    radial=(r0+r1)*.5
    np.testing.assert_allclose(radial+env,b-a,rtol=1.e-10,atol=5.e-14)
    np.testing.assert_allclose(e1-e0,r1-r0,rtol=1.e-10,atol=5.e-14)
    return dict(**dict(zip(MODELS,v)),env_first=e0,env_second=e1,depth_first=r0,
              depth_second=r1,environment_avg=env,radial_avg=radial,interaction=e1-e0,
              remaining=j-b,total=j-a)


def contributions(z,old):
    np.testing.assert_array_equal(z['block'],old['block'])
    active=(z['norms'][:,:,0,0]>0.).all(axis=1)&(old['norms'][:,0,0,0]>0.)
    area=z['block'][active]
    state=[b.paired(old,0,active)]+[b.paired(z,d.MODELS.index(key),active) for key in MODELS[1:]]
    val,u,loo=[order(part) for part in zip(*state)]
    for width,offset in a.GEO:
        groups=a.merge_blocks(area,width,offset)
        for key,mean in val.items():
            err=group_sum(u[key],groups)
            for h,filt in enumerate(p.FILTERS):
                for j,field in enumerate(p.FIELDS):
                    info=ms.measure(mean[h,j],err[:,h,j],loo[key][:,h,j],'trace')
                    yield dict(term=key,filter=filt,field=field,width=width,offset=offset,
                          native=len(area),groups=len(err),**{k:info[k] for k in ['value','se','low','high']})


def run():
    q=pd.DataFrame(contributions(d.collect(read_only=True),d.b.collect(read_only=True)))
    pairs=q[q.width.eq(6)&q.field.eq('y4')]
    print(pairs[['term','filter','value','se']].to_string(index=False))
    write_csv(d.c.OUT/'radius_depth_changes.csv',q)


if __name__=='__main__':
    run()
