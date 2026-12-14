"""Z59. Verify every stored assignment by rebuilding and audit with declination scans."""
import numpy as np
from . import companion_retention_data as a,companion_mask_audit as p
from .microwave_center_rebuild import equal


def run():
    t,d=a.o.collect()
    q,s=a.o.selected(t,d)
    g=a.u.collect(q)
    old=a.collect(t,q,s,g)
    a.rp.files.validate(a.rp.files.path('nvss'),'nvss')
    cat=a.rp.catalog('nvss')
    fresh=dict(**a.assign(t,q,s,g,cat),**a.clusters(q))
    equal('mutual','lrg',old,fresh)
    v=old
    rng=np.random.default_rng(754226)
    k=np.unique(np.concatenate([rng.choice(np.flatnonzero(f),400,replace=False)
        for f in [v['slot']==0,v['slot']>0,~v['win'],v['flux']>=100.,v['other']<20.]]))
    i=v['row'][k]
    j=v['slot'][k]
    ids=v['source'][k]
    x,y=p.positions(q.iloc[i])
    x,y=x[np.arange(len(k)),j],y[np.arange(len(k)),j]
    first=p.scan(x,y,cat['ra'],cat['dec'],.75)
    second=p.scan(cat['ra'][ids],cat['dec'][ids],t.ra.values,t.dec.values,.75)
    with a.catalog.table('act') as ct:
        ra,dec=ct['RADeg'].astype(float),ct['decDeg'].astype(float)
    cluster=p.scan(q.ra.values[i],q.dec.values[i],ra,dec,20.)
    for z,entry in enumerate(k):
        r,d=first[z]
        best=np.lexsort((r,d))
        if r[best[0]]!=ids[z]:
            raise ValueError('radio assignment')
        np.testing.assert_allclose(60.*d.min(),v['dist'][entry],rtol=0.,atol=1.e-8)
        if (len(r)>1)!=(v['next_radio'][entry]<=45.):
            raise ArithmeticError('second radio')
        opt,ang=second[z]
        center=j[z]==0
        if center:
            expected=opt[np.lexsort((opt,ang))[0]]==s['index'][i[z]]
            alt=ang[opt!=s['index'][i[z]]]
        else:
            expected=ang.min(initial=np.inf)>d.min()
            alt=ang
        if expected!=v['win'][entry] or (len(alt)>0)!=(v['other'][entry]<=45.):
            raise ArithmeticError('optical assignment')
        if len(alt):
            np.testing.assert_allclose(alt.min()*60.,v['other'][entry],atol=1.e-8,rtol=0.)
        c,dist=cluster[z]
        if len(c):
            if c[dist.argmin()]!=v['cluster'][i[z]]:
                raise ArithmeticError('cluster')
            if np.ceil(dist.min()*60000.)!=v['mas'][i[z]]:
                raise ArithmeticError('cluster distance')
        elif v['mas'][i[z]]<=1200000:
            raise ArithmeticError('missed cluster')
    rows=[]
    for label,use in [('center',j==0),('offset',j>0)]:
        rows.append(dict(position=label,checks=use.sum(),accepted=v['win'][k[use]].sum(),
             second_lrgs=(v['other'][k[use]]<=45.).sum(),second_radio=(v['next_radio'][k[use]]<=45.).sum(),
             clusters=(v['mas'][i[use]]<=1200000).sum()))
    a.write('audit',rows)
    print(rows)


if __name__=='__main__':
    run()
