"""Z59. Mutual NVSS assignments against all LRGs and distances to ACT clusters."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import companion_mask_outcomes as u,catalog
from .compact import signature,write_csv

o,rp=u.o,u.rp
BASE=o.BASE/'mutual.npz'


def write(key,rows):
    write_csv(o.ROOT/'results'/('companion_retention_'+key+'.csv'),pd.DataFrame(rows))


def best_two(ra,dec,x,y):
    """Return the two closest rows. Resolve ties by row number."""
    p=o.rb.xyz(ra,dec)
    tree=cKDTree(o.rb.xyz(x,y))
    dist,idx=tree.query(p,k=2,workers=3)
    for i in np.flatnonzero(dist[:,1]-dist[:,0]<1.e-12):
        j=np.asarray(tree.query_ball_point(p[i],dist[i,1]+1.e-12))
        theta=abs(o.geo.vector(ra[i],dec[i],x[j],y[j]))
        idx[i]=j[np.lexsort((j,theta))[:2]]
    theta=60.*abs(o.geo.vector(ra[:,None],dec[:,None],x[idx],y[idx]))
    if np.any(theta[:,0]>theta[:,1]+1.e-8):
        raise ArithmeticError('distance order')
    return theta,idx


def positions(q,g):
    row,slot=np.nonzero(g['nvss']<=20000)
    ra,dec=q.ra.values[row].copy(),q.dec.values[row].copy()
    for k in range(1,9):
        i=slot==k
        if np.any(i):
            ra[i],dec[i]=u.positions(q.iloc[row[i]],k)
    return row,slot,ra,dec


def assign(t,q,s,g,cat):
    row,slot,ra,dec=positions(q,g)
    center=slot==0
    angles,indices=best_two(ra,dec,cat['ra'],cat['dec'])
    source=indices[:,0]
    dist=angles[:,0]
    np.testing.assert_equal(np.ceil(dist*1000.),g['nvss'][row,slot])
    # Check pre-existing IDs up to exact ties.
    old=g['nvss_id'][row[center]]
    change=old!=source[center]
    if change.any():
        i=np.flatnonzero(center)[change]
        j=old[change]
        np.testing.assert_allclose(60*abs(o.geo.vector(ra[i],dec[i],cat['ra'][j],
                        cat['dec'][j])),dist[i],atol=1.e-8,rtol=0.)
    # At a displaced position, the inserted trial comes last in a tie.
    sep,gal=best_two(cat['ra'][source],cat['dec'][source],t.ra.values,t.dec.values)
    other=sep[:,0].copy()
    same=center&(s['index'][row]==gal[:,0])
    other[same]=sep[same,1]
    win=np.where(center,same,dist<other)
    np.testing.assert_allclose(dist[same],sep[same,0],atol=1.e-8,rtol=0.)
    marks={k:cat[k][source] for k in ['flux','error','compact']}
    if not (np.isfinite(marks['flux']).all() and np.all(marks['flux']>0.)):
        raise ValueError('radio flux')
    return dict(row=row.astype(np.int32),slot=slot.astype(np.int8),source=source.astype(np.int32),
          nearest=gal[:,0].astype(np.int32),win=win,dist=dist,other=other,next_radio=angles[:,1],**marks)


def clusters(q):
    o.pr.check_inputs(['act'])
    with catalog.table('act') as a:
        ra,dec=[a[k].astype(float) for k in ['RADeg','decDeg']]
    if len(ra)!=10040:
        raise ValueError('cluster input')
    tree=cKDTree(o.rb.xyz(ra,dec))
    d,j=tree.query(o.rb.xyz(q.ra.values,q.dec.values),workers=3)
    sep=abs(o.geo.vector(q.ra.values,q.dec.values,ra[j],dec[j]))
    np.testing.assert_allclose(sep,2.*np.arcsin(.5*d)/o.geo.ARCMIN,atol=1.e-8,rtol=0.)
    return dict(cluster=j.astype(np.uint16),mas=np.ceil(sep*60000.).astype(np.int32))


def build(t,q,s,g):
    rp.files.validate(rp.files.path('nvss'),'nvss')
    v=assign(t,q,s,g,rp.catalog('nvss'))
    return dict(**v,**clusters(q))


def validate(s,g,v):
    i,k=v['row'],v['slot']
    a,b=np.nonzero(g['nvss']<=20000)
    np.testing.assert_equal(i,a)
    np.testing.assert_equal(k,b)
    np.testing.assert_equal(np.ceil(v['dist']*1000.),g['nvss'][i,k])
    win=v['win']
    centers=(k==0)&win
    j=v['source'][centers]
    if len(j)!=len(np.unique(j)):
        raise ArithmeticError('non-unique optical assignment')
    np.testing.assert_equal(s['index'][i[centers]],v['nearest'][centers])
    if np.any(win&(v['dist']>v['other']+1.e-8)) or np.any((~win)&(v['dist']<v['other']-1.e-8)):
        raise ArithmeticError('reciprocity')
    if (v['mas']<0).any() or len(v['mas'])!=len(g['mask']):
        raise ArithmeticError('cluster geometry')


def collect(t,q,s,g,read_only=True):
    key=signature(Path(__file__),Path(catalog.__file__),u.stamp(q,'nvss'),
           t[['ra','dec']].values,s['index'],g['nvss'],g['nvss_id'])
    if read_only and not BASE.exists():
        raise ValueError('run companion_retention_data first')
    v=o.pr.cached(BASE,key,lambda:build(t,q,s,g))
    validate(s,g,v)
    return v

def inputs(read_only=True):
    t,d=o.collect()
    q,s=o.selected(t,d)
    del d
    g=u.collect(q)
    u.check(g)
    return q,s,g,collect(t,q,s,g,read_only)


def run():
    q,s,g,v=inputs(False)
    print('bytes',BASE.stat().st_size,flush=True)
    rows=[]
    for k in range(9):
        for r in (5,10,20):
            take=(v['slot']==k)&(v['dist']<=r)
            keep=take&v['win']
            rows.append(dict(position=k,radius=r,galaxies=len(q),hits=take.sum(),
               distinct=len(np.unique(v['source'][take])),mutual=keep.sum(),
               mutual_distinct=len(np.unique(v['source'][keep])),
               second20=(v['other'][keep]<=20.).sum(),
               radio45=(v['next_radio'][keep]<=45.).sum(),
               flux=v['flux'][keep].sum(),bright=(v['flux'][keep]>=100.).sum()))
    write('assign',rows)
    print(rows[:3],flush=True)


if __name__=='__main__':
    run()
