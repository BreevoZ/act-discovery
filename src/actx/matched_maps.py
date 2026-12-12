"""V. Assemble four WH24 populations and re-use the ACT apertures and harmonic coefficients."""
import argparse
from time import monotonic
import numpy as np
import pandas as pd
from . import mark_sample,mark_pressure,lensing,member_maps,external_maps
from .surroundings import wh_table
from .bridge_measure import pairs,atomic
from .angular_fields import PRESSURE,VARIANTS,BANDS,coefficients,apply,MAXIMUM,loc
from .fetch import DERIVED

FOLDER=DERIVED/'matched'
COHORTS=['main','early_photo','early_spec','late_photo']
Y=mark_pressure.KEYS+mark_pressure.LEGACY


def intersection(a,g):
    keep=g['baseline_mask']>.99
    for key in ('tonly','polonly','curl','diff_f150_f090'):
        assert (g[key+'_mask'][keep]>.99).all()
    p=pairs('photo')
    assert not (a.id.isin(p.ida)|a.id.isin(p.idb)).any()
    return a[keep].reset_index(drop=True),{k:v[keep] for k,v in g.items()}


def earlier():
    a=mark_sample.sample()
    g={**mark_pressure.read(a),**lensing.read(a)}
    a,g=intersection(a,g)
    for name,is_spec in [('early_photo',0),('early_spec',1)]:
        k=((a.spec==is_spec)&(a.z>.4)&(a.z<=.7)).values
        if not is_spec:
            assert a.mass[k].max()<1.
        save(name,a[k],{key:v[k] for key,v in g.items()})


def middle():
    a,g=external_maps.inputs()
    b,y,h=member_maps.inputs()
    assert a.mass.max()<1 and b.mass.min()>=1.
    v={**y,**h}
    assert set(g)==set(v)
    t=pd.concat([a[b.columns],b],ignore_index=True)
    c={k:np.concatenate([g[k],v[k]]) for k in g}
    save('main',*intersection(t,c))


def late():
    w=wh_table()
    k=(w.z>1.10)&(w.z<=1.35)&(w.spec==0)&w.mass.between(.47,3.)
    a=mark_sample.selected(w,k)
    u,h=intersection(a,lensing.measure(a))
    for names in [mark_pressure.KEYS,mark_pressure.LEGACY]:
        h.update(mark_pressure.sky(u,names))
    save('late_photo',u,h)


def save(name,a,g):
    assert a.id.is_unique and a.mass.between(.47,3.).all() and a['mask'].all()
    print(name,len(a),'6-15',a.Ngal.between(6,15).sum(),flush=True)
    keep=['id','ra','dec','z','source','mass','Ngal','spec','r500','richness','bcg','logM','logN',
          'logR','S','zW1','zmag','w1mag','inpaint','sources']
    a[keep].to_csv(FOLDER/(name+'.csv'),index=False)
    atomic(FOLDER/(name+'.npz'),ids=a.id.values,**g)


def table(name):
    return pd.read_csv(FOLDER/(name+'.csv'),float_precision='round_trip')


def bands():
    a=pd.concat([table(name) for name in COHORTS],ignore_index=True)
    assert a.id.is_unique
    where=loc(a.ra.values,a.dec.values)
    start=monotonic()
    for name in PRESSURE+VARIANTS:
        ell,b=coefficients(name,MAXIMUM,resume=True)
        data={key:apply(ell,b,key,where) for key in BANDS}
        atomic(FOLDER/('field_'+name+'.npz'),ids=a.id.values,**data)
        print(name,len(a),round(monotonic()-start,1),flush=True)


def load(name,keys=None):
    a=table(name)
    with np.load(FOLDER/(name+'.npz')) as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        g={k:z[k] for k in z.files if k!='ids'}
    index=None
    for key in PRESSURE+VARIANTS if keys is None else keys:
        with np.load(FOLDER/('field_'+key+'.npz')) as z:
            if index is None:
                index=pd.Index(z['ids']).get_indexer(a.id.values)
                assert index.min()>=0
            np.testing.assert_equal(z['ids'][index],a.id.values)
            for band in BANDS:
                g[key+'_'+band+'_beam']=z[band][index]
    return a,g


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--bands-only',action='store_true')
    args=p.parse_args()
    FOLDER.mkdir(exist_ok=True)
    if not args.bands_only:
        middle()
        earlier()
        late()
    bands()

