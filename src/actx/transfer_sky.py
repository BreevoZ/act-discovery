"""Y1. Planck labels on V5 spectroscopic positions and frozen ACT predictions."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .tomo_analysis import read,prepared,calibrations,OUT
from .planck_io import FOLDER,galactic,mask,buffer,WORKERS,atomic
from .planck_maps import measure,load as pr4
from .planck_holes import indices,query
from .tomo_fit import folds

FILE=FOLDER/'transfer.npz'


def fields(a,u):
    ra,dec=u.ra.values,u.dec.values
    h=galactic(ra,dec)
    valid=mask(h)
    guard=buffer(ra,dec)
    hp,excluded,bound=indices()
    xyz=hp.pix2vec(excluded,nthreads=WORKERS)
    clearance=query(cKDTree(xyz,balanced_tree=False,leafsize=32),h)
    marks=measure(h)
    orig,y=pr4()
    ix=pd.Index(orig.id).get_indexer(a.id.values)
    held=ix>=0
    assert valid[:len(a)][held].all()
    checks=[]
    for key in marks:
        diff=y[key].values[ix[held]]-marks[key][:len(a)][held]
        checks.append(dict(field=key,n=len(diff),max_error=abs(diff).max()))
        assert abs(diff).max()<1.e-9
    pd.DataFrame(checks).to_csv(OUT/'transfer_match.csv',index=False,float_format='%.10g')
    return dict(valid=valid,guard=guard,clearance=clearance,**marks)


def training(a,u,*,check=True,correct=False,**kw):
    X,y,good,fit,diff=prepared(a,u,**kw)
    cal=calibrations(u,X,y,correct,fit,diff)
    if check:
        published=pd.read_csv(OUT/'tomo_calibration.csv')
        np.testing.assert_allclose(cal.beta,published.value.values.reshape(cal.beta.shape),atol=1.e-13)
    return X,y,fit,diff,cal


def sample(a,r,label,area='distant'):
    if label not in ('photo','spec'):
        raise ValueError('Unknown selection')
    if area=='distant':
        d=r.guard.values>1.
        assert a.outside.values[d].all()
    elif area=='joint':
        d=a.test.values
    elif area=='all':
        d=np.ones(len(a),bool)
    else:
        raise ValueError('Unknown footprint')
    return d&r.valid.values&(a.spec.values==int(label=='spec'))


def load():
    a,b,u=read()
    with np.load(FILE) as z:
        np.testing.assert_equal(u.id.values,z['ids'])
        r=pd.DataFrame({k:z[k] for k in z if k!='ids'})
    return a,b,u,r


def run():
    start=monotonic()
    a,b,u=read()
    X,y,fit,diff,cal=training(a,u)
    r=fields(a,u)
    f=folds(u.block.values)
    r['forecast']=np.einsum('ij,ij->i',X,cal.beta[f])
    r['fold']=f
    r['train']=fit
    atomic(FILE,ids=u.id.values,**r)
    print('rows',len(a),len(b),round(monotonic()-start,1),flush=True)


if __name__=='__main__':
    run()
