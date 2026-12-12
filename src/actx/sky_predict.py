"""J2. Predict each pair contrast without using its pressure in training."""
import argparse
import numpy as np
import pandas as pd
from astropy.io import fits
from .bridge_measure import pairs,atomic,load
from .bridge_stats import stats
from .fetch import ROOT,DERIVED,raw
from .geometry import ARCMIN,vector
from .sky_basis import basis,NCOL
from .sky_fit import fold,MODELS,KEYS,FOLDS,BUFFER,difference
from .sky_projection import read
from .surroundings import wh_table
from .third_field import selections

NQ=6
PARTS=['endpoints','associated_spec','associated_photo','projected',
       'unrelated','central_any','central_assoc','central_other','outside_cap']


def footprint(p):
    f=fold(p.ra.values)
    half=np.rad2deg(np.arcsin(np.sin(p.sep.values*ARCMIN)/np.cos(np.deg2rad(p.dec.values))))
    # Each training tile has RA half width just below one degree.
    margin=180/FOLDS+BUFFER-1.-difference(p.ra.values,f)-half
    if margin.min()<=0:
        raise ValueError('A test aperture may enter its training set')
    return margin


def split(p,w,i,j):
    end=(p.ida.values[i]==w.id.values[j])|(p.idb.values[i]==w.id.values[j])
    sel=selections(p,w,i,j)
    r=abs(vector(p.ra.values[i],p.dec.values[i],w.ra.values[j],w.dec.values[j]))/p.sep.values[i]
    center=(r<.25)&~end
    return np.stack([end,~end&sel['associated_spec'],~end&sel['associated_photo'],
                     ~end&~sel['associated'],~end&sel['unrelated'],
                     center,center&sel['associated'],center&~sel['associated'],r>1.])


def prepare(p,w,label,ref):
    """Return (pairs,order,feature) and diagnostic per-object splits."""
    f=fold(p.ra.values)
    starts=basis(w,fits.getheader(raw(KEYS[0])))[:,3].astype(int)
    X=np.lib.format.open_memmap(DERIVED/f'sky_design_{label}.npy',mode='w+',
                                shape=(len(p),NQ,NCOL),dtype=float)
    comp=np.zeros((len(p),len(PARTS),NQ))
    report=np.zeros((len(p),4))
    for i,j,Y in read(p,label):
        lo,hi=i[0],i[-1]+1
        u=i-lo
        first=np.r_[0,1+np.flatnonzero(u[1:]!=u[:-1])]
        assert np.array_equal(u[first],np.arange(hi-lo))
        col=starts[j,None]+np.arange(3)
        order=np.zeros((hi-lo,NCOL,NQ))
        np.add.at(order,(u[:,None],col),Y)
        X[lo:hi]=order.swapaxes(1,2)
        masks=split(p,w,i,j)
        v=np.einsum('ij,ijk->ik',ref[f[i,None],col],Y)
        for k,mask in enumerate(masks):
            comp[lo:hi,k]=np.add.reduceat(v*mask[:,None],first,axis=0)
        report[lo:hi,0]=np.diff(np.r_[first,len(i)])
        report[lo:hi,1]=np.add.reduceat(masks[0].astype(int),first)
        report[lo:hi,2:]=np.maximum.reduceat((abs(v)*masks[0][:,None]).reshape(len(i),2,3).max(axis=2),
                                            first,axis=0)
    if not np.all(report[:,1]==2):
        raise AssertionError('Both endpoints must be included')
    X.flush()
    print('Contributions',int(report[:,0].sum()),'mean',round(report[:,0].mean(),3),
          'max individual endpoint residue',report[:,2:].max(axis=0),flush=True)
    return X,comp,report


def predict(p,X,beta):
    f=fold(p.ra.values)
    y=np.empty((len(p),NQ,beta.shape[-1]))
    for start in range(0,len(p),5000):
        s=slice(start,start+5000)
        y[s]=np.einsum('iqj,ijk->iqk',X[s],beta[f[s]])
    return y


def observations(p,key,label='spec'):
    return np.column_stack([load(p,key,label=tag)[:,:,0] for tag in (label,label+'_axis')])


def same(p,file):
    if not np.array_equal(p.ida.values,file['ida']) or not np.array_equal(p.idb.values,file['idb']):
        raise ValueError('Pair sequence mismatch')


def assemble(p,label):
    print('Minimum RA margin in degrees',footprint(p).min(),flush=True)
    with np.load(DERIVED/'sky_fit.npz') as fit:
        X,comp,info=prepare(p,wh_table(),label,fit['baseline'][:,:,0])
        pred={k:predict(p,X,fit[k]) for k in MODELS}
    np.testing.assert_allclose(comp[:,:4].sum(axis=1),pred['baseline'][:,:,0],atol=1.e-12)
    atomic(DERIVED/f'sky_pred_{label}.npz',**pred,ida=p.ida.values,idb=p.idb.values,comp=comp,info=info)


def compare(p,label='spec'):
    tab=[]
    with np.load(DERIVED/f'sky_pred_{label}.npz') as z:
        same(p,z)
        def add(v,name,key,model,**kwargs):
            t,_=stats(p,v,name,**kwargs)
            t['filter']=np.where(t.order<=3,'pair','axis')
            t['order']=1+(t.order-1)%3
            t['map']=key
            t['model']=model
            tab.append(t)
        for j,key in enumerate(KEYS):
            obs=observations(p,key,label)
            add(obs,'observed',key,'data')
            for name in MODELS:
                y=z[name][:,:,j]
                add(y,'prediction',key,name)
                add(obs-y,'residual',key,name)
        for name,v in zip(PARTS,z['comp'].swapaxes(0,1)):
            add(v,name,KEYS[0],'baseline')
    t=pd.concat(tab,ignore_index=True)
    t.to_csv(ROOT/f'results/sky_comparison_{label}.csv',index=False,float_format='%.11g')
    print(t[(t['map']==KEYS[0])&(t['filter']=='pair')&(t.model.isin(['baseline','data']))]
          [['variant','order','near','far','difference','se','p']].round(8).to_string(index=False))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--label',choices=['spec','photo'],default='spec')
    ap.add_argument('--reuse',action='store_true')
    a=ap.parse_args()
    p=pairs(a.label)
    if not a.reuse:
        assemble(p,a.label)
    if a.label=='spec':
        compare(p)
