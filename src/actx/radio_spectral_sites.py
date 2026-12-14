"""Z75b. Exact partition of source-mask failures by proximity to ACT centers."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import radio_fainter as f,exclusion_decode as e

d,s,a,q=f.d,f.s,f.a,f.q
o=d.o
CASES={'main':(40.,.5,False),'required':(40.,.5,True),'native':(40.,0.,False),
       'small':(20.,.5,False),'large':(60.,.5,False),'largest':(90.,.5,False)}


def centers():
    nom,y,x=e.unpack(np.load(e.PATH,allow_pickle=False))
    v=pd.read_csv(e.PATH.with_name('exclusion_sites.csv'))
    rec={}
    for layer in ['S','I']:
        i=(nom==3) if layer=='S' else (nom!=3)
        u=v[v['mask']==layer]
        code=(u.y*e.NX+u.x+u.nominal*e.STRIDE).to_numpy()
        k=(y[i]*e.NX+x[i]+nom[i]*e.STRIDE)
        if len(np.unique(code))!=len(code):
            raise ValueError('ambiguous center identity')
        loc=pd.Index(code).get_indexer(k)
        if (loc<0).any():
            raise ValueError('unknown selected site')
        tab=u.iloc[loc].reset_index(drop=True)
        if (u.private>0).sum()!=(tab.private>0).sum():
            raise ValueError('required sites missing')
        tab['required']=tab.private>0
        tab['single']=~tab.component.duplicated(keep=False)
        tab['A']=(tab.x%3==1)|(tab.y%3==1)
        rec[layer]=tab
    return rec


def queries(z,i):
    r,c=z['ra'][i],z['dec'][i]
    a,b=d.d.directions(r,c)
    ra=np.column_stack([r,a[:,1]])
    dec=np.column_stack([c,b[:,1]])
    flags=np.column_stack([z['center'][i],z['flags'][i,1]])
    valid=(flags&2)>0
    n=valid[:,1:].sum(axis=1)
    if not valid[:,0].all() or n.min()<2:
        raise ValueError('mask control support')
    return ra,dec,flags,valid


def query(tab,ra,dec,delta,required):
    """Nearest two distinct centers. Native centers are always failed pixels."""
    if required:
        tab=tab[tab.required].reset_index(drop=True)
    u=((21600.-tab.x.to_numpy()-delta)/120.)%360.
    v=(tab.y.to_numpy()+delta-7560.)/120.
    tree=cKDTree(o.rb.xyz(u,v))
    chord,j=tree.query(o.rb.xyz(ra.ravel(),dec.ravel()),k=2,workers=3)
    z=j[:,0].reshape(ra.shape)
    dist=d.arcsec(chord).reshape(*ra.shape,2)
    native=abs(o.geo.vector(ra,dec,u[z]+delta/120.,v[z]-delta/120.))*60.
    direct=abs(o.geo.vector(ra,dec,u[z],v[z]))*60.
    np.testing.assert_allclose(dist[...,0],direct,atol=1.e-7,rtol=0.)
    if not np.all(native<=dist[...,0]+30.*delta*np.sqrt(2.)+1.e-7):
        raise ArithmeticError('translation')
    return dict(distance=dist[...,0],second=dist[...,1],native=native,
                A=tab.A.to_numpy()[z],single=tab.single.to_numpy()[z],
                required=tab.required.to_numpy()[z])


def partition(info,radius,valid,failed):
    match=info['distance']<=radius
    if np.any(match&valid&~failed) or np.any(info['native'][match]>=3.7*60.):
        raise ArithmeticError('proximity must imply rejection')
    other=failed&~match
    a=info['A']
    single=info['single']
    counts={'fail':failed,'found':match,'rest':other,'A':match&a,'B':match&~a,
            'single':match&single,'multiple':match&~single,
            'several':match&(info['second']<=radius),'forced':match&info['required'],
            'single_A':match&single&a,'single_B':match&single&~a}
    return {k:z&valid for k,z in counts.items()}


def collapse(counts,valid):
    n=valid[:,1:].sum(axis=1)
    if np.any(n<2):
        raise ValueError('offset support')
    y={}
    for k,z in counts.items():
        on=z[:,0].astype(float)
        off=z[:,1:].sum(axis=1)/n
        y[k+'_source']=on
        y[k+'_control']=off
        y[k]=on-off
    return y


def estimate(row,y,scale):
    names=list(y)
    fit=q.regression(row.x,np.column_stack(list(y.values())),row.strata,s.region(row.ra,*scale))
    value=np.vstack([fit.value,fit.delete])
    for total,l,r in [('fail','found','rest'),('found','A','B'),('found','single','multiple'),
                     ('single','single_A','single_B')]:
        for suffix in ['','_source','_control']:
            i,j,k=[names.index(z+suffix) for z in (total,l,r)]
            np.testing.assert_allclose(value[:,i],value[:,j]+value[:,k],atol=1.e-10)
    return fit


def describe(tab,layer,z,row,meta,out):
    ra,dec,flags,valid=queries(z,row.index)
    failed=(flags&(4 if layer=='S' else 32))==0
    gap=-row.y[:,row.names.index(layer+'_gap')]
    old={}
    for case,(radius,delta,required) in CASES.items():
        key=delta,required
        if key not in old:
            old[key]=query(tab,ra,dec,delta,required)
        info=old[key]
        cnt=partition(info,radius,valid,failed)
        y=collapse(cnt,valid)
        np.testing.assert_allclose(y['fail'],gap,atol=1.e-14)
        data=dict(**meta,layer=layer,case=case,n=len(row.index))
        good=cnt['found']
        out['audit'].append(dict(**data,radius=radius,source=good[:,0].sum(),
              offset=good[:,1:].sum(),several=cnt['several'][:,0].sum(),
              failed=cnt['fail'][:,0].sum(),remaining=cnt['rest'][:,0].sum(),
              native_max=info['native'][good].max(initial=0.),
              median=np.median(info['distance'][good]) if good.any() else np.nan))
        for grid in a.GRID if case=='main' else a.GRID[:1]:
            fit=estimate(row,y,grid)
            for i,name in enumerate(y):
                rec=dict(**data,term=name,value=fit.value[i],se=fit.se[i],
                      min_delete=fit.delete[:,i].min(),max_delete=fit.delete[:,i].max())
                if grid==a.GRID[0]:
                    out['sites'].append(dict(**rec,mean=y[name].mean()))
                if case=='main' and name in ['found','fail','rest','A','B','single','multiple','several']:
                    out['site_grid'].append(dict(**rec,width=grid[0],offset=grid[1],regions=len(fit.parent)))


def run():
    sites=centers()
    out={k:[] for k in ['sites','audit','site_grid']}
    for area in d.AREAS:
        z,raw=d.collect(area)
        for band in ['original','faint']:
            row=(s.rows(z,raw,'main','mask') if band=='original' else
                 f.rows(z,raw,band,'main','mask'))
            for layer,tab in sites.items():
                describe(tab,layer,z,row,dict(area=area,band=band),out)
    t=pd.DataFrame(out['sites'])
    print(t[(t.case=='main')&t.term.isin(['found','rest','fail'])].to_string(index=False),flush=True)
    for key,rows in out.items():
        f.write(key,rows)


if __name__=='__main__':
    run()
