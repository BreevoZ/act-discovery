"""Apply exact two-center filters to the point field of further optical groups."""
import numpy as np
import pandas as pd
from .bridge_measure import pairs
from .bridge_neighbors import load_thirds,read
from .bridge_pairs import LIGHT
from .surroundings import wh_table
from .bridge_stats import stats,holm
from .two_center import evaluate
from .geometry import ARCMIN,vector
from .fetch import ROOT,DERIVED


def field(p,w,i,j,fac=2.,rotation=0.,axis=False):
    """Use catalog positions in double precision after retaining only in-cap objects."""
    out=np.empty((len(i),3))
    transverse=np.empty(len(i))
    for start in range(0,len(i),30000):
        idx=slice(start,start+30000)
        a,b=i[idx],j[idx]
        z=vector(p.ra.values[a],p.dec.values[a],w.ra.values[b],w.dec.values[b])
        c=p.sep.values[a]*ARCMIN/2
        h=2*np.sin(c*fac/2)
        r=abs(z)*ARCMIN
        phi=np.angle(z)-p.phi.values[a]-rotation
        x=np.sin(r)*np.cos(phi)/h
        transverse[idx]=np.sin(r)*np.sin(phi)/h
        s=(2*np.sin(.5*r)/h)**2
        for k in range(3):
            out[idx,k]=evaluate(s,x*x,h*h,(h/(2*np.tan(c)))**2,k+1,axis=axis)
    return out,transverse


def reduce(i,field,coefficient,n):
    return np.column_stack([np.bincount(i,v*coefficient,minlength=n) for v in field.T])


def selections(p,w,i,j):
    a,b=np.log1p(p.za.values[i]),np.log1p(p.zb.values[i])
    z=np.log1p(w.z.values[j])
    spec=w.spec.values[j].astype(bool)
    ds=np.minimum(abs(z-a),abs(z-b))
    mid=abs(z-.5*(a+b))
    all_near=ds<np.where(spec,1500/LIGHT,.025)
    sel={'associated_spec':all_near&spec,'associated':all_near,'associated_photo':all_near&~spec,
         'common_spec':spec&(mid<1500/LIGHT),'common_wide':spec&(mid<7500/LIGHT),
         'projected_all':np.ones(len(i),bool),'unrelated':ds>.06,
         'weighted':all_near*np.minimum(w.mass.values[j],3.),
         'lowmass':all_near&(w.mass.values[j]<1.5),'highmass':all_near&(w.mass.values[j]>=1.5)}
    return sel


def main():
    p=pairs()
    tags=read(p)
    w=wh_table()
    i,j,xy=load_thirds(p,w,'spec')
    assert np.max(abs(xy))<1.000001
    sel=selections(p,w,i,j)
    print('Accepted third objects',sel['associated_spec'].sum(),flush=True)
    rows=[]
    def add(v,name,**kwargs):
        t,_=stats(p,v,name,**kwargs)
        if name=='associated_spec':
            t.loc[[0,2],'holm_2']=holm(t.p.values[[0,2]])
        rows.append(t)
    # Computing the unfiltered position statistics for unrelated redshifts
    # requires evaluating all 6 million entries. The repeated controls below
    # only need the much smaller velocity-associated list.
    values,y=field(p,w,i,j)
    print('Point responses ready',flush=True)
    store={}
    for name,u in sel.items():
        z=reduce(i,values,u,len(p))
        add(z,name,full=name=='associated_spec')
        store[name]=z
    use=sel['associated_spec']
    u=store['associated_spec']
    add(reduce(i,values,use*y,len(p)),'odd')
    for name,args in [('regroup',{'method':'dense'}),('equal',{'equal':True}),('block12',{'width':12}),
                      ('all_eta',{'eta':(1.,6.)}),('large_eta',{'eta':(4.,6.)}),
                      ('disjoint',{'sel':tags.disjoint}),('narrow_v',{'upper':750.}),
                      ('low_z',{'sel':p.z<.35}),('high_z',{'sel':p.z>=.35}),
                      ('low_mass',{'sel':p.massa<2}),('high_mass',{'sel':p.massa>=2}),
                      ('north',{'sel':p.dec>=0}),('south',{'sel':p.dec<0})]:
        add(u,name,**args)
    for label,fac,angle in [('three_quarters',1.5,0.),('half',1.,0.),('rotated',2.,np.pi/2)]:
        v,_=field(p,w,i[use],j[use],fac=fac,rotation=angle)
        add(reduce(i[use],v,np.ones(use.sum()),len(p)),label)
    np.savez(DERIVED/'third_fields.npz',ida=p.ida.values,idb=p.idb.values,**store)
    out=pd.concat(rows)
    out.to_csv(ROOT/'results/optical_three_point.csv',index=False,float_format='%.10g')
    print(out.iloc[:3].T.to_string())
    print(out[out.order==1][['variant','near','far','difference','se','p']].round(7).to_string(index=False))


if __name__=='__main__':
    main()
