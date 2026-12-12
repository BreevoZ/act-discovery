"""L2. Apply the spherical hole-supported filter to the optical third-point field."""
import numpy as np
import pandas as pd
from .bridge_measure import pairs,atomic
from .bridge_neighbors import load_thirds,unique_indices
from .bridge_stats import stats,group_sum
from .exclusion import arcmin_mpc
from .geometry import ARCMIN,vector
from .surroundings import wh_table
from .third_field import selections
from .fetch import DERIVED,ROOT
from .gated import evaluate,chord2
from .two_center import evaluate as reference


def coordinates(p,w,i,j):
    """Compute exclusion scales independent of third-object angular position."""
    c=p.sep.values[i]*(.5*ARCMIN)
    h=2*np.sin(c)
    z=vector(p.ra.values[i],p.dec.values[i],w.ra.values[j],w.dec.values[j])
    r=abs(z)*ARCMIN
    s=(2*np.sin(r*.5)/h)**2
    phi=np.angle(z)-p.phi.values[i]
    x=np.sin(r)*np.cos(phi)/h
    y=np.sin(r)*np.sin(phi)/h
    radii=[]
    for suffix in ['a','b']:
        k=pd.Index(w.id).get_indexer(p['id'+suffix].values)
        if np.any(k<0):
            raise ValueError('Unknown endpoint')
        a=np.maximum(w.r500.values[k[i]],w.r500.values[j])
        mid=.5*(p['z'+suffix].values[i]+w.z.values[j])
        radii.append(a*arcmin_mpc(mid)/p.sep.values[i])
    return (s,x,y,c,*radii)


def measures(p,i,geom,factor=1.55,limit=.3,axis=False,finish=.48,max_order=3):
    s,x,y,c,a,b=geom
    h1,h2=a*factor,b*factor
    allowed=np.maximum(h1,h2)<=limit
    base=.5/(1+np.cos(c))+np.cos(c)*s
    valid=(base+x>=chord2(c,h1))&(base-x>=chord2(c,h2))
    codes=['all','eligible','cut_only','gated','odd']
    out={key:np.zeros((len(p),max_order)) for key in codes}
    m=allowed
    for order in range(1,max_order+1):
        v=reference(s,x*x,4*np.sin(c)**2,np.cos(c)**2,p=order,axis=axis)
        u=np.zeros(len(i))
        j=np.flatnonzero(m)
        for start in range(0,len(j),30000):
            k=j[start:start+30000]
            u[k]=evaluate(s[k],x[k],c[k],h1[k],h2[k],order,finish,axis)
        np.testing.assert_allclose(u[~valid],0.,atol=1.e-13)
        for key,value in zip(codes,[v,v*m,v*m*valid,u,u*y]):
            out[key][:,order-1]=np.bincount(i,value,minlength=len(p))
    return out,allowed,valid


def main():
    p=pairs()
    w=wh_table()
    i,j,xy=load_thirds(p,w,'spec')
    sel=selections(p,w,i,j)
    use=sel['associated_spec']
    a,b=i[use],j[use]
    geom=coordinates(p,w,a,b)
    print('Spectroscopic compatible points',len(a),flush=True)
    table=[]
    scores={}
    def add(v,tag,variant='nominal',axis=False,eta=(3.,6.),**kw):
        t,s=stats(p,v,tag,eta=eta,**kw)
        t=t.assign(test=variant,eta_low=eta[0],eta_high=eta[1],axis=axis)
        table.append(t)
        return t,s
    store={}
    for axis in [False,True]:
        data,allowed,valid=measures(p,a,geom,axis=axis)
        if not axis:
            with np.load(DERIVED/'third_fields.npz') as z:
                np.testing.assert_allclose(z['associated_spec'],data['all'],atol=2.e-12)
            store=data
            print('Within bound',allowed.sum(),'inside veto',(allowed&~valid).sum(),flush=True)
        for eta in [(3.,6.),(1.,4.),(4.,6.),(3.,4.)]:
            for name,v in data.items():
                t,s=add(v,name,axis=axis,eta=eta)
                if not axis and eta==(3.,6.):
                    scores[name]=group_sum(s['score'],s['block'])
                    if name=='gated':
                        add(v,name,'bootstrap',axis=axis,eta=eta,full=True)
            add(data['gated']-data['eligible'],'change',axis=axis,eta=eta)
        for name,kw in [('equal',dict(equal=True)),('block12',dict(width=12.)),
                        ('dense',dict(method='dense')),('low_z',dict(sel=p.z<.35)),
                        ('high_z',dict(sel=p.z>=.35)),('narrow',dict(upper=750.)),
                        ('south',dict(sel=p.dec<0)),('north',dict(sel=p.dec>=0)),
                        ("disjoint",{})]:
            if name=='disjoint':
                # The original fixed disjoint cut only covers eta <= 4. Recompute for the new support.
                ok=p.eta.between(3.,6.).values&((abs(p.dv.values)<1500.)|(abs(p.dv.values)>=6000.))
                flag=np.zeros(len(p),bool)
                flag[ok]=unique_indices(p[ok])
                kw=dict(sel=flag)
            add(data['gated'],'gated',name,axis=axis,**kw)
    for name,kwargs in [('more_space',dict(factor=1.75)),('wider_holes',dict(limit=.35)),
                        ('smaller_holes',dict(limit=.25)),('other_taper',dict(finish=.45))]:
        data,_,_=measures(p,a,geom,**kwargs)
        add(data['gated'],'gated',name)
        add(data['eligible'],'eligible',name)
    # Distant spectroscopic objects. Only first order for this null test.
    u=sel['unrelated']&(w.spec.values[j]==1)
    geom=coordinates(p,w,i[u],j[u])
    other,_,_=measures(p,i[u],geom,max_order=1)
    add(other['gated'],'gated','unrelated_spec')
    tab=pd.concat(table,ignore_index=True)
    tab.to_csv(ROOT/'results/gated_field.csv',index=False,float_format='%.11g')
    atomic(DERIVED/'gated_spec.npz',ida=p.ida.values,idb=p.idb.values,**store)
    key=[f'{k}_{n+1}' for k in scores for n in range(3)]
    z=np.column_stack(list(scores.values()))
    pd.DataFrame(z.T@z*len(z)/(len(z)-1),columns=key,index=key).to_csv(ROOT/'results/gated_covariance.csv',float_format='%.10g')
    cols=['axis','variant','order','difference','se','p']
    print(tab[(tab.test=='nominal')&(tab.eta_low==3)&(tab.eta_high==6)&(tab.order!=2)][cols].round(8).to_string(index=False))


if __name__=='__main__':
    main()
