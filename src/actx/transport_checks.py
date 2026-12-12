"""Robustness and matched examples of two-threshold inequalities."""
import numpy as np
import pandas as pd
from .transport import OUT,family,assemble,inputs,stats
from .pivotal import masks,apply,analyze,result
from .pivotal_analysis import selections
from .pivotal_pairs import inputs as raw
from .edge_mock import P,I,O,Ni,No,Ri,Ro


def choices():
    cuts=family()
    # Diagnostic cuts selected after seeing the maximum for each shift.
    cases=[(6,16,3),(9,10,5),(15,10,7),(15,10,10),(6,20,2),(6,10,0)]
    idx=[cuts.index[(cuts.n==n)&(cuts.L==l)&(cuts.m==1)&(cuts.model=='gain')&(cuts.amount==d)].item()
         for n,l,d in cases]
    return cuts.loc[idx].reset_index(drop=True)


def direct(a,q,cuts):
    for name,r in q.items():
        df,_=assemble(a,{name:r},cuts,minimum=10)
        k=selections(a,name,6)
        for row in df.itertuples():
            i=(a.Ngal.values>=row.n_in)&(a.richness.values>=row.L_in)
            o=(a.Ngal.values>=row.n)&(a.richness.values>=row.L)
            v=analyze(a,np.column_stack([i*r[:,0],o*r[:,1]]),k)
            z=result(v,[row.sign,-row.sign])
            np.testing.assert_allclose([row.estimate,row.se],[z['estimate'],z['se']],atol=1.e-12)


def robustness(a,q,p):
    cuts=choices()
    direct(a,q,cuts)
    b=masks(a,p)
    out=[]
    def run(label,data=q,**kw):
        df,_=assemble(a,data,cuts,minimum=500,**kw)
        df['variant']=label
        out.append(df)
    run('base')
    run('wide',width=12.)
    run('shift',offset=3.)
    for key,opt in [('raw',dict(variant='raw')),('deep',dict(variant='deep')),
                    ('narrow',dict(h=.10)),('h0.15',dict(h=.15)),('h0.25',dict(h=.25)),
                    ('quadratic',dict(order=2)),('donut',dict(donut=.005))]:
        run(key,{name:apply(p,b[name],**opt) for name in q})
    for label,mask in [('strict',a.ratio<=.7),('photo',a.spec==0),('spec',a.spec==1),
                       ('low_z',a.z<=.70),('high_z',a.z>.70),('i',a.source==1),
                       ('no_i',a.source==2),('north',a.dec>=20.),('south',a.dec<20.),
                       ('matched',a.match)]:
        run(label,subset=mask.values)
    return pd.concat(out,ignore_index=True)


def selection_bound(p,cin,cout,rin,rout,inside,outside,cuts):
    ii=np.asarray(inside)[:,None]&(np.asarray(cin)[:,None]>=cuts.n_in.values)&(np.asarray(rin)[:,None]>=cuts.L_in.values)
    oo=np.asarray(outside)[:,None]&(np.asarray(cout)[:,None]>=cuts.n.values)&(np.asarray(rout)[:,None]>=cuts.L.values)
    return (np.asarray(p,dtype=float)@(ii.astype(float)-oo))*cuts.sign.values


def mock():
    from numpy.polynomial.legendre import leggauss
    from .radial_filter import kernel
    cuts=family()
    out=[]
    for i,rx,tag in [(I,Ri,'baseline'),(I,Ri+2.*(Ni>No),'boosted')]:
        # Only surviving inside values change in the boosted example.
        v=selection_bound(P,Ni,No,rx,Ro,i,O,cuts)
        m=cuts.m.values
        ok=((m>=1)&(cuts.model=='gain')&(cuts.amount>=np.max(rx-Ro)))|(cuts.model=='loss')
        assert (v[ok]<=1.e-12).all()
        # Smooth curvature induces finite-h errors. Use common densities on both sides.
        d,w=leggauss(24)
        for h in [.2,.1,.05]:
            x=(d+1.)*h/2.
            weight=w*h/2.*kernel(x,h)
            for c in [0.,4.,15.]:
                def slope(z):
                    return 1.+.8*z+2.*z*z+c*z**3
                vin=selection_bound(P,Ni,No,rx,Ro,i,np.zeros_like(O),cuts)
                vout=v-vin
                f=weight@slope(-x)*vin+weight@slope(x)*vout
                out.append(dict(sample=tag,true_max=np.max(v[ok]),required=np.max(rx-Ro),h=h,cubic=c,
                                max_observed=np.max(f[ok]),max_bias=np.max((f-v)[ok])))
    return pd.DataFrame(out)


if __name__=='__main__':
    a,q=inputs()
    b,p=raw()
    np.testing.assert_equal(a.id.values,b.id.values)
    df=robustness(a,q,p)
    df.to_csv(OUT/'transport_checks.csv',index=False,float_format='%.12g')
    z=df[df.window=='primary']
    print(z.pivot_table(index='variant',columns='amount',values='t').round(3).to_string())
    w=mock()
    w.to_csv(OUT/'transport_toy.csv',index=False,float_format='%.12g')
    print(w.iloc[:9].round(7).to_string(index=False))
