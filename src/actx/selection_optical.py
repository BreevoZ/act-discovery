"""Z5b. Compare optical projection by angular scale, priority conditions and redshift."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import selection_counts as sc, dipole_regions as r
from .compact import write_csv
from .inference import holm
from .geometry import ARCMIN

OUT=r.g.OUT
GROUPS={'lrg_l':(0,4,6),'lrg_h':(0,9,11),'elg_h':(1,12,16)}
PRIMARY=[('lrg_l','eboss'),('lrg_h','cmass'),('elg_h','eboss'),('elg_h','cmass')]
WINDOWS={'nominal':(3,10,15,24),'wide':(3,10,24,36),'inner':(1,3,15,24),
              'sub':(0,1,15,24),'close':(3,5,15,24),'mid':(5,7,15,24),
              'outer':(7,10,15,24),'beyond':(10,15,24,36),'far':(15,24,30,36)}
TESTS=['unit','published','change','exact','local']
VARIANTS=['all','unweighted_ref','coverage','shallow','deep','ngc','sgc']


def area(lo,hi):
    return 4*np.pi*(np.sin(hi*ARCMIN/2.)**2-np.sin(lo*ARCMIN/2.)**2)


def totals(x,edges,window):
    lo,hi,outer,end=window
    def value(a,b):
        l,k=np.searchsorted(edges,[a,b])
        if edges[l]!=a or edges[k]!=b or k<=l:
            raise ValueError('bad radius')
        return x[:,:,l:k].sum(axis=2)
    ref=value(outer,end)*area(lo,hi)/area(outer,end)
    return value(lo,hi)-ref,ref[:,0]


def value(M):
    n,w,A,T,U,V=M.T
    u=T/A
    p=U*n/(A*w)
    delta=V/A
    return np.column_stack([u,p,p-u,delta,u+delta])


def ratio(x):
    """Columns N, sum weight, reference, unit, published and within numerator."""
    total=x.sum(axis=0)
    n,w,A,T,U,V=total
    if n<=0 or w<=0 or A<=0:
        raise ValueError('unsupported denominator')
    y=value(total[None,:])[0]
    dn,dw,da,dt,du,dv=x.T
    u=(dt-y[0]*da)/A
    p=du*n/(A*w)+y[1]*(dn/n-dw/w-da/A)
    d=(dv-y[3]*da)/A
    S=np.column_stack([u,p,p-u,d,u+d])
    np.testing.assert_allclose(S.sum(axis=0),0.,atol=1.e-10)
    return y,S,value(total-x)


def group(labels,exposure,sums,selection,variant):
    t,lo,hi=selection
    survey,k,blocks,north,deep=labels.T
    ok=(survey==t)&(k>=lo)&(k<hi)
    if variant in ['deep','shallow']:
        ok&=deep==int(variant=='deep')
    if variant in ['ngc','sgc']:
        ok&=north==int(variant=='ngc')
    b,q=np.unique(blocks[ok],return_inverse=True)
    v=np.zeros((len(b),3))
    np.add.at(v,q,exposure[ok])
    u=sums[ok,:,:,int(variant=='unweighted_ref')]
    a=np.zeros((len(b),*u.shape[1:]))
    np.add.at(a,q,u)
    np.testing.assert_allclose(v[:,2],0.,atol=1.e-7)
    good=v[:,0]>=300
    if variant=='coverage':
        # Sensitivity only. Mean density in 24-36 arcmin above 1/2 the median of supported cells.
        density=a[:,0,-2:].sum(axis=1)/v[:,0]
        if np.any(good&(density>0)):
            good&=density>.5*np.median(density[good&(density>0)])
    return b[good],v[good],a[good]


def all_rows(key,base,profiles=True):
    labels,exposure,sums=(base[k] for k in ['labels','exposure','sums'])
    edges=base['edges']
    np.testing.assert_array_equal(edges,sc.sr.EDGES)
    samples=GROUPS.copy()
    if profiles:
        for t,tag in enumerate(['lrg','elg']):
            for k in np.unique(labels[labels[:,0]==t,1]):
                samples[f'{tag}_{k:02d}']=(t,k,k+1)
    for name,sel in samples.items():
        test=(name,key) in PRIMARY
        for ver in (VARIANTS if name in GROUPS else ['all']):
            b,v,a=group(labels,exposure,sums,sel,ver)
            if len(b)<3:
                continue
            for label,win in WINDOWS.items():
                if label!='nominal' and (name not in GROUPS or ver!='all'):
                    continue
                x,A=totals(a,edges,win)
                if np.sum(A>0)<4:
                    continue
                y,h,j=ratio(np.column_stack([v[:,:2],A,x]))
                info=dict(center=name,reference=key,variant=ver,window=label,centers=int(v[:,0].sum()),
                      supported=int((A>0).sum()),control=A.sum(),inner_lo=win[0],inner_hi=win[1],
                      comp_lo=win[2],comp_hi=win[3])
                primary_case=test and ver=='all' and label=='nominal'
                for row in r.measure(info,TESTS,y,h,b,j,geographic=primary_case):
                    yield 'summary',row
                if primary_case:
                    for i,block in enumerate(b):
                        yield 'score',dict(center=name,reference=key,block=int(block),
                             n=int(v[i,0]),ref=A[i],**dict(zip(TESTS,h[i])))


def main():
    sc.run()
    outputs={'summary':[],'score':[]}
    for key in sc.TRACERS:
        with np.load(sc.FOLDER/(key+'.npz'),allow_pickle=False) as z:
            for kind,row in all_rows(key,z):
                outputs[kind].append(row)
    a=pd.DataFrame(outputs['summary'])
    ix=np.array([(u,v) in PRIMARY for u,v in zip(a.center,a.reference)])
    ix&=(a.window=='nominal')&(a.variant=='all')&(a.width==6)
    m=ix&(a.field=='exact')
    f=ix&(a.field=='unit')&(a.center=='elg_h')
    assert m.sum()==4 and f.sum()==2
    a.loc[m,'family']='separated'
    a.loc[f,'family']='deficit'
    a.loc[m,'tail']=a.p[m]
    a.loc[f,'tail']=student.cdf(a.t[f],a.regions[f]-1)
    for mask in [m,f]:
        a.loc[mask,'holm']=holm(a.loc[mask,'tail'].values)
    print(a.loc[ix,['center','reference','centers','field','value','se','t','holm']].to_string(index=False))
    write_csv(OUT/'selection_optical.csv',a)
    write_csv(OUT/'selection_optical_scores.csv',pd.DataFrame(outputs['score']))


if __name__=='__main__':
    main()
