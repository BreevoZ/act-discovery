"""R2. Discontinuity filters in projected physical radius, and radial profiles."""
from time import monotonic
import numpy as np
from .physical_pairs import sample,read,DERIVED,LIMIT
from .bridge_measure import atomic
from .exclusion import half_width

FILE=DERIVED/'physical_filter.npz'
EDGES=.1*np.arange(61,dtype=float)
SCAN=np.arange(1.25,5.501,.125)
BAND=[.2,.35,.5,.75,1.]


def kernel(x,h=.5):
    """Boundary intercept of a local line on the positive axis."""
    u=x/h
    return np.where((u>=0.)&(u<1.),(4.-6.*u)/h,0.)


def jump(r,D,edge,h=.5):
    """Right minus left. D is angular diameter distance. Use exact cap derivative."""
    assert edge>h and edge+h<=LIMIT
    z=r-edge
    scale=2*np.pi*D*np.sin(r/D)
    return np.sign(np.where(z==0.,1.,z))*kernel(abs(z),h)/np.where(scale==0.,1.,scale)


def shell(r,D):
    """Area of [0,r] at angular diameter distance D."""
    return 4*np.pi*(D*np.sin(.5*r/D))**2


def profile(i,r,w,D):
    n=len(D)
    valid=(r<EDGES[-1])
    j=np.searchsorted(EDGES,r[valid],side='right')-1
    N=len(EDGES)-1
    b=np.bincount(i[valid].astype(np.int64)*N+j,weights=w[valid],minlength=n*N)
    return b.reshape(n,N)/np.diff(shell(EDGES,D[:,None]),axis=1)


def measure(a,p):
    n=len(a)
    i,r,u,g,W,D=[p[k] for k in ['i','r','u','g','w','D']]
    total=p['totals']
    weights={}
    for label,col,val in [('base',1,W),('raw',0,np.ones(len(W))),('deep',3,W*p['high']),
                          ('no_imaging',4,p['unweighted_sys'])]:
        weights[label]=val*np.where(g==0,1.,-total[0,col]/total[1,col])
    assert np.isin(g,[0,1]).all()
    near=abs(u)<.05
    adopted=half_width(a.z.values)/(1.+a.z.values)
    masks={'primary':near,'inner':abs(u)<.025,'outer':(abs(u)>=.025)&near,'distant':abs(u)>=.08,
           'front':near&(u<0.),'back':near&(u>=0.),'random':near&(g==1),'slice':abs(u)<adopted[i]}
    hist={}
    out={}
    for k,m in masks.items():
        J=i[m]
        R=r[m]
        T=D[J]
        w=weights['base'][m]
        if k in ('primary','distant','inner','random','front','back'):
            hist[k]=profile(J,R,w,D)
        for edge,sign in [(2.,1.),(4.,-1.)]:
            q=abs(R-edge)<.5
            K=jump(R[q],T[q],edge)
            out[f'{k}_{int(edge)}']=np.bincount(J[q],weights=sign*w[q]*K,minlength=n)
            if k=='primary':
                for label in ['raw','deep','no_imaging']:
                    out[f'{label}_{int(edge)}']=np.bincount(J[q],weights=sign*weights[label][m][q]*K,minlength=n)
                for h in BAND:
                    sub=abs(R-edge)<h
                    b=jump(R[sub],T[sub],edge,h)
                    out[f'band{int(h*100)}_{int(edge)}']=np.bincount(J[sub],weights=sign*w[sub]*b,minlength=n)
        if k=='primary':
            for e in SCAN:
                q=abs(R-e)<.5
                out['scan_%04d'%round(1000*e)]=np.bincount(J[q],weights=w[q]*jump(R[q],T[q],e),minlength=n)
    for k in [x[:-2] for x in out if x.endswith('_2')]:
        out[k+'_avg']=.5*(out[k+'_2']+out[k+'_4'])
    for k in ('2','4','avg'):
        for one,two in [('inner','outer'),('front','back')]:
            np.testing.assert_allclose(out[one+'_'+k]+out[two+'_'+k],out['primary_'+k],atol=1.e-12)
        np.testing.assert_allclose(out['primary_'+k],out['band50_'+k],atol=1.e-12)
    return out,hist


def main():
    start=monotonic()
    a=sample()
    tot=0
    for j,(b,p) in enumerate(read(a)):
        t,h=measure(b,p)
        if j==0:
            cols=list(t)
            data=np.empty((len(a),len(t)))
            prof={k:np.empty((len(a),v.shape[1])) for k,v in h.items()}
        sl=b.index.values
        data[sl]=np.column_stack([t[k] for k in cols])
        for k,v in h.items():
            prof[k][sl]=v
        tot+=len(b)
        if j%4==0:
            print(tot,'targets',round(monotonic()-start,1),flush=True)
    assert tot==len(a)
    atomic(FILE,ids=a.id.values,edges=EDGES,fields=data,cols=np.array(cols),**prof)
    print('finished',round(monotonic()-start,1))


if __name__=='__main__':
    main()
