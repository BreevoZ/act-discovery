"""Unclustered, additive radial and bridge tests of the two-hole aperture."""
import numpy as np
import pandas as pd
from scipy.special import roots_legendre
from .gated import evaluate
from .two_center import flat
from .fetch import ROOT


def nodes(left,right,end=.48,nr=24,na=36):
    """Planar unit disk with holes around x=±.5, split at all taper boundaries."""
    z,w=roots_legendre(nr)
    u,t=roots_legendre(na)
    edges=np.unique([0.,1.]+[.5+k*g for g in [left,right,end] for k in [-1,1]])
    mid=.5*(edges[:-1]+edges[1:])
    length=.5*np.diff(edges)
    radius=(mid[:,None]+length[:,None]*np.sin(.5*np.pi*z)).ravel()
    weight=(length[:,None]*np.cos(.5*np.pi*z)*w*np.pi/2).ravel()
    # Distances to left and right squared = r²+1/4 ± r cos φ.
    d=radius**2+.25
    angle=np.sort(np.arccos(np.clip(np.stack([(h*h-d)/(s*radius) for h,s in
                                          [(left,1),(right,-1),(end,1),(end,-1)]]),-1,1)),axis=0)
    angles=np.vstack([np.zeros(len(d)),angle,np.full(len(d),np.pi)])
    obj=[]
    for a,b in zip(angles[:-1],angles[1:]):
        x=radius*np.cos((a+b)*.5)
        use=(b>a)&(d+x>left**2)&(d-x>right**2)
        phi=a[use,None]+.5*(b-a)[use,None]*(1+u)
        r=radius[use,None]
        # Reflection gives factor two for all even-in-y fields.
        area=(weight*(b-a))[use,None]*r*t
        obj.append(np.stack([r*np.cos(phi),r*np.sin(phi),area],axis=-1).reshape(-1,3))
    return np.concatenate(obj).T


def simulate(left,right,order=1,axis=False):
    x,y,w=nodes(left,right)
    np.testing.assert_allclose(w.sum(),np.pi*(1-left*left-right*right),atol=1.e-12)
    s=x*x+y*y
    masks=flat(x,y,.5,order,axis=axis)
    gated=evaluate(s,x,0.,left,right,order,axis=axis)
    r=s+.25+x
    t=s+.25-x
    radial=2*np.exp(-r/(2*.39**2))+np.exp(-t/(2*.33**2))
    central=np.exp(-s/(2*.16**2))
    bridge=np.exp(-y*y/(2*.1**2)-x*x/(2*.29**2))
    result=[]
    for k,label in [(masks,'cut_only'),(gated,'compensated')]:
        v=w*k
        row=dict(left=left,right=right,order=order,axis=axis,method=label,
                 uniform=v.sum(),radial=v@radial,midpoint=v@central,bridge=v@bridge,noise=np.sqrt(v@k))
        row['efficiency']=row['bridge']/row['noise']
        result.append(row)
        if label=='compensated':
            assert abs(row['uniform'])<1.e-10 and abs(row['radial'])<1.e-10
            if axis:
                assert abs(row['midpoint'])<1.e-10
    return result


def main():
    out=[]
    for i,j in [(.16,.16),(.19,.27),(.24,.24),(.30,.30)]:
        for p in [1,2,3]:
            for axis in [False,True]:
                out+=simulate(i,j,p,axis)
    tab=pd.DataFrame(out)
    tab.to_csv(ROOT/'results/gated_mock.csv',index=False,float_format='%.10g')
    print(tab[(tab.left==.19)&(tab.order==1)].round(8).to_string(index=False))


if __name__=='__main__':
    main()
