"""Response of a pressure dipole to translation, including anisotropic structure.

The radius is in units of R500. A velocity, gas mass or physical sloshing
interpretation is not implied by the name of the X-ray template.
"""
import numpy as np
from .inference import phase,weight,ratio_se
from .measure import R


def response(c, window, r=R):
    """D is a vector, represented by a complex scalar. R delta = U delta + V delta*.

    Weight v(r)=r sin²(pi (r-lo)/(hi-lo)) on [lo,hi], zero otherwise.
    A translation by delta creates a dipole equal to R delta to first order
    for any inversion-symmetric centered image. Integration by parts moves
    all derivatives to the radial weights.
    """
    lo,hi=window
    x=(r-lo)*np.pi/(hi-lo)
    a=(r>lo)&(r<hi)
    t=a*np.sin(x)**2
    v=r*t
    # Use differences of the weight at bin edges so a constant cancels exactly.
    edges=np.r_[r[0]-(r[1]-r[0])/2,(r[1:]+r[:-1])/2,r[-1]+(r[-1]-r[-2])/2]
    ve=edges*np.sin(np.pi*np.clip((edges-lo)/(hi-lo),0,1))**2
    dv=np.diff(ve)/np.diff(edges)
    D=(c[:,:,1]@v)/v.sum()
    U=(c[:,:,0].real@dv)/v.sum()
    V=(c[:,:,2]@(.5*dv-t))/v.sum()
    return D,U,V


def determinant_terms(c, inner=(0,.6), outer=(.6,1.6),r=R):
    """Isotropic, projected and tensor forms of the inner-outer dipole residual."""
    di,ui,vi=response(c,inner,r)
    do,uo,vo=response(c,outer,r)
    det=ui**2-np.abs(vi)**2
    adjoint=ui*di-vi*di.conj()
    return dict(inner=di,outer=do,ui=ui,uo=uo,vi=vi,vo=vo,
                scalar=ui*do-uo*di,
                tensor=det*do-(uo*adjoint+vo*adjoint.conj()))


def external_weight(df, power):
    # Cap the effect of very massive systems without using the y-map amplitude.
    e2=.3*(1+df.BEST_Z.to_numpy())**3+.7
    return weight(df)/np.maximum(1,df.M500.to_numpy()*e2/30)**(power-1)


def explore():
    from .measure import read_sample,load
    df=read_sample()
    use=~df.holdout
    a=df.loc[use]
    p=phase(a,'SLOSH')
    for key in ['y','cib','y_detect']:
        c=load(key,df)[use]
        for inside,outside in [((0,.6),(.6,1.6)), ((0,.5),(.5,1.3)), ((0,.8),(.8,2)), ((0,.6),(.8,2))]:
            terms=determinant_terms(c,inside,outside)
            print(key, inside,outside)
            for k,order,d in [('inner',1,terms['ui']),('outer',1,terms['uo']),('scalar',2,terms['ui']*terms['uo']),('tensor',3,(terms['ui']**2-abs(terms['vi'])**2)*terms['uo'])]:
                z=terms[k]*p.conj()
                w=external_weight(a,order)
                mu,se=ratio_se(w*z.real,w,a.block)
                b,sb=ratio_se(w*z.imag,w,a.block)
                print(f'{k} {mu:.4f} ± {se:.4f} S/N {mu/se:.2f} B {b/sb:.2f} effective ratio {mu/np.average(d,weights=w):.4f}')
if __name__=='__main__':
    explore()
