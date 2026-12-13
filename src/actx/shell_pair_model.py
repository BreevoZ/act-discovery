"""Z21. Pair-product direction from two radial selection factors."""
import numpy as np

TERMS=['oo','ee','raw','same','distinct','single','linear_pair','pair','missing',
       'weight','saturated','opposite','opposite_abs','pair_abs','one_field']
FORECAST=['single','linear_pair','pair','one_field']


def radial(counts,ridge=50.):
    """Count ratio by combination. Derivatives for a change in area multiplicity."""
    if (counts.ndim<3 or counts.shape[-1]!=2 or (counts<0.).any() or
            not np.isfinite(counts).all() or not ridge>0.):
        raise ValueError('prevalence input')
    total=counts.sum(axis=-1).astype(float)
    diff=counts[...,0].astype(float)-counts[...,1]
    den=total.sum(axis=0)+ridge
    mu=diff.sum(axis=0)/den
    gradient=(diff-total*mu)/den
    return mu,gradient


def prediction(counts,mu,support=None,batch=256):
    """Return per-target calibration terms and derivatives wrt external imbalance.

    The first axis indexes targets. Other group and absolute-bin axes are flattened.
    Equal and opposite saturated signs are unidentifiable. Set that pair factor
    to zero and flag. Saturation is prohibited for the northern forecast.
    """
    if (mu.ndim<2 or counts.shape!=(*mu.shape,2,3) or batch<1
            or not np.isfinite(counts).all() or not np.isfinite(mu).all() or (abs(mu)>1).any()):
        raise ValueError('shape or probability')
    n=len(mu)
    m,L,Q=[counts[...,i].reshape(n,-1,2) for i in range(3)]
    if np.any((Q<0)|(m<0)|(m*Q+1.e-8*(1.+m*Q)<L**2)):
        raise ValueError('sample moments')
    u=mu.reshape(n,-1)
    raw=L.sum(axis=1)
    odd=raw[:,0]-raw[:,1]
    even=raw.sum(axis=1)
    same=(Q[:,:,0]-Q[:,:,1]).sum(axis=1)
    weight=m.sum(axis=-1)
    missing=np.zeros(n)
    if support is not None:
        if support.shape!=mu.shape:
            raise ValueError('support')
        missing=((support.reshape(n,-1)==0)*weight).sum(axis=1)
    sat=((abs(u)==1.)*weight).sum(axis=1)
    D=Q.sum(axis=-1)
    g0=D
    # Sum of the same-side ordered-pair matrix along its second leg.
    g1=(L*raw[:,None,:]).sum(axis=-1)-D
    g2=np.empty_like(D)
    model=np.zeros(n)
    size=np.zeros(n)
    void=np.zeros(n)
    bad=np.zeros(n)
    ix=np.arange(u.shape[1])
    for start in range(0,n,batch):
        s=slice(start,start+batch)
        v=u[s]
        P=L[s]@L[s].transpose(0,2,1)
        P[:,ix,ix]-=D[s]
        den=1.+v[:,:,None]*v[:,None,:]
        numerator=v[:,:,None]+v[:,None,:]
        ok=den>0.
        w=np.divide(P,den,out=np.zeros_like(P),where=ok)
        model[s]=np.einsum('bij,bij->b',w,numerator)
        grad=np.divide(w,den,out=np.zeros_like(w),where=ok)
        g2[s]=2.*np.einsum('bij,bj->bi',grad,1.-v**2)
        size[s]=abs(P).sum(axis=(1,2))
        void[s]=np.where(ok,0.,abs(P)).sum(axis=(1,2))
        bad[s]=(~ok).sum(axis=(1,2))
    single=(u*D).sum(axis=1)
    naive=(u*g1).sum(axis=1)
    g3=even[:,None]*L.sum(axis=2)
    first=(u*g3).sum(axis=1)
    data=np.column_stack([odd**2,even**2,odd*even,same,odd*even-same,single,naive,model,
                          missing,weight.sum(axis=1),sat,bad,void,size,first])
    deriv=np.stack([g0,g1,g2,g3],axis=1).reshape(n,4,*mu.shape[1:])
    if not (np.isfinite(deriv).all() and np.isfinite(data).all()):
        raise ArithmeticError('forecast')
    return data,deriv
