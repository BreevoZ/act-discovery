"""P3. Verify signed harmonics, forecast lensing noise and rotate on common support."""
from time import monotonic
import numpy as np
import pandas as pd
from .angular_fields import MAXIMUM,coefficients,apply,BANDS,BEAM,ARCMIN
from .angular_analysis import data,regress,cut,OUT,CORE
from .mark_window import cross,window,modes
from .mark_shifts import SHIFTS
from .lensing import taper,loc,path
from .index_test import minimum
from .fetch import DERIVED


def rotation(alm,b,maximum,bands,deg):
    """w @ f(R_z(deg) n), where b_lm=sum_i w_i conj(Y_lm(n_i))."""
    ell,mult=modes(maximum)
    start=np.cumsum(np.r_[0,np.arange(maximum+1,1,-1)])
    phase=np.exp(1j*np.deg2rad(deg)[:,None]*np.arange(maximum+1))
    terms=mult*b.conjugate()*alm
    out={}
    for k in bands:
        h=taper(k)
        f=np.pad(h,(0,maximum+1-len(h)))
        m=np.add.reduceat(terms*f[ell],start)
        out[k]=(phase@m).real
    return out


def power(aa,cap):
    return np.array([[cross(q,b,cap) for b in aa] for q in aa])


def check_noise(a,f):
    keys=['baseline','polonly','tonly','curl','diff_f150_f090']
    fit=regress(a,f)
    pos=loc(a.ra.values,a.dec.values)
    w=fit['w']
    cap=MAXIMUM
    aa=[window(u,pos,cap) for u in w.T]
    P=power(aa,cap)
    yy=coefficients('cib4',cap,True)[1]
    ell=np.arange(cap+1)
    beam=np.exp(-.5*ell*(ell+1)*(BEAM*ARCMIN)**2)
    output=[]
    for key in ['cib4']+keys:
        alm=coefficients(key,cap,True)[1] if key!='cib4' else yy
        raw=np.array([cross(u,alm,cap) for u in aa])
        if key!='cib4':
            table=np.loadtxt(path(key,'noise'))
            lmax=len(table)-1
            np.testing.assert_equal(table[:,0],np.arange(lmax+1))
            nl=table[:,1]
        for b in BANDS:
            z=key+'_'+b
            h=taper(b)
            B,C=cut(fit,[f.columns.get_loc(z)])
            measured=raw[:,:len(h)]@h
            np.testing.assert_allclose(measured,B[0],atol=5.e-10)
            if key=='cib4' or len(h)>len(nl):
                continue
            n=len(h)
            var=(h*beam[:n])**2*nl[:n]
            V=P[:,:,:n]@var
            i,j=(f.columns.get_loc(r+'_'+b) for r in ['cib4',key])
            D,U=cut(fit,[i,j])
            # Sensitivity only. Add the positive part of the difference, retaining empirical y-k cross terms.
            r,v=np.linalg.eigh(V-C)
            extra=(v*r.clip(min=0))@v.T
            U[2:,2:]+=extra
            r=minimum(D,U)
            output.append(dict(key=key,band=b,n=len(w),
                               M_emp=np.sqrt(C[0,0]),M_iso=np.sqrt(V[0,0]),
                               N_emp=np.sqrt(C[1,1]),N_iso=np.sqrt(V[1,1]),
                               corr_emp=C[0,1]/np.sqrt(C[0,0]*C[1,1]),
                               corr_iso=V[0,1]/np.sqrt(V[0,0]*V[1,1]),
                               q_inflated=r['q'],p_inflated=r['p']))
    return pd.DataFrame(output)


def common_sample(a):
    with np.load(DERIVED/'member_shifts.npz') as z:
        np.testing.assert_allclose(z['dirs'],SHIFTS)
        q=pd.Index(z['ids']).get_indexer(a.id)
        assert (q>=0).all()
        good=z['ok'][:,q].all(axis=0)
        assert good.sum()>len(a)/2
    return good


def shifted(a,f):
    """All shifted points must pass both masks. Use identical optical design throughout."""
    good=common_sample(a)
    a,f=a[good],f[good]
    keys=['cib4','baseline']
    cols=[k+'_'+b for k in keys for b in CORE]
    fit=regress(a,f[cols])
    d=np.r_[0.,SHIFTS]
    pos=loc(a.ra.values,a.dec.values)
    shifted_pos=loc((a.ra.values[None,:]+d[:,None]).ravel(),np.tile(a.dec.values,len(d)))
    direct={}
    rotated={}
    cap=MAXIMUM
    aa=[window(u,pos,cap) for u in fit['w'].T]
    print('common sample',len(a),flush=True)
    for k in keys:
        ell,alm=coefficients(k,cap,True)
        curves=[rotation(alm,u,cap,CORE,d) for u in aa]
        for b in CORE:
            z=k+'_'+b
            rotated[z]=np.column_stack([r[b] for r in curves])
            direct[z]=apply(ell,alm,b,shifted_pos).reshape(len(d),len(a))
            np.testing.assert_allclose(direct[z][0],f[z],atol=5.e-9)
            np.testing.assert_allclose(direct[z]@fit['w'],rotated[z],atol=5.e-10)
    out=[]
    for l,delta in enumerate(d):
        g=pd.DataFrame({k:v[l] for k,v in direct.items()})
        est=regress(a,g)
        for b in CORE:
            B,C=cut(est,[g.columns.get_loc(k+'_'+b) for k in keys])
            r=minimum(B,C)
            for j,k in enumerate(keys):
                x,y=B[j]
                u,v=np.sqrt(np.diag(C)).reshape(2,2)[j]
                out.append(dict(shift=delta,band=b,key=k,n=est['n'],blocks=est['blocks'],
                                logM=x,logM_se=u,M_t=x/u,logN=y,logN_se=v,N_t=y/v,
                                common_q=r['q'],common_p=r['p']))
    return pd.DataFrame(out)


def main():
    start=monotonic()
    a,f,_,_,_=data(['cib4','baseline','polonly','tonly','curl','diff_f150_f090'])
    out=check_noise(a,f)
    out.to_csv(OUT/'angular_noise.csv',index=False,float_format='%.12g')
    print(out[out.key=='baseline'].round(6).to_string(index=False),flush=True)
    frame=shifted(a,f)
    frame.to_csv(OUT/'angular_shifts.csv',index=False,float_format='%.12g')
    print(frame[frame['shift']!=0].groupby(['key','band'])[['M_t','N_t','common_q']].agg(['mean','min','max']).round(3))
    print(frame[frame['shift']==0].round(5).to_string(index=False))
    print('runtime',round(monotonic()-start,1))


if __name__=='__main__':
    main()
