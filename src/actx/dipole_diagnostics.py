"""Z4a. Is the sign change an anisotropic, spectral or high-leverage effect?"""
from time import monotonic
import numpy as np
import pandas as pd
from . import gradients as g, dipole_regions as r
from .compact import write_csv

TENSOR=['diagonal','symmetric','rotated']
LOW_DIFF=['dG_B','dG_T','dG_dH']
GEO=['B','T','B_clip','B_unit',*TENSOR,*LOW_DIFF]


def radial(v,limit=None):
    size=abs(v)
    if limit is None:
        return v/np.where(size>0,size,1.)
    return v*np.divide(limit,size,out=np.ones_like(size),where=size>limit)


def fields(z,w):
    def get(k):
        return z[:,:,g.LABELS.index(k)].astype('c16')
    G=get('gT')
    GB=get('gB')
    H=get('B')
    T=get('T')
    def dot(a,b):
        return -(a.real*b.real+a.imag*b.imag)
    def clip(a):
        mean=r.pair(-w[:,1:],np.abs(a[:,1:])**2).mean()
        return radial(a,3*np.sqrt(mean))
    def paired(x):
        return r.pair(w,x)
    vals=dict(B=dot(G,H),T=dot(G,T),Y=dot(G,get('Y')),
              west=-G.real*H.real,north=-G.imag*H.imag,
              diagonal=-(G*H).real,symmetric=-(G*H).imag,
              rotated=(-G.conj()*H).imag,dG_B=dot(GB-G,H),dG_T=dot(GB-G,T),
              dG_dH=dot(GB-G,H-T),dH=dot(G,H-T),
              B_clip=dot(clip(G),clip(H)),G_clip=dot(clip(G),H),H_clip=dot(G,clip(H)),
              B_unit=dot(radial(G),radial(H)),G_power=abs(G)**2,H_power=abs(H)**2,
              T_power=abs(T)**2,dG_power=abs(GB-G)**2,dH_power=abs(H-T)**2)
    return {k:paired(v) for k,v in vals.items()}|dict(
            B_center=vals['B'][:,0],B_controls=r.pair(-w[:,1:],vals['B'][:,1:]))


def one(d,z):
    valid=r.eligible(d)
    w=r.weights(valid)
    values=fields(z,w)
    yield from r.reduce_frame(d,w,values)
    # Require both members of each offset pair. Keep the same centers only when supported.
    both=valid.copy()
    both[:,1:]=np.repeat(valid[:,1:].reshape(len(d),-1,2).all(axis=2),2,axis=1)
    ww=r.weights(both)
    a=ww[:,0]>0
    if a.sum()>=r.MIN:
        y=fields(z[a],ww[a])
        for row in r.reduce_frame(d.iloc[a],ww[a],y,r.CAPS):
            row['part']+='_symmetric'
            yield row


def diagnostics():
    start=monotonic()
    a=r.centers()
    rows=[]
    for j,(b,d) in enumerate(a.groupby('block')):
        z=r.chart(b,d)
        for ix in d.groupby('tracer').indices.values():
            rows.extend(one(d.iloc[ix],z[ix]))
        if (j+1)%50==0:
            print('gradient checks',j+1,round(monotonic()-start,2),flush=True)
    p=pd.DataFrame(rows)
    f=list(p.columns)[7:]
    assert f[0]=='B'
    base=p[p.part=='all'].sort_values(['survey','block'])
    truth=pd.read_csv(g.OUT/'gradient_cells.csv').sort_values(['survey','block'])
    for k in ['survey','block','n','controls']:
        np.testing.assert_array_equal(base[k],truth[k])
    for k in ['B','T','Y','rotated']:
        ref='rot_B' if k=='rotated' else k
        np.testing.assert_allclose(base[k],truth[ref],rtol=1.e-10,atol=1.e-10)
    np.testing.assert_allclose(p.B,p.west+p.north,atol=1.e-12)
    np.testing.assert_allclose(p.B,p.B_center-p.B_controls,atol=1.e-12)
    np.testing.assert_allclose(p.dG_B,p.dG_T+p.dG_dH,atol=1.e-12)
    out=pd.DataFrame(r.analyze(p,f,GEO))
    r.adjust(out,'tensor_spectral',TENSOR+LOW_DIFF)
    write_csv(g.OUT/'dipole_diagnostics.csv',out)
    write_csv(g.OUT/'dipole_regions.csv',p[p.part.isin(r.CAPS)])
    print(out[(out.survey=='elg')&(out.width==6)&(out.field=='B')][
          ['part','n','regions','value','se','t']].to_string(index=False))
    print('Smallest adjusted',out.holm.min())


if __name__=='__main__':
    diagnostics()
