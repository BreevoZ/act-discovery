"""Translated ACT controls for linear and factorial photon products, holding X-ray data fixed."""
import argparse
import numpy as np
import pandas as pd
from .measure import read_sample,ring_data,load
from .fetch import ROOT,DERIVED
from .inference import weight,ratio_se,group_sum,random_sign_p
from .closure_checks import near_act
from .higher_analysis import data,angular_y
from .response_ratio import signal
from .aperture import y_moments
from .angular_null import ring_components,noise_ratio
from .null_sky import filters
from .null_sim import primary

KEYS=['y','cib4','tsznull']


def measure(a,key,bank='independent'):
    off=np.load(DERIVED/('independent_positions.npz' if bank=='independent' else 'offsets.npz'))
    assert np.array_equal(off['detuid'],a.DETUID)
    masks=off['ok']
    result=[]
    for j,(ra,dec,good) in enumerate(zip(off['ra'],off['dec'],masks)):
        b=a.loc[good]
        c=ring_data(key,ra[good],dec[good],b.theta.values,maximum=4)
        assert np.isfinite(c).all()
        y,v=y_moments(b,c)
        Y=angular_y(c)
        np.testing.assert_allclose(y,Y[:,1],atol=1.e-9)
        z=np.full((len(a),8),np.nan+0j)
        z[good]=np.column_stack((Y,v,ring_components(c)))
        result.append(z)
        if (j+1)%8==0:
            print(key,bank,j+1,len(masks),flush=True)
    valid=masks&~near_act(off['ra'],off['dec'],15,2*a.theta.values+5)
    np.savez(DERIVED/f'control_{bank}_{key}.npz',detuid=np.array(a.DETUID,dtype=str),moments=result,valid=valid,masks=masks)


def stats(q,w,block,mask,reference):
    """Averaged translated product on matched objects, plus a random-sky standard deviation."""
    sel=mask.sum(axis=0)>=8
    z=np.nanmean(np.where(mask[:,sel],q[:,sel],np.nan),axis=0)
    u=w[sel]
    v=block[sel]
    obs=reference[sel]
    rep=np.where(mask,np.nan_to_num(q),0.)@w/(mask@w)
    row=dict(n=sel.sum(),n_control=mask[:,sel].sum(),single_sd=rep.real.std(ddof=1))
    for key,p in [('real',z.real),('imag',z.imag),('target',obs.real),
                  ('paired',(obs-z).real),('paired_cross',(obs-z).imag)]:
        row[key],row[key+'_se']=ratio_se(p*u,u,v)
    row['p_control']=random_sign_p(group_sum(u*z.real,v),19999,2184)
    return row


def products(a,key,bank='independent'):
    sim=np.load(DERIVED/f'control_{bank}_{key}.npz')
    assert np.array_equal(sim['detuid'],a.DETUID)
    b,X,A,L,Y=data(a,key=key)
    d=signal(a,key=key).loc[b.index]
    idx=b.index
    c=sim['moments'][:,idx]
    w=weight(b)
    samples=[('YX'+str(m+1),c[:,:,m]*X[:,m].conj(),Y[:,m]*X[:,m].conj()) for m in range(4)]
    N,D=c[:,:,1]*d.B.values,c[:,:,4].real*d.A.values
    samples.extend([('D_num',N,d.N.values),('D_den',D,d.D.values),
                    ('D_unit',N-D,d.N.values-d.D.values)])
    rows=[]
    for cut in ['masks','valid']:
        mask=sim[cut][:,idx]
        for test,q,obs in samples:
            row=stats(q,w,b.block.values,mask,obs)
            rows.append(dict(bank=bank,key=key,cut=cut,test=test,**row))
    h=primary(a)
    s=np.load(DERIVED/'null_spins.npz')
    assert np.array_equal(h.DETUID,s['detuid']) and np.array_equal(h.index,s['ix'])
    norm=weight(h)/noise_ratio(h.delta.values)**2
    def values(sky):
        r=filters(s['X'],sky,h.delta.values,h.phi.values)
        return np.stack([r[j]['total']+1j*r[j]['cross'] for j in ['reference','null','delta_random','delta_opposite']])
    target=values(ring_components(load(key,a)[h.index]))
    ctrl=np.stack([values(q[h.index,5:]) for q in sim['moments']],axis=1)
    for cut in ['masks','valid']:
        for i,label in enumerate(['H_ref','H_aimed','H_random_change','H_opposite_change']):
            row=stats(ctrl[i],norm,h.block.values,sim[cut][:,h.index],target[i])
            rows.append(dict(bank=bank,key=key,cut=cut,test=label,**row))
    return rows


def main(reuse=False):
    a=read_sample()
    rows=[]
    for key in KEYS:
        for bank in ['independent','local'] if key=='y' else ['independent']:
            if not reuse:
                measure(a,key,bank)
            rows+=products(a,key,bank)
    out=pd.DataFrame(rows)
    out.to_csv(ROOT/'results/photon_controls.csv',index=False,float_format='%.10g')
    print(out[(out.key=='y')&(out.cut=='masks')][
        ['bank','test','n','real','real_se','p_control','target','target_se','paired','paired_se']].round(7).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reuse',action='store_true')
    main(p.parse_args().reuse)
