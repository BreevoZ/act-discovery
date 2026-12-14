"""Z123b. Sharp-sided calibration bounds and constructive adversarial transfers."""
import numpy as np
from . import act_filter_stack_delete as d,act_filter_program as p

a,b,e,f,k,q,s=d.a,d.e.b,d.e,d.f,d.k,d.q,d.s
FACTOR=3
POINTS=241


def minimum(A,V,w,mode):
    """Minimize a ratio of weighted sums over a Cartesian product of sites."""
    if (np.any(A<=0.) or np.any(V<=0.) or A.shape!=V.shape or
        not np.all(w>0.) or not np.isclose(w.sum(),1.)):
        raise ValueError('positive response and weights required')
    if mode=='common':
        i=np.argmin((w@V)/(w@A))
        return (w@V[:,i])/(w@A[:,i]),np.full(len(w),i)
    if mode=='single':
        i,j=np.unravel_index(np.argmin(V/A),A.shape)
        return V[i,j]/A[i,j],np.array([i,j])
    if mode!='vary':
        raise ValueError('case')
    t=1.
    rows=np.arange(len(w))
    for _ in range(60):
        idx=(V-t*A).argmin(axis=1)
        val=(w@V[rows,idx])/(w@A[rows,idx])
        if abs(val-t)<5.e-15:
            check=w@np.min(V-val*A,axis=1)
            if abs(check)>1.e-12:
                raise ArithmeticError('minimum')
            return val,idx
        t=val
    raise ArithmeticError('fraction')


def site_terms(v,sites,c):
    test=v.test[sites.mask]
    z=sites.obs[test]
    l1=sites.norms[test]
    index=np.nonzero(v.test)[0]
    co=c[v.fold()[index]]
    A=z[:,0]
    V=np.einsum('ijk,ij->ik',z,co)
    ea=l1[:,0]
    ev=(l1*abs(co)).sum(axis=1)
    w=1./(len(v.ra)*v.test.sum(axis=1)[index])
    return w,A,V,ea,ev


def bracket(v,sites,coef,limit):
    w,A,V,ea,ev=site_terms(v,sites,coef)
    pieces=e.SEGMENTS[limit]*FACTOR
    ctrl=e.coeff(limit,pieces=pieces).reshape(b.ORDER,-1)
    budget=e.bound(limit,pieces=pieces)['allowance']
    edges=limit*np.linspace(.8,1.1,POINTS)
    actual=b.representation(tuple((x,0.) for x in edges))[:,::2]
    # Use outward errors on both sides of the bracket.
    lower_A=A@ctrl+ea[:,None]*budget
    lower_V=V@ctrl-ev[:,None]*budget
    witness_A=A@actual-ea[:,None]*budget
    witness_V=V@actual+ev[:,None]*budget
    nominal=(w@V@actual[:,160])/(w@A@actual[:,160])
    np.testing.assert_allclose(edges[160],limit)
    rows=[]
    for name in ['single','vary','common']:
        lo,_=minimum(lower_A,lower_V,w,name)
        hi,idx=minimum(witness_A,witness_V,w,name)
        chosen=idx[1:] if name=='single' else idx
        if not 1.-e.TARGET<=lo<=hi<=nominal+1.e-6:
            raise ArithmeticError(('bracket',lo,hi,nominal))
        rows.append(dict(mode=name,lower=lo,upper=hi,gap=hi-lo,nominal=nominal,
            min_edge=edges[chosen.min()],max_edge=edges[chosen.max()],unique=len(np.unique(chosen))))
    return rows


def uniform(env,c):
    # 1-h.c/A > 0 by the previously checked symmetric envelope.
    # The maximum absolute value therefore selects the most negative h.c/A.
    mat=np.column_stack([-env.matrix,np.ones(len(env.matrix))])
    trials=np.column_stack([c,np.ones(len(c))])
    _,peak=p.extremes(mat,trials)
    s=1.-peak
    np.testing.assert_allclose(s[:5],(env.matrix@c[:5].T).min(axis=0),atol=1.e-12,rtol=0.)
    den=env.minimum-env.error[0]
    return 1.+s-(abs(c)@env.error[1:]+abs(s)*env.error[0])/den


def deletions(v,sites,coef,grids,env,key,limit):
    cut=uniform(env,coef.reshape(-1,5)[:,1:]).reshape(len(coef),f.FOLDS).min(axis=1)
    if np.any(cut<1.-e.TARGET):
        raise ArithmeticError('symmetric bound')
    table=f.pd.read_csv(a.ROOT/'results'/'act_filter_stack_delete.csv')
    sel=table[(table.area==key['area'])&(table.layer==key['layer'])].reset_index(drop=True)
    slot=np.nonzero(v.test)[0]
    counts=v.test.sum(axis=1)[slot]
    obs=sites.obs[v.test[sites.mask]]@b.representation([(limit,0.)])[:,0]
    per=f.rowsum(obs/counts[:,None],slot,len(v.ra))
    out=[]
    for width,phase,sl,ids,lost in grids:
        reg=f.s.s.region(v.ra,width,phase)
        for j,i in enumerate(range(sl.start,sl.stop)):
            z=sel.iloc[i-1]
            if (z.width,z.phase,z.block,z.lost)!=(width,phase,ids[j],lost[j]):
                raise ValueError('wrong deletion ordering')
            use=reg!=ids[j]
            resp=(per[use]*coef[i,v.fold()[use]]).sum()/per[use,0].sum()
            if resp<cut[i]-1.e-9:
                raise ArithmeticError('deletion bound')
            out.append(dict(**key,width=width,phase=phase,block=ids[j],degree=z.peak_degree,
               minimum=cut[i],response=resp,broad=z.worst*k.BASE/cut[i]**2,
               narrow=z.narrow*k.BASE/cut[i]**2,nominal=z.narrow*k.BASE/resp**2))
    return out


def run():
    data=a.collect()
    spectrum=f.pd.read_csv(a.ROOT/'results'/'act_filter_stack_window.csv')
    curves=[]
    losses=[]
    deleted=[]
    for area in f.AREAS:
        sites=e.geometry(data,area)
        for limit in e.SEGMENTS:
            env=e.constraints(sites,limit)
            for j,layer in enumerate(a.MAPS):
                if e.STAR[layer]!=limit:
                    continue
                v=f.panel(data,area,j)
                coef,grids=d.refits(v,env)
                z=spectrum[(spectrum.area==area)&(spectrum.layer==layer)].sort_values('ell')
                np.testing.assert_array_equal(z.ell,np.arange(k.MAXIMUM+1))
                y=z.V.values/z.A.values
                key=dict(area=area,layer=layer)
                rows=bracket(v,sites,coef[0],limit)
                for row in rows:
                    for first in [0,1,8,16,32]:
                        gain=y[first:]/row['lower']**2
                        witness=y[first:]/row['upper']**2
                        sharp=y[first:]/row['nominal']**2
                        curves.append(dict(**key,first=first,**row,degree=first+gain.argmax(),
                          max_bound=gain.max(),max_witness=witness.max(),max_sharp=sharp.max(),
                          fail=(gain>=1.).sum(),reversed=(witness>=1.).sum(),sharp_fail=(sharp>=1.).sum()))
                for index in np.flatnonzero(y>=k.BASE):
                    losses.append(dict(**key,degree=index,prior=y[index]/k.BASE,raw=y[index],
                         single=y[index]/rows[0]['lower']**2,vary=y[index]/rows[1]['lower']**2,
                         common=y[index]/rows[2]['lower']**2,nominal=y[index]/rows[0]['nominal']**2))
                deleted+=deletions(v,sites,coef,grids,env,key,limit)
                print(area,layer,'response minima',np.round([t['lower'] for t in rows],7),
                      'degree >=32',np.round(y[32:].max()/rows[0]['lower']**2,6),flush=True)
    a.write('stack_signal',curves)
    a.write('stack_loss',losses)
    a.write('stack_removed',deleted)


if __name__=='__main__':
    run()
