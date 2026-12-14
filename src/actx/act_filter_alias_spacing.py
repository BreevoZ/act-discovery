"""Z119. Sampling density, higher-order changes and a deterministic remainder bound."""
import numpy as np
import pandas as pd
from . import act_filter_alias as z

a,p,b=z.a,z.p,z.b
STEPS=[.30,.35,.40,.45,.475,.5,.525,.55,.575,.6,.65,.7,.75,.8,.9,1.]
EDGES=[0.,.5]


def layout(step,ratio,ny=64,nx=16):
    x=(np.arange(nx)+.5)/nx-.5
    y=(np.arange(ny)+.5)/ny-.5
    phi,psi=np.meshgrid(y,x,indexing='ij')
    def coord(d,u):
        wid=int(np.ceil(a.CAP/d))
        return d*(np.arange(-wid,wid+1)-u.ravel()[:,None])
    row=coord(step,phi)
    col=coord(step*ratio,psi)
    r=np.hypot(row[:,:,None],col[:,None,:])
    return phi.ravel(),psi.ravel(),r.reshape(len(row),-1)


def shift(freq,v,step,ratio):
    """Quadratic term from the first reciprocal spacings in each direction."""
    g,y=freq(0.)
    c=np.linalg.solve(g,y)
    w=np.linalg.solve(g.T,v.T).T
    out=[]
    for dx in [step,step*ratio]:
        h,z=freq(2.*np.pi/dx)
        out.append(-2.*np.diag(w@h@np.linalg.solve(g,z-h@c)))
    return np.stack(out)


def perturb(g0,y0,g,y,v):
    """Whiten the design, retaining the exact and second-order remainders."""
    r=np.linalg.inv(np.linalg.cholesky(g0))
    base=np.linalg.solve(g0,y0)
    c=v@r.T
    mean=np.diag(v@base)
    err=r@(g-g0)@r.T
    val=np.linalg.eigvalsh(err)
    norm=abs(val).max(axis=1)
    gap=1.+val[:,0]
    if np.any(gap<=0.):
        raise ArithmeticError('non-positive discrete Gram')
    rhs=r@(y-y0-(g-g0)@base)
    amp=np.linalg.solve(np.eye(6)+err,rhs)
    def diagonal(x):
        return np.einsum('ik,nki->ni',c,x)
    linear=diagonal(rhs)
    second=-diagonal(err@rhs)
    delta=diagonal(amp)
    np.testing.assert_allclose(mean+delta,np.einsum('ik,nki->ni',v,np.linalg.solve(g,y)),
                         rtol=1.e-9,atol=1.e-10)
    lim=(norm/gap)[:,None]*np.linalg.norm(c,axis=1)*np.linalg.norm(rhs,axis=1)
    if np.any(abs(delta-linear)>lim+1.e-11) or np.any(abs(delta-linear-second)>norm[:,None]*lim+1.e-11):
        raise ArithmeticError('violated remainder bound')
    return dict(mean=mean,linear=linear,second=second,delta=delta,error=delta-linear,
                higher=delta-linear-second,lim=lim,norm=norm,gap=gap)


def direct(step,ratio,q,coeff,funcs):
    row,col,r=layout(step,ratio)
    v=np.column_stack([coeff,np.zeros(len(coeff))])
    parts={edge:[] for edge in EDGES}
    for start in range(0,len(row),128):
        x=r[start:start+128]
        h=a.basis(x)
        y=b.polys(x)@q
        prod=np.concatenate([h,y],axis=-1)
        for edge in EDGES:
            weight=step*step*ratio*(x<=a.CAP)*b.taper(x/a.CAP,edge/a.CAP)
            parts[edge].append((h.swapaxes(-2,-1)*weight[:,None])@prod)
    rows=[]
    for edge,fn in funcs.items():
        g0,y0=fn(0.)
        tab=np.vstack(parts[edge])
        g,y=tab[:,:,:6],tab[:,:,6:]
        vals=perturb(g0,y0,g,y,v)
        bias=shift(fn,v,step,ratio)
        first=z.prediction(coeff,fn,step)[0]['predicted']
        other=z.prediction(coeff,fn,step*ratio)[0]['predicted']
        def project(key,u):
            return 2.*np.cos(2.*np.pi*u)@vals[key]/len(u)
        empirical=project('delta',row)
        column=project('delta',col)
        linear=project('linear',row)
        correction=project('error',row)
        higher=project('higher',row)
        norm=vals['norm'].max()
        gap=vals['gap'].min()
        condition=np.linalg.cond(g).max()
        for j,layer in enumerate(a.MAPS):
            mean=vals['mean'][j]
            actual=vals['delta'][:,j].mean()
            absolute=abs(empirical[j]-first[j])
            rows.append(dict(step=step,aspect=ratio,edge=edge,layer=layer,
                   mean=mean,measured=mean+actual,bias=actual,leading=bias[:,j].sum(),
                   bias_row=bias[0,j],bias_col=bias[1,j],quadratic=vals['second'][:,j].mean(),
                   bias_linear=vals['linear'][:,j].mean(),beyond=vals['higher'][:,j].mean(),
                   predicted=first[j],actual=empirical[j],absolute=absolute,
                   relative=absolute/max(abs(empirical[j]),1.e-14),
                   pred_col=other[j],actual_col=column[j],sd=vals['delta'][:,j].std(),
                   quadrature=linear[j]-first[j],nonlinear=correction[j],high=higher[j],
                   remainder=abs(vals['error'][:,j]).max(),bound=vals['lim'][:,j].max(),
                   norm=norm,gap=gap,condition=condition))
    return rows


def run():
    frame=pd.read_csv(a.ROOT/'results/act_filter_fold.csv')
    q=b.representation([(limit,0.) for limit in p.CUT])[:,::2]
    funcs={t:z.integral(t) for t in EDGES}
    out=[]
    for area,dec in [('north',-32.5),('south',-47.5)]:
        coeff=p.coefficients(frame,area)
        for case,aspect in [('car',np.cos(np.deg2rad(dec))),('square',1.)]:
            for step in STEPS:
                rows=direct(step,aspect,q,coeff,funcs)
                out.extend(dict(area=area,case=case,**row) for row in rows)
            print(area,case,flush=True)
    a.write('alias_spacing',out)
    t=pd.DataFrame(out)
    k=(t.area=='north')&(t['case']=='car')&(t.layer=='triple')&(t.edge==0.)
    print(t.loc[k,['step','actual','predicted','relative','bias','leading','norm','gap']].round(6).to_string(index=False))


if __name__=='__main__':
    run()
