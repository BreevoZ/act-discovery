"""Z51a. Midpoint verification on the actual images and sampled profile injections."""
import numpy as np
import pandas as pd
from astropy.io import fits
from . import microwave_registration as r

st,a=r.st,r.a
MID=.5*(a.SHIFTS[1:]+a.SHIFTS[:-1])
FINE=np.linspace(-15.,15.,41)
PROFILES=[(0.,1.6),(3.,1.6),(5.25,1.6),(7.5,1.6),(-7.5,1.6),(7.5,2.4)]


def intersect(grid,lower,upper):
    """All linear segments where every band's lower <= 0 <= upper."""
    if lower.shape!=upper.shape or lower.shape[-1]!=len(grid) or (lower>upper).any():
        raise ValueError('inconsistent bounds')
    tests=np.stack([lower,-upper],axis=0).reshape(-1,len(grid))
    result=[]
    for j,(x,y) in enumerate(zip(grid[:-1],grid[1:])):
        left,right=0.,1.
        val=tests[:,j]
        delta=tests[:,j+1]-val
        if ((delta==0.)&(val>0.)).any():
            continue
        up=delta>0.
        down=delta<0.
        if up.any():
            right=min(right,np.min(-val[up]/delta[up]))
        if down.any():
            left=max(left,np.max(-val[down]/delta[down]))
        if left<=right:
            lo,hi=x+(y-x)*left,x+(y-x)*right
            if result and abs(result[-1][1]-lo)<1.e-10:
                result[-1][1]=hi
            else:
                result.append([lo,hi])
    return result


def mocks(p,col,row):
    # Independent great-circle formula for an input image on the native pixels.
    ra,dec=a.m.x.coordinates(p['v']+.5,p['u'])
    j=p['j']
    images=[]
    for delta,width in PROFILES:
        u=col+.5+a.offsets(col)*delta/30.
        v=row+.5+a.offsets(row)*delta/30.
        x,y=a.m.x.coordinates(v,u)
        d=np.abs(a.q.p.geo.vector(x[j],y[j],ra,dec))
        images.append(31.+50.*np.exp(-4.*np.log(2.)*(d/width)**2))
    return images


def check(tag):
    t,flag=a.sample(tag)
    use=(t.x.values%3!=1)&(t.y.values%3!=1)&~flag
    t=t[use].reset_index(drop=True)
    group,j,n=a.records(t,flag[use])
    cold=a.collect(tag)
    subset=st.include(cold['group'],r.MAIN)
    np.testing.assert_equal(cold['group'][subset],group)
    np.testing.assert_equal(cold['n'][subset],n)
    old=cold['total'][subset][:,:,:,r.T:r.T+1,:]
    total=np.zeros((len(n),3,len(FINE),1,3))
    total[:,:,::2]=old
    fake=np.zeros((len(n),3,len(a.SHIFTS),len(PROFILES),3))
    x,y=t.x.values.astype(int),t.y.values.astype(int)
    order=np.argsort(y,kind='stable')
    with fits.open(a.m.x.raw('tsznull'),memmap=True) as hdul:
        im=hdul[0].data
        a.m.grid(hdul[0].header,'tsznull')
        for k in range(0,len(t),384):
            idx=order[k:k+384]
            u,v=x[idx],y[idx]
            p=a.box(u,v)
            sx,sy=a.offsets(u),a.offsets(v)
            obs=im[p['v'],p['u']].astype(float)
            z=a.measure(p,sx,sy,[obs],shifts=MID)
            np.add.at(total[:,:,1::2],j[idx],z)
            syn=a.measure(p,sx,sy,mocks(p,u,v))
            np.add.at(fake,j[idx],syn)
    make=lambda x:dict(group=group,n=n,total=x)
    return make(total),make(fake)


def reduced(data):
    groups=data['group']
    code,w,f=st.spatial(data,np.ones(len(groups),bool))
    point,se,loo=st.estimates(w,f)
    return w,f,point,se


def simulation(out,tag,d):
    _,_,y,_=reduced(d)
    cases=[(str(i),delta,width,1.,0.,y[...,i]) for i,(delta,width) in enumerate(PROFILES)]
    for beta in [.25,.5,1.,-.25,-.5,-1.]:
        cases.append(('sum',7.5,1.6,1.,beta,y[...,3]+beta*y[...,0]))
    for key,delta,width,amp,beta,curve in cases:
        nn,root=st.roots(curve)
        for j,label in enumerate(st.AXES):
            for k,radius in enumerate(a.RADII):
                u=curve[j,k]
                out['shift_injection'].append(dict(tag=tag,case=key,input_shift=delta,width=width,
                   amplitude=amp,extra=beta,axis=label,radius=radius,zeros=nn[j,k],root=root[j,k],
                   error=root[j,k]-delta,at_zero=u[10],at_input=np.interp(delta,a.SHIFTS,u)))


def refinement(out,tag,d):
    w,f,y,se=reduced(d)
    point=y[...,0]
    error=se[...,0]
    old=pd.read_csv(a.h.OUT/'microwave_shift_bands.csv')
    for j,label in enumerate(st.AXES):
        for k,radius in enumerate(a.RADII):
            use=old.loc[(old.tag==tag)&(old.radius==radius)&(old.axis==label)].sort_values('trial')
            np.testing.assert_allclose(use.value,point[j,k,::2],atol=1.e-9,rtol=0.)
            np.testing.assert_allclose(use.se,error[j,k,::2],atol=1.e-9,rtol=0.)
    draws=st.bootstrap(w,f[...,0],63565 if tag=='nvss' else 73566)
    result={}
    for name,step in [('coarse',2),('fine',1)]:
        x=point[...,::step]
        e=error[...,::step]
        grid=FINE[::step]
        z=draws[...,::step]
        c,lower,upper=st.simultaneous(x,e,z)
        result[name]=(lower,upper)
        roots=st.roots(x,grid)[1]
        boot=st.roots(z,grid)[1]
        for j,label in enumerate(st.AXES):
            for k,radius in enumerate(a.RADII):
                g=point[j,k,::2]
                mid=point[j,k,1::2]
                diff=mid-.5*(g[1:]+g[:-1])
                q=boot[:,j,k]
                out['shift_refine'].append(dict(tag=tag,grid=name,axis=label,radius=radius,
                    peak=np.max(abs(diff)),peak_in_se=np.max(abs(diff)/error[j,k,1::2]),
                    critical=c,root=roots[j,k],unique=np.isfinite(q).sum(),
                    lo95=np.nanpercentile(q,2.5),hi95=np.nanpercentile(q,97.5)))
                if name=='fine':
                    for i in range(1,len(FINE),2):
                        out['shift_midpoint'].append(dict(tag=tag,axis=label,radius=radius,
                                trial=FINE[i],value=x[j,k,i],se=e[j,k,i],
                                lower=lower[j,k,i],upper=upper[j,k,i]))
    return result


def run():
    out={k:[] for k in ['shift_injection','shift_refine','shift_midpoint','shift_intersection']}
    a.m.pr.check_inputs(['tsznull'])
    results={}
    for tag in a.q.r.rp.TAGS:
        actual,fake=check(tag)
        simulation(out,tag,fake)
        results[tag]=refinement(out,tag,actual)
        print('calibrated',tag,flush=True)
    for name,step in [('coarse',2),('fine',1)]:
        for tag in list(results)+['joint']:
            group=[results[tag][name]] if tag!='joint' else [v[name] for v in results.values()]
            low,high=[np.stack(k) for k in zip(*group)]
            intervals=intersect(FINE[::step],low,high)
            for lo,hi in intervals or [[np.nan,np.nan]]:
                out['shift_intersection'].append(dict(tag=tag,grid=name,
                       segments=len(intervals),lo=lo,hi=hi))
    for key,values in out.items():
        a.h.write(key,values)
    print(pd.DataFrame(out['shift_intersection']).to_string(index=False))
    tab=pd.DataFrame(out['shift_injection'])
    print(tab[(tab.tag=='nvss')&(tab.axis=='both')&(tab.radius==2.)].to_string(index=False))


if __name__=='__main__':
    run()
