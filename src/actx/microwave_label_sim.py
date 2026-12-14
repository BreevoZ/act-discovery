"""Z55c. Random positions and trial residuals on blank gradients from the same maps."""
import numpy as np
from . import microwave_label as l

p=l.p
a,m=p.a,p.m
SEED=452714
REPS=32
FWHM=1.6
CASES={'no_source':[0.,0.,0.,0.],'fixed_corner':[0.,60.,0.,0.],
       'independent':[0.,60.,0.,0.],'uniform30':[0.,30.,0.,0.],
       'uniform60':[0.,60.,0.,0.],'combined':[-4.,60.,-2.,-1.],
       'inverted':[4.,-60.,2.,1.]}


def table(row):
    """Index the unit-source operator once, independently of simulated quadrants."""
    dy,dx=np.mgrid[-5:5,-10:11]
    lat=(row-7560.)*m.STEP
    pixel=lat[:,None]+(dy.ravel()+.5)*m.STEP
    lon=dx.ravel()*m.STEP
    geo=a.distance(lat[:,None],pixel,lon)
    limit=geo[0]<4.*np.sin(m.ARCMIN)**2
    if limit[:,(abs(dx.ravel())==10)|(abs(dy.ravel()+.5)==4.5)].any():
        raise ValueError('source support')
    j,k=np.nonzero(limit)
    q=pixel[j,k]
    _,w,n=a.kernel(j,np.cos(q),2.,[t[j,k] for t in geo])
    return j,w,n,q,lon[k],lat


def response(operator,du,dv):
    """Peak-one circular Gaussian using chord distance. Offsets in coordinate pixels."""
    j,w,n,q,lon,lat=operator
    t=lat[j]+dv[j]*m.STEP
    d2=4.*(np.sin(.5*(q-t))**2+np.cos(q)*np.cos(t)*np.sin(.5*(lon-du[j]*m.STEP))**2)
    z=np.exp(-4.*np.log(2.)*d2/(FWHM*m.ARCMIN)**2)
    return np.column_stack([np.bincount(j,v*z) for v in [w,n]])


def background(tag,rng):
    d=l.samples(tag)['combined']
    use=np.flatnonzero(d['strict']&(d['available'].sum(axis=1)>=2))
    j=np.argmax(d['available'][use]*(1.+rng.random((len(use),4))),axis=1)
    assert d['available'][use,j].all()
    # Use the row of the displaced aperture, including for the injection operator.
    row=d['site'][use]//m.NX+p.OFF[j+1,1]
    op=table(row)
    noise=d['blank'][use,j]
    fixed=response(op,np.zeros(len(use)),np.zeros(len(use)))
    return (op,noise,d['orient'][use],np.cos(op[-1]),fixed)


def draw(sim,rng):
    op,noise,orient,cosine,fixed=sim
    u=rng.uniform(-1.,1.,size=orient.shape)
    label=2*(np.sign(u[:,0])!=orient[:,0])+(np.sign(u[:,1])!=orient[:,1])
    z=response(op,*u.T)
    shuffled=z[rng.permutation(len(u))]
    base=dict(orient=orient,label=label,cosine=cosine)
    def data(name,amps):
        v=fixed if name=='fixed_corner' else shuffled if name=='independent' else z
        return dict(**base,image=noise+np.array(amps)[None,:,None]*v[:,None,:])
    return {name:data(name,amps) for name,amps in CASES.items()}


def trial(d):
    a,b=d
    z=l.predict(l.candidates(b),l.train(l.candidates(a),a['label']))
    g=l.gains(z,b['label']).mean(axis=0)
    acc=(z.argmax(axis=-1)==b['label'][:,None]).mean(axis=0)
    return np.r_[g,acc]


def run():
    rng=np.random.default_rng(SEED)
    tags=p.q.rp.TAGS
    sim=[background(tag,rng) for tag in tags]
    runs=np.empty((REPS,len(tags),len(CASES),5))
    for rep in range(REPS):
        samples=[draw(v,rng) for v in sim]
        for i,tag in enumerate(tags):
            for k,case in enumerate(CASES):
                runs[rep,i,k]=trial([samples[j][case] for j in [1-i,i]])
        if rep%8==7:
            print('simulations',rep+1,flush=True)
    out=[]
    for i,tag in enumerate(tags):
        for k,(case,amps) in enumerate(CASES.items()):
            z=runs[:,i,k]
            key=dict(tag=tag,case=case,repetitions=REPS,test=len(sim[i][1]),
                     **dict(zip(m.MAPS,amps,strict=True)))
            for j,name in enumerate(['count','temperature','base_acc','t_acc','acc']):
                key[name]=z[:,j].mean()
                key[name+'_sd']=z[:,j].std(ddof=1)
            out.append(key)
    a.h.write('label_simulation',out)


if __name__=='__main__':
    run()
