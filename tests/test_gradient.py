import numpy as np
from actx.sky_shifts import flags,RA,NEAR
from actx.cap_mask import caps,prefix


def test_mask_shifts_at_wrap():
    # A 60-deg high-latitude chart, positions near native pixel wrap at RA=180.
    h=dict(CRVAL1=0.,CRVAL2=0.,CRPIX1=21601.,CRPIX2=210.5-60.*120,NAXIS1=43200,
           NAXIS2=420,CTYPE1='RA---CAR',CTYPE2='DEC--CAR',CDELT1=-1./120,CDELT2=1./120)
    rng=np.random.default_rng(3903)
    m=np.ones((420,43200),np.uint8)
    m[rng.integers(0,420,1500),rng.integers(0,43200,1500)]=0
    g=prefix(m,.99)
    ra=180.+rng.normal(size=1000)
    dec=60.+rng.uniform(-1.65,1.65,len(ra))
    f=flags(g,h,ra,dec,3.7,9.5)
    for j,r in enumerate(RA):
        a=caps(g,h,ra+r/60.,dec,3.7)
        b=caps(g,h,ra+r/60.,dec,9.5) if j<NEAR else False
        np.testing.assert_equal(f[:,j],a.astype(int)+b)
    # Large clearance near the top and bottom of the grid.
    f=flags(g,h,ra,dec,9.5,75.)
    for j in [1,2]:
        a=caps(g,h,ra+RA[j]/60.,dec,75.)
        np.testing.assert_equal(f[:,j]==2,a)



def test_gradient_interpolation():
    from actx.gradients import gather
    from actx.geometry import sample
    rng=np.random.default_rng(775)
    n=64
    im=rng.normal(size=(n,n))
    x=rng.uniform(1.,n-2.,512)
    y=rng.uniform(1.,n-2.,512)
    np.testing.assert_allclose(gather(im,x,y),sample(im,x,y,cubic=True),atol=3.e-15)


def test_gradient_incident():
    from actx.gradients import wave,samples,LABELS,GRID,ARCMIN
    n=216
    dec=14.
    kx,ky,_=wave(n,dec)
    y,x=np.indices((n,n))
    t=np.sin(2.*np.pi*(3*x-4*y)/n)+2.*np.sin(2.*np.pi*(14*x+9*y)/n)
    v=np.stack([t,-.25*t,t,-.15*t])
    point=np.array([n/2])
    b=lambda a:np.full_like(GRID,a)
    f=samples(v,point,point,dec,dict(p=b(-3.),gamma=b(.25),q=b(-.25),q_C=b(-.15)))
    m=dict(zip(LABELS,f[0]))
    assert abs(m['closure'])<1.e-12
    np.testing.assert_allclose(m['gB'],-(kx[0,3]+1j*ky[-4,0])*ARCMIN,rtol=1.e-6)
    k=kx[0,14]+1j*ky[9,0]
    np.testing.assert_allclose(m['T'],-2.*k*ARCMIN*(3500./abs(k))**2,rtol=1.e-6)
    np.testing.assert_allclose(m['qCT'],m['C'],rtol=1.e-6)
    np.testing.assert_allclose(m['Y'],m['qT'],rtol=1.e-6)



def test_control_moments():
    from actx.gradient_stats import summarize_block,LABELS,FEATURES
    rng=np.random.default_rng(556)
    z=rng.normal(size=(1200,NEAR,len(LABELS),2)).view(np.complex128)[...,0]
    flags=rng.choice(3,size=(1200,NEAR),p=[.12,.15,.73])
    d=dict(tracer=np.zeros(len(z),int),z=z,flags=flags)
    v=summarize_block(d,'lrg')
    direct=np.zeros((2,),complex)
    count=0
    for u,w in zip(z,flags):
        if w[0]!=2 or (w[1:]==2).sum()<4:
            continue
        count+=1
        a=(u[:,LABELS.index('Y')]-u[:,LABELS.index('qT')])
        g=u[:,LABELS.index('gT')]
        t=-a*np.conj(g)
        direct+=[t[0],t[1:][w[1:]==2].mean()]
    assert v['n']==count
    np.testing.assert_allclose(v['v'][:,FEATURES.index('Y_minus_qT')],direct,atol=2.e-12)


def test_known_dipole():
    from actx.gradient_inject import experiment
    # Nonzero latitude gives unequal kx and ky spacing. The continuum curl
    # vanishes while the discrete quadrature has a small orientation error.
    t=experiment(192,17.,1.5,[0.,0.],1.2)
    o=experiment(384,17.,1.5,[0.,0.],1.2)
    assert o['analytic']>0. and abs(o['cross'])<3.e-6 and o['q_error']<1.e-6
    assert abs(o['cross'])<.1*abs(t['cross'])
    np.testing.assert_allclose(o['thermal_free'],o['analytic'],rtol=1.e-5)

