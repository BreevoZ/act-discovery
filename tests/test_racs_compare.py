import numpy as np
from actx import racs_compare as h

b=h.b


def inject(gain=-.05,offset=.37):
    rng=np.random.default_rng(5160)
    n=2500
    ra=rng.uniform(0.,360.,n)
    dec=rng.uniform(-39.8,-30.2,n)
    q,u,_=b.b.template(ra,dec)
    flux=rng.uniform(41.,299.,n)
    x=np.log(flux/60.)
    cell=b.s.region(ra)
    f=flux*np.exp(.05*x-.1*x*x+.03*u+gain*q+.03*(cell%2))
    c=np.full(n,1.)
    w=offset*q+.15*u
    r,d=b.d.o.geo.destination(ra,dec,w/60.,np.zeros(n))
    v=b.d.o.geo.vector(ra,dec,r,d)*60.
    return dict(ra=ra,dec=dec,lat=c*24.,flux=flux,peak=flux*.98,n=c,near=c*120.,
           sep=abs(v),back=c>0.,p_near=c*120.,p_flux=f,p_error=c*.04,major=c*25.,minor=c*25.,
           p_compact=c,single=c>0.,p_ra=r,p_dec=d,west=v.real,north=v.imag,
           tile=cell,radius=c,noise=c*.5,ref_id=np.arange(n))


def test_gain_and_west_injection_in_all_regions():
    v=inject()
    z=b.build(v,'S1','main')
    for step in b.GRID:
        est=h.fit(z,step)
        np.testing.assert_allclose(est.delete[:,0],-.05,atol=1.e-9)
        np.testing.assert_allclose(est.delete[:,1],.37,atol=1.e-9)


def test_equivalence_requires_whole_interval():
    for g,o,expect in [(0.,.17,[1,0]),(.03,.01,[0,1])]:
        out={k:[] for k in ('main','support','grid','delete')}
        h.analyze(out,b.build(inject(g,o),'N','main'),'N','main')
        assert [v['equivalent'] for v in out['main'] if v['primary']]==expect


def test_three_survey_vectors_share_an_origin():
    a,c=inject(),inject(.02,-.02)
    a['p_peak']=.98*a['p_flux']
    a.update(p_major=a['major'],p_minor=a['minor'],p_peakerr=a['p_error'])
    a['back'][::3]=False
    c['back'][::5]=False
    p=b.triple(a,c)
    fit=h.fit(p,(6,0))
    ans=dict(zip(p.names,fit.value))
    np.testing.assert_allclose([ans['diff_ln_ratio'],ans['diff_west'],ans['direct_west']],
                                  [-.07,.39,.39],atol=1.e-7)
    assert len(p.ra)==np.sum(a['back']&c['back'])
