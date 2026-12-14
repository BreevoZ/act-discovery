"""Z105b. Does the fitted axis carry direction information shared by unrelated neighbors?"""
import numpy as np
from . import racs_pair_sensitivity as s

d=s.d


def transport(ra,dec,other_ra,other_dec):
    """Spin-2 parallel transport to the target along the short great circle."""
    def bearing(x,y,u,v):
        diff=np.deg2rad(u-x)
        lat=np.deg2rad(y)
        dest=np.deg2rad(v)
        north=np.cos(lat)*np.sin(dest)-np.sin(lat)*np.cos(dest)*np.cos(diff)
        east=np.cos(dest)*np.sin(diff)
        return np.arctan2(east,north)
    return np.exp(2.j*(bearing(ra,dec,other_ra,other_dec)-bearing(other_ra,other_dec,ra,dec)))


def spin(ra,dec,pa,g,j):
    v=np.exp(2.j*np.deg2rad(pa))
    frame=transport(ra[g,None],dec[g,None],ra[j],dec[j])
    return v[g],v[j]*frame


def measure(out,name,case,ra,y):
    value,low,high=s.limits(s.grids(ra),np.asarray(y)[None,:])
    out.append(dict(sample=name,term=case,n=len(ra),value=value[0],low=low[0],high=high[0]))


def run():
    w=d.sky(d.m.collect()[0])
    t=d.targets(w)
    rows=[]
    g=w.at20.values
    dist,j=d.neighbors(w,g,~g,50)
    pa=w.pa.values
    a,u=spin(w.ra.values,w.dec.values,pa,g,j)
    # The local axis estimator uses only unrelated objects within the radio sample.
    np.testing.assert_allclose(abs(a),1.)
    if dist.max()>5.:
        raise ValueError('outside calibration radius')
    raw=t.a.values*t.b.values
    selections=s.g.masks(t)
    for name in ['flag1','flag0','compact','all','round','elongated']:
        keep=selections[name]
        ra=t.ra.values[keep]
        target=a[keep]
        y=raw[keep]
        z=np.tanh(t.elong.values[keep])
        main=(y*target.conj()).real
        for key,val in [('cos2',target.real),('sin2',target.imag),
                       ('cos4',(target*target).real),('sin4',(target*target).imag),
                       ('elongation',z),('elong_cos2',z*target.real),('elong_sin2',z*target.imag),
                       ('celestial_q',y.real),('celestial_q45',y.imag)]:
            measure(rows,name,key,ra,val)
        for k in [1,5,10,50]:
            local=u[keep,:k].mean(axis=1)
            near=(target.conj()*local)
            other=(y*local.conj()).real
            for label,x in [('near',near.real),('cross',near.imag),('neighbor_q',other),('difference',main-other)]:
                measure(rows,name,label+str(k),ra,x)
    d.write('sensitivity_axes',rows)
    for r in rows:
        if r['sample']=='flag1' and r['term'] in ['near1','near10','near50','cos2','sin2','cos4','difference10']:
            print(r)


if __name__=='__main__':
    run()
