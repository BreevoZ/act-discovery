"""Z109. Restore orientation information on identical radio-only support."""
import numpy as np
import pandas as pd
from . import racs_shape_input as b,racs_pair_data as d,racs_tile_axes as t
from .compact import ROOT,write_csv


def write(key,rows):
    write_csv(ROOT/'results'/('racs_repeat_'+key+'.csv'),pd.DataFrame(rows))


def moment(a,b,pa):
    """Trace and complex anisotropy in units of squared FWHM, north then east."""
    a,b,pa=map(np.asarray,(a,b,pa))
    if np.any((b<=0.)|(a<b)) or not np.isfinite(a+b+pa).all():
        raise ValueError('axes')
    return a*a+b*b,(a*a-b*b)*np.exp(2.j*np.deg2rad(pa))


def unit(x):
    return np.divide(x,abs(x),out=np.zeros_like(x,dtype=complex),where=abs(x)>0.)


def implied(trace,spin):
    """Square roots of the non-negative parts of the signed eigenvalues, audit only."""
    return tuple(np.sqrt(np.maximum(0.,(trace+k*abs(spin))*.5)) for k in [1.,-1.])


def shapes(w):
    first,x=moment(w.major,w.minor,w.pa)
    second,y=moment(w.maj_axis,w.min_axis,w.pa2)
    psf,beam=moment(w.p_beam1,w.p_beam2,w.psf_pa)
    phase=t.d.a.transport(w.ra.values,w.dec.values,w.p_ra.values,w.p_dec.values)
    unrotated=(y-beam)/second
    e1=x/first
    e2=phase*unrotated
    shape=y*phase/second
    beam2=phase*beam/second
    np.testing.assert_allclose(shape-beam2,e2,atol=1.e-14)
    pred,short=implied(second-psf,y-beam)
    neg=implied(second-psf,y-beam.conj())[0]
    flip=implied(second-psf,y+beam)[0]
    a=unit(e1).conj()*unit(e2)
    return w.assign(e1=e1,e2=e2,raw2=shape,beam=beam2,major_calc=pred,minor_calc=short,
        reflected=neg,inverted=flip,trace2=(second-psf)/second,amp1=abs(e1),amp2=abs(e2),
        align=a.real,turn=a.imag,projection=(e1.conj()*unit(e2)).real,
        projection2=(unit(e1).conj()*e2).real,product=(e1.conj()*e2).real,
        mark1=(unit(e1).conj()*unit(beam2)).real,mark2=(unit(e2).conj()*unit(beam2)).real)


def collect():
    w=d.sky(d.m.collect()[0])
    z=b.collect().set_index('id').loc[w.r2]
    np.testing.assert_array_equal(w.code,(z.s_code=='M').values.astype(int))
    np.testing.assert_array_equal(w.resolved,z.flag)
    for a,k in [('p_beam1','psf_maj'),('p_beam2','psf_min'),('p_ra','ra'),
                ('p_dec','dec_corr'),('p_flux','total_flux'),('p_axis','dc_maj_axis')]:
        np.testing.assert_allclose(w[a],z[k],rtol=0.,atol=1.e-10)
    x=pd.DataFrame(dict(tag=w.p_field.values,id=z.field_id.values)).drop_duplicates()
    if not (x.id.is_unique and x.tag.is_unique and w.r1.is_unique and w.r2.is_unique):
        raise ValueError('inconsistent field or identity')
    for col in ['maj_axis','min_axis','pa','psf_pa']:
        w['pa2' if col=='pa' else col]=z[col].values
    if len(w)!=23907:
        raise ValueError('membership')
    return shapes(w)


def strata(w):
    for flag in [0,1]:
        for band,ok in [('flat',w.Am>=-.5),('steep',w.Am<-.5)]:
            for name,code in [('both',None),('S',0),('M',1)]:
                k=(w.resolved==flag)&ok
                if code is not None:
                    k&=w.code==code
                yield dict(flag=flag,band=band,structure=name),k.values


def diagnostics(w):
    rows=[]
    for meta,g in strata(w):
        z=w[g]
        err=abs(z.major_calc-z.p_axis)
        fit=abs(z.raw2)
        beam=abs(z.beam)
        med=z.p_axis>0.
        rows.append(dict(**meta,n=len(z),flagged_zero=(~med).sum(),fields=z.p_field.nunique(),
                zero1=(z.amp1==0.).sum(),zero2=(z.amp2==0.).sum(),negative=(z.trace2<0.).sum(),
                minor_zero=(z.minor_calc==0.).sum(),median_axis=z.p_axis.median(),
                abs_error=err.median(),positive_error=err[med].median(),q95=err.quantile(.95),
                over_point1=(err>.1).sum(),over_one=(err>1.).sum(),max_error=err.max(),
                wrong_sign=abs(z.inverted[med]-z.p_axis[med]).median(),
                reflection=abs(z.reflected[med]-z.p_axis[med]).median(),
                q1=z.amp1.median(),q2=z.amp2.median(),observed=fit.median(),beam=beam.median(),
                trace=z.trace2.median(),mean1=(z.e1/np.maximum(z.amp1,1.e-30)).mean().real,
                mean2=(z.e2/np.maximum(z.amp2,1.e-30)).mean().real,
                raw_beam=(unit(z.raw2.values).conj()*unit(z.beam.values)).real.mean(),
                mark1=z.mark1.mean(),mark2=z.mark2.mean(),align=z['align'].mean(),
                turn=z.turn.mean(),positive=(z['align']>0.).mean()))
    return rows


def run():
    w=collect()
    tab=pd.DataFrame(diagnostics(w))
    write('geometry',tab)
    print(tab[tab.structure=='both'].T.to_string())


if __name__=='__main__':
    run()
