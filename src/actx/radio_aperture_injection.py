"""Z60. Limiting response to a uniform population of independent sky sources."""
import numpy as np
from scipy.special import chndtr
from . import radio_aperture_data as d


def response(radius,sigma,offset):
    """Integral against the compensated disk filter for unit-integral Gaussian."""
    x=(radius/sigma)**2
    nc=(offset/sigma)**2
    return (2*chndtr(x,2.,nc)-chndtr(2*x,2.,nc))/(np.pi*radius**2)


def expectation(radius,sigma):
    """Per unit unmasked background intensity. Integrate uniform positions in each zone."""
    nodes,w=np.polynomial.legendre.leggauss(96)
    values=[]
    for zone in [0,1]:
        off=radius*np.sqrt(zone+.5*(1.+nodes))
        values.append(.5*np.pi*radius**2*(w@response(radius,sigma,off)))
    return -np.asarray(values)


def native(radius,sigma,n=8192):
    """Inject one positive source in each zone, allowing for pixelization."""
    rng=np.random.default_rng(907121)
    ra=rng.uniform(0.,360.,2*n)
    dec=rng.uniform(-34.,22.,2*n)
    theta=rng.random(2*n)*2*np.pi
    phase=np.r_[rng.random(n),1.+rng.random(n)]
    x,y=d.o.geo.destination(ra,dec,radius*np.sqrt(phase),theta)
    i,u,v,edge,area=d.layout(ra,dec)
    a,b=(21600.-u)/120.,(v-7559.5)/120.
    dist=abs(d.o.geo.vector(x[i],y[i],a,b))
    value=np.exp(-.5*(dist/sigma)**2)/(2*np.pi*sigma**2)
    q=d.measure(2*n,i,edge,area,[value])[:,0,list(d.RADII).index(radius)]
    contrib=-np.pi*radius**2*(q[:,0]-q[:,1]).reshape(2,n)
    # Paired continuum value at the identical displacement reduces Monte Carlo noise.
    ref=-np.pi*radius**2*response(radius,sigma,radius*np.sqrt(phase)).reshape(2,n)
    return contrib.mean(axis=1),ref.mean(axis=1),(contrib-ref).std(axis=1)/np.sqrt(n)


def run():
    rows=[]
    radius=2.1
    for fwhm in [1.,1.6,2.4,4.,6.]:
        sigma=fwhm/np.sqrt(8*np.log(2.))
        disk,ann=expectation(radius,sigma)
        measured,reference,se=native(radius,sigma)
        rows.append(dict(fwhm=fwhm,R=radius,expected_disk=disk,expected_ring=ann,
             exchange=disk-ann,joint=disk+ann,native_disk=measured[0],native_ring=measured[1],
             paired_disk=reference[0],paired_ring=reference[1],
             diff_disk=measured[0]-reference[0],diff_ring=measured[1]-reference[1],
             error_disk=se[0],error_ring=se[1]))
    d.write('injection',rows)
    print(rows[1],flush=True)


if __name__=='__main__':
    run()
