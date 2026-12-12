"""Independent verification. Query all public LRGs against WH24 and recompute with Astropy angles."""
import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation
from astropy.cosmology import FlatLambdaCDM
from astropy.io import fits
from scipy.spatial import cKDTree
from .pivotal_analysis import PATH,OUT
from .pivotal_pairs import INFO
from .fetch import raw
from .robustness import xyz


def recompute(a):
    radius=a.r500.values/FlatLambdaCDM(70,.3).angular_diameter_distance(a.z.values).value
    targets=cKDTree(xyz(a.ra.values,a.dec.values))
    result={k:np.zeros((len(a),2)) for k in ['primary','precise','separated','tight','all','remote']}
    ra,dec,z,ref=a.ra.values,a.dec.values,a.z.values,a.ref.values
    pairs=0
    for cap in ['ngc','sgc']:
        with fits.open(raw('lrg_'+cap),memmap=True) as f:
            data=f[1].data
            assert len(np.unique(data['TARGETID']))==len(data)
            for l in range(0,len(data),400000):
                d=data[l:l+400000]
                t=cKDTree(xyz(d['RA'],d['DEC']))
                r=t.sparse_distance_matrix(targets,radius.max()*1.201,output_type='ndarray')
                i,j=r['j'],r['i']
                # A separate spherical distance algorithm, with no binning on the sphere.
                theta=angular_separation(np.deg2rad(ra[i]),np.deg2rad(dec[i]),
                                         np.deg2rad(d['RA'][j]),np.deg2rad(d['DEC'][j]))
                x=theta/radius[i]
                good=(abs(x-1.)<.2)
                x=x[good]
                i,j=i[good],j[good]
                pairs+=len(i)
                e=abs(z[i]-d['Z'][j])/(1.+z[i])
                u=abs(ref[i]-d['Z'][j])/(1.+ref[i])
                contribution=d['WEIGHT'][j]*(20.-150.*abs(x-1.))
                options=dict(primary=e<.05,precise=u<.05,separated=(u>=.01)&(u<.05),
                             tight=u<.005,all=np.ones(len(i),bool),remote=u>=.08)
                for k,b in options.items():
                    np.add.at(result[k],(i[b],(x[b]>1.).astype(int)),contribution[b])
    return result,pairs


def main():
    a=pd.read_csv(INFO,float_precision='round_trip')
    data,pairs=recompute(a)
    out=[]
    with np.load(PATH) as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        for key,x in data.items():
            err=abs(x-z[key])
            np.testing.assert_allclose(x,z[key],rtol=0.,atol=1.e-7)
            out.append(dict(window=key,targets=len(a),shell_pairs=pairs,max_err=err.max(),
                            rms_err=np.sqrt((err*err).mean())))
    print(pd.DataFrame(out).to_string(index=False))
    pd.DataFrame(out).to_csv(OUT/'pivotal_verify.csv',index=False,float_format='%.9g')


if __name__=='__main__':
    main()
