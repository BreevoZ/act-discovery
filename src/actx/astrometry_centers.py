"""Z45. From required ACT disk centers to isolated and adjoining components."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from . import exclusion_extract as x

SINGLE='single'
HORIZONTAL='horizontal'
VERTICAL='vertical'
AXES=[SINGLE,HORIZONTAL,VERTICAL]
NX=43200


def required(z):
    ok=z['private']>0
    ids=z['component'][ok]
    n=len(z['count'])
    y=z['y'][ok].astype(int)
    u=z['x'][ok].astype(int)
    wrap=z['bounds'][ids,4].astype(bool)
    u=u-np.where(wrap&(u>=NX//2),NX,0)
    num=np.bincount(ids,minlength=n)
    def mean_range(v):
        mean=np.bincount(ids,weights=v,minlength=n)/np.maximum(num,1)
        high=np.full(n,-NX)
        low=np.full(n,NX)
        np.maximum.at(high,ids,v)
        np.minimum.at(low,ids,v)
        return mean,np.where(num>0,high-low,0)
    yy,dy=mean_range(y)
    xx,dx=mean_range(u)
    np.testing.assert_array_equal(num,z['forced'])
    return yy,xx%NX,dy,dx


def classify(z):
    yy,xx,dy,dx=required(z)
    v=z['forced']
    k=z['degree']
    fixed=z['kind']==0
    two=(k==2)&(v==2)&fixed
    names=np.select([~fixed,(k==1)&(v==1),two&(dy==0)&(dx==1),two&(dx==0)&(dy==1),
             two&(dy==1)&(dx==1),(v==2)&(dy==0)&(dx==2),(v==2)&(dy==2)&(dx==0),
             (v==2),(v>=3)&(dy<=1)&(dx<=1),(v==1)&(k>1)],
            ['uncertain',*AXES,'diagonal','h2','v2','other_two','corner','nested'],default='more')
    return yy,xx,names


def region(ra,dec):
    c=SkyCoord(ra,dec,unit='deg').galactic
    l,b=c.l.deg,c.b.deg
    return l,b,(l>180.5)&(l<359.5)&(abs(b)>20.)


def components():
    groups=[]
    total=[]
    for j,(name,z) in enumerate(zip(x.NAMES,x.collect(read_only=True))):
        yy,xx,names=classify(z)
        ra,dec=x.coordinates(yy,xx)
        l,b,west=region(ra,dec)
        inside=z['inside']==z['count']
        keep=inside&((z['second']==0)|(j==1))
        fixed=(z['kind']==0)&(z['forced']>0)
        if not fixed[names=='single'].all():
            raise ValueError('ambiguous single')
        for key in sorted(set(names)):
            s=names==key
            total.append(dict(mask=name,group=key,all=s.sum(),full=(s&inside).sum(),
                eligible=(s&keep).sum(),west=(s&keep&west).sum(),selected=(s&keep&west&fixed).sum()))
        use=keep&fixed
        groups.append(pd.DataFrame(dict(mask=name,group=names[use],component=np.flatnonzero(use),
             x=xx[use],y=yy[use],ra=ra[use],dec=dec[use],lon=l[use],lat=b[use],west=west[use],
             candidates=z['degree'][use],required=z['forced'][use])))
    return pd.concat(groups,ignore_index=True),pd.DataFrame(total)
