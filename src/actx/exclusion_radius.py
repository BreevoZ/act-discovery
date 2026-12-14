"""Z44c. Necessary bounds on radii, allowing arbitrary numbers of overlapping sites."""
import numpy as np
import pandas as pd
from . import exclusion_extract as x
from .compact import write_csv

g=x.g
GRID=g.Grid(10320,43200,7560)
OUT=x.pr.DATA.parent/'results'
CLASSES=['identified','ambiguous','impossible']


def distance(grid,y,dy,dx):
    """Distance in pixel spacings via tangent projections and an atan2."""
    phi=grid.latitude(y)
    psi=grid.latitude(y+dy)
    lon=grid.step*dx
    t=np.cos(psi)
    u=t*np.sin(lon)
    v=np.cos(phi)*np.sin(psi)-np.sin(phi)*t*np.cos(lon)
    w=np.sin(phi)*np.sin(psi)+np.cos(phi)*t*np.cos(lon)
    return np.arctan2(np.hypot(u,v),w)/grid.step


def bounds(grid,y,nominal):
    """Threshold where an edge is inevitable, farthest edge, nearest non-member."""
    n=int(nominal)
    w=g.disk(grid,x.SCALE*n)[y]
    dy=np.arange(1-n,n)
    inside=distance(grid,y[:,None],dy,w)/n
    outside=distance(grid,y[:,None],dy,w+1)/n
    if not (np.all(inside<x.SCALE) and np.all(outside>=x.SCALE)):
        raise ArithmeticError('threshold')
    return inside.min(axis=1),inside.max(axis=1),np.minimum(outside.min(axis=1),1.)


def tighten(touch,need,upper,start):
    """If any row's width is forced, there is only one possible column."""
    i=int(np.argmin(upper))
    yield 'upper',i,1.,upper[i]
    lower=start
    for iteration in range(len(need)+1):
        # Require strict slack for the centering step, avoiding uncertain equalities.
        eligible=touch<lower-1.e-12
        if not eligible.any():
            return
        i=int(np.argmax(np.where(eligible,need,0.)))
        if need[i]<=lower:
            return
        if upper.min()<=need[i]:
            raise ValueError('no allowed common scale')
        yield 'lower',i,lower,need[i]
        lower=need[i]
    raise ArithmeticError('finite sequence')


def witnesses(mask,z,j,out):
    for r in x.RADII[j]:
        use=(z['kind'][z['component']]==0)&(z['forced'][z['component']]==1)&(
                z['private']>0)&(z['radius']==x.SCALE*r)
        n=np.flatnonzero(use)
        ids,lo,hi=z['fit'][z['fit'][:,1]==r][:,[0,2,3]].T
        sel=(lo<x.SCALE*r)&(hi>=x.SCALE*r)
        np.testing.assert_array_equal(np.sort(z['component'][n]),np.sort(ids[sel]))
        touch,left,right=bounds(GRID,z['y'][n],r)
        np.testing.assert_allclose(left.max(),lo[sel].max()/r,rtol=0.,atol=3.e-12)
        np.testing.assert_allclose(right.min(),hi[sel].min()/r,rtol=0.,atol=3.e-12)
        ntrue=(lo<r-1.e-8)&(hi>=r-1.e-8)
        incl=(lo<=r+1.e-8)&(hi>r+1.e-8)
        out['radius'].append(dict(mask=mask,nominal=r/2.,pixels=r,boxes=len(ids),
           open_nominal=ntrue.sum(),closed_nominal=incl.sum(),fitted=sel.sum(),
           lower=left.max(),upper=right.min(),min_margin=min(x.SCALE-left.max(),right.min()-x.SCALE)))
        if r==20:
            # Large components could instead contain several small disks.
            continue
        for stage,(side,k,previous,value) in enumerate(tighten(touch,left,right,1.-1./r)):
            t=n[k]
            out['bound'].append(dict(mask=mask,nominal=r/2.,stage=stage,side=side,
                previous=previous,value=value,component=z['component'][t],site=t,
                y=z['y'][t],x=z['x'][t],touch=touch[k],inside=left[k],outside=right[k]))


def summary(mask,z,out):
    F=z['inside']
    n=z['count']
    perfect=z['kind']==0
    full=F==n
    partial=(F>0)&~full
    deg=z['degree']
    count=z['forced']
    first=z['private']>0
    cell=z['component']
    out['mask'].append(dict(mask=mask,plane=int(z['plane']),components=len(n),
       seam=z['bounds'][:,4].sum(),pixels=n.sum(),area_deg2=z['area'].sum()/3600.,
       inside=F.sum(),both=z['second'].sum(),shared=z['shared'].sum(),candidates=deg.sum(),
       mandatory=count.sum(),candidate_inside=z['placed'].sum(),mandatory_inside=(first&z['placed']).sum(),
       mandatory_other=(first&z['overlap']).sum(),inside_other=(first&z['placed']&z['overlap']).sum(),
       private=z['private'].sum(),missing=z['missing'].sum(),remaining=z['needed'].sum(),
       identified=perfect.sum(),ambiguous=(z['kind']==1).sum(),impossible=(z['kind']==2).sum(),
       alone=np.sum(perfect&(count==1)),single_candidate=np.sum(deg==1),full=full.sum(),
       partial=partial.sum(),outside=(F==0).sum()))
    for i,total in enumerate(z['depth']):
        out['depth'].append(dict(mask=mask,depth=i,pixels=total))
    for loc,sel in [('all',np.ones(len(n),bool)),('inside',full),('partial',partial),('outside',F==0)]:
        for j,key in enumerate(CLASSES):
            for k in range(6):
                take=sel&(z['kind']==j)&(np.minimum(count,5)==k)
                sites=take[cell]
                out['components'].append(dict(mask=mask,footprint=loc,status=key,forced_min=k,
                    components=take.sum(),pixels=n[take].sum(),candidates=deg[take].sum(),
                    required=count[take].sum(),private=z['private'][sites].sum(),
                    residual=z['needed'][take].sum(),area_deg2=z['area'][take].sum()/3600.))


def finish(out):
    for name,data in out.items():
        write_csv(OUT/f'exclusion_{name}.csv',pd.DataFrame(data))


def run():
    out=dict(mask=[],depth=[],components=[],radius=[],bound=[])
    for j,(mask,z) in enumerate(zip(x.NAMES,x.collect(read_only=True))):
        witnesses(mask,z,j,out)
        summary(mask,z,out)
    for key in ['mask','radius','bound']:
        print(pd.DataFrame(out[key]).to_string(index=False))
    finish(out)


if __name__=='__main__':
    run()
