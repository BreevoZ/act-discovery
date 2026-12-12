"""P4. Selection effects in local optical gradients."""
import numpy as np
import pandas as pd
from scipy.stats import chi2
from .angular_analysis import regress,cut,compare,gradients,CENTRAL,pairs,OUT
from .inference import holm
from .measure import sky_blocks


def align(cell,terms,allcells):
    j=np.searchsorted(allcells,cell)
    np.testing.assert_equal(allcells[j],cell)
    r=np.zeros((len(allcells),terms.shape[1]))
    r[j]=terms
    return r


def paired(est1,est2,ids1,ids2):
    """Two CR0 score matrices sharing some of the same sky cells."""
    allcells=np.union1d(ids1,ids2)
    score=align(ids1,est1['score'],allcells)-align(ids2,est2['score'],allcells)
    n=len(allcells)
    return dict(B=est1['B']-est2['B'],cov=score.T@score*n/(n-1),
                blocks=n,n=est1['n']+est2['n'],score=score,used=est1['used']+est2['used'])


def stats(a,f,passed):
    groups=[]
    keys=[]
    for x in [passed,~passed]:
        b=a[x]
        fit=regress(b,f[x])
        groups.append(fit)
        keys.append(np.unique(sky_blocks(b.ra.values,b.dec.values)))
        assert len(keys[-1])==fit['blocks']
    return *groups,paired(*groups,*keys)


def summary(a,f,passed,kind,r,disp=0.,detailed=False):
    A,B,D=stats(a,f,passed)
    # Count leverage from the larger of the two modeled directions in each cell.
    g=gradients(D,f,'pass_minus_fail')
    g['M_max_frac']=np.max(D['score'][:,0::2]**2,axis=0)/np.sum(D['score'][:,0::2]**2,axis=0)
    g['N_max_frac']=np.max(D['score'][:,1::2]**2,axis=0)/np.sum(D['score'][:,1::2]**2,axis=0)
    g=g.assign(selection=kind,radius=r,shift=disp,passed=A['n'],pass_used=A['used'],fail_used=B['used'])
    C=compare(A,f,pairs()[:2],'pass')
    g['pass_long_q']=C.common_q.iat[0]
    g['pass_short_q']=C.common_q.iat[1]
    if not detailed:
        return g
    C=pd.concat([C,compare(B,f,pairs()[:2],'fail')],ignore_index=True)
    h=pd.concat([gradients(X,f,t) for X,t in zip([A,B],['pass','fail'])],ignore_index=True)
    for df in [C,h]:
        df['selection']=kind
        df['radius']=r
    return g,C,h


def adjust(frame):
    frame=frame.copy()
    use=(frame.selection=='joint')&frame.quantity.isin(CENTRAL)
    assert use.sum()==16
    frame.loc[use,'holm_16']=holm(frame.loc[use,'gradient_p'])
    return frame
