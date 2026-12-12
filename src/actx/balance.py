"""Positive calibration of oriented matched-pair differences in V2."""
import numpy as np
from scipy.special import logsumexp
from .matched_rank import Estimate,add
from .matched_literal import direct_pairs
from .measure import sky_blocks


def features(a,nuisance,style='spline',extra=None):
    """Object-level basis. Identical columns on the two sides make zero differences."""
    z=a.z.values
    q=a[nuisance].values
    knots=[11.2,11.4,11.6,11.8] if nuisance=='bcg' else [-.20,-.10,0.,.12,.24]
    h=q-(11.5 if nuisance=='bcg' else 0.)
    cols={}
    if style!='raw':
        cols['z']=z
    if style not in ('raw','z'):
        cols['h']=h
        if style!='linear':
            for k in knots:
                cols['k'+str(k)]=np.maximum(0.,q-k)
            cols['Nh']=h*(a.Ngal.values-9.)
            cols['ih']=h*(a.source.values-1.)
            cols['zh']=h*(z-.8)
        if style=='fine':
            cols['quadratic']=h*h
            cols['cube']=h**3
            for k in np.arange(6,15):
                cols['N'+str(k)]=h*(a.Ngal.values==k)
    if extra:
        for key in extra:
            cols[key]=a[key].values
    return (np.column_stack(list(cols.values())) if cols else np.zeros((len(a),0))),list(cols)


def fit_tilt(w,D,eps=2.e-11,limit=80):
    if not (np.isfinite(D).all() and np.isfinite(w).all() and (w>0).all() and len(w)==len(D)):
        raise ValueError('Missing finite positive support')
    # Whiten the differences. Zero columns are normal in subsets missing a flag or mass range.
    C=(D.T*w)@D/w.sum()
    e,U=np.linalg.eigh(C)
    use=e>np.max(e,initial=0.)*1.e-11
    z=D@(U[:,use]/np.sqrt(e[use]))
    if not use.any():
        return w/w.sum(),z,0
    lam=np.zeros(z.shape[1])
    log_w=np.log(w/w.sum())
    def objective(l):
        a=log_w+z@l
        return logsumexp(a)
    for it in range(limit):
        h=log_w+z@lam
        log_z=logsumexp(h)
        u=np.exp(h-log_z)
        g=u@z
        if np.max(abs(g))<eps:
            if not np.isfinite(u).all() or u.min()<=0.:
                raise ValueError('Tilt reached zero')
            return u,z,it
        cov=(z.T*u)@z-g[:,None]*g
        update=np.linalg.solve(cov,g)
        delta=update@g
        if not np.isfinite(delta) or delta<=0.:
            raise ValueError('Ill-conditioned Newton step')
        alpha=1.
        while alpha>1.e-10 and objective(lam-alpha*update)>log_z-1.e-4*alpha*delta+1.e-14:
            alpha*=.5
        if alpha<=1.e-10:
            raise ValueError('No finite solution for tilt')
        lam-=alpha*update
    raise ValueError('Balance tolerance not attained')


class Design:
    """A fitted tilt and geographic scores. Observed variables enter only after fitting."""
    def __init__(self,block,i,j,w,basis,*,averages=False,retain=False):
        b=np.asarray(block)
        np.testing.assert_equal(b[i],b[j])
        self.blocks,k=np.unique(b[i],return_inverse=True)
        if len(self.blocks)<2:
            raise ValueError('Insufficient support')
        d=basis[i]-basis[j]
        u,z,steps=fit_tilt(w,d)
        self.n=len(b)
        self.i,self.j,self.u=i,j,u
        self.k=k
        B=len(self.blocks)
        h=u@d
        h0=(w@d)/w.sum()
        self.raw=h0
        self.achieved=h
        self.block=np.searchsorted(self.blocks,b)
        self.block[self.block==B]=0  # absent blocks have zero weight
        self.total=np.bincount(k,weights=u,minlength=B)
        left=np.bincount(i,weights=u,minlength=self.n)
        right=np.bincount(j,weights=u,minlength=self.n)
        self.net=left-right
        self.degree=left+right
        self.mid_moments=None
        self.pair_moments=None
        # Fast scores for many h. Collapse each signed term on the endpoint before multiplying.
        r=z.shape[1]
        if r:
            UZ=z*u[:,None]
            if retain:
                self.pair_moments=UZ
            gram=z.T@UZ
            self.condition=np.linalg.cond(gram)
            self.first=add(k,UZ,B)
            moments=np.empty((self.n,r))
            if averages:
                self.mid_moments=np.empty_like(moments)
            for c in range(r):
                high_m=np.bincount(i,weights=UZ[:,c],minlength=self.n)
                low_m=np.bincount(j,weights=UZ[:,c],minlength=self.n)
                moments[:,c]=high_m-low_m
                if averages:
                    self.mid_moments[:,c]=(high_m+low_m)*.5
            self.adjust=self.first@np.linalg.inv(gram)
            self.moments=moments
        else:
            self.condition=1.
            self.first=np.empty((B,0))
            self.moments=np.empty((self.n,0))
            self.adjust=self.first.copy()
            if averages:
                self.mid_moments=self.moments
            if retain:
                self.pair_moments=z
        ratio=u*w.sum()/w
        self.meta=dict(n=self.n,pairs=len(i),support=(self.degree>0.).sum(),blocks=B,steps=steps,
            terms=r,condition=self.condition,max_bias=np.max(abs(h),initial=0.),
            pair_ess=1./(u@u),pair_ess_initial=w.sum()**2/(w@w),
            endpoint_ess=4./(self.degree@self.degree),max_endpoint=self.degree.max()/2.,
            max_pair=u.max(),max_ratio=ratio.max(),min_ratio=ratio.min(),max_cell=self.total.max(),
            entropy=u@np.log(ratio))
        if self.meta['max_bias']>1.e-7:
            raise ValueError('Failed original balance constraints')

    def evaluate(self,y,*,average=False):
        """Average pair differences or, optionally, pair midpoints at the same fitted tilt."""
        v=y.to_numpy(dtype=float)
        if not (np.isfinite(v).all() and len(y)==self.n):
            raise ValueError('Bad outcome')
        if average and self.mid_moments is None:
            raise ValueError('Build with averages=True first')
        if not average:
            v=v-v.mean(axis=0)
        weight=self.degree*.5 if average else self.net
        moments=self.mid_moments if average else self.moments
        weighted=weight[:,None]*v
        m=weighted.sum(axis=0)
        B=len(self.blocks)
        scores=add(self.block,weighted,B)-self.total[:,None]*m[None,:]
        sensitivity=moments.T@v-self.first.sum(axis=0)[:,None]*m[None,:]
        scores-=self.adjust@sensitivity
        cov=scores.T@scores*(B/(B-1))
        return Estimate(m,scores,cov,np.sqrt(cov.diagonal()),self.blocks,list(y.columns),self.total,
                        abs(weighted).max(axis=0))

    def evaluate_pairs(self,y):
        """Evaluate nonlinear functions of the two endpoints. Rows must track i,j exactly."""
        if self.pair_moments is None:
            raise ValueError('Build with retain=True first')
        v=y.to_numpy(dtype=float)
        if not (np.isfinite(v).all() and len(v)==len(self.i)):
            raise ValueError('Bad pair outcomes')
        m=self.u@v
        v=v-m
        weighted=self.u[:,None]*v
        B=len(self.blocks)
        scores=add(self.k,weighted,B)-self.adjust@(self.pair_moments.T@v)
        cov=scores.T@scores*(B/(B-1))
        return Estimate(m,scores,cov,np.sqrt(cov.diagonal()),self.blocks,list(y.columns),
                        self.total,abs(weighted).max(axis=0))


def build(a,ordering,style='spline',extra=None,restriction=None,positions=None,*,averages=False,retain=False):
    if ordering not in ['logM','bcg']:
        raise ValueError('Unknown ordering variable')
    ctrl='logM' if ordering=='bcg' else 'bcg'
    base=a.assign(mass=a[ordering].values)
    i,j,w=direct_pairs(base) if positions is None else positions
    if restriction is not None:
        use=restriction(i,j)
        i,j,w=i[use],j[use],w[use]
    X,cols=features(a,ctrl,style,extra)
    t=Design(sky_blocks(a.ra.values,a.dec.values),i,j,w,X,averages=averages,retain=retain)
    t.names=cols
    t.ordering=ordering
    return t


def joint(fits,names):
    block=np.unique(np.concatenate([obj.block for obj in fits]))
    p=len(names)
    k=len(fits)
    matrix=np.empty((p,k))
    score=np.zeros((len(block),p,k))
    for j,f in enumerate(fits):
        pos=[f.names.index(c) for c in names]
        matrix[:,j]=f.mean[pos]
        score[np.searchsorted(block,f.block),:,j]=f.scores[:,pos]
    return matrix,score,block

