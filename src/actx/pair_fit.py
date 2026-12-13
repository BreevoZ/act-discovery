"""Z16. Match angular and spectroscopic moments and propagate region perturbations."""
from dataclasses import dataclass
import numpy as np
from . import pair_geometry as g,pair_moments as m,cmass_moments as cm

CORE=['sign','pred_sign','res_sign','pressure','pred_pressure','res_pressure']
STATS=CORE+['grid_sign','exact_sign','grid_pressure','exact_pressure','grid_y','exact_y',
           'marginal_y','sign_correction','pressure_correction']


@dataclass
class Angular:
    block:np.ndarray
    pairs:np.ndarray
    angular:np.ndarray
    count:np.ndarray

    def coarsen(self,k):
        t=self.pairs.reshape(len(self.block),k,-1).sum(axis=2)
        return Angular(self.block,t,g.coarsen(self.angular,k),self.count)


@dataclass
class Observed:
    sky:Angular
    weights:np.ndarray
    hist:np.ndarray
    marks:g.Marks
    region:np.ndarray
    angle:np.ndarray
    left:np.ndarray
    right:np.ndarray
    total:np.ndarray
    grad:np.ndarray
    fixed:object=None

    def cloud(self,k):
        a=self.sky.pairs.shape[-1]
        if k<1 or a%k:
            raise ValueError('bin mismatch')
        i,j=self.left,self.right
        return m.Pairs(self.region,self.angle//(a//k),self.marks.ix[i],self.marks.ix[j],
                    self.marks.val[i,1],self.marks.val[j,1],len(self.hist),k,self.hist.shape[-1])


def prepare(x,v,y,block,origin,step=125.,phase=0.,weights=None,fixed=None,nb=g.FINE):
    """Only angular edges and regional sums are kept in memory."""
    b,idx=np.unique(block,return_inverse=True)
    n=len(b)
    if len(x)!=len(v) or len(v)!=len(y) or len(y)!=len(block):
        raise ValueError('input length')
    w=np.ones(n) if weights is None else np.asarray(weights,float)
    if w.shape!=(n,) or w.min()<0. or not w.sum()>0.:
        raise ValueError('region weights')
    take=np.argsort(idx,kind='stable')
    pieces=np.split(take,np.cumsum(np.bincount(idx))[:-1])
    ix=np.floor((v-origin)/step+phase).astype(np.int32)
    nvel=ix.max()+1
    hist=np.stack([g.histogram(ix[i],y[i],nvel) for i in pieces])
    q=m.joint_law(hist,w)[0] if fixed is None else fixed
    marks=g.Marks.make(v,y,origin,step,phase,q)
    bins=[]
    sums=[]
    for k,ii in enumerate(pieces):
        edge=g.Edges.make(x[ii],nb)
        bins.append((np.full(len(edge.left),k,np.int32),edge.group,
                     ii[edge.left].astype(np.int32),ii[edge.right].astype(np.int32)))
        sums.append(edge.accumulate(marks=marks.select(ii)))
    take=lambda key:np.stack([s[key] for s in sums])
    area=Angular(b,take('pairs')[:,0],take('angular')[:,0],take('count')[:,0])
    grad=np.einsum('b,bhiv->hiv',w,take('grad'))
    return Observed(area,w,hist,marks,*(np.concatenate(col) for col in zip(*bins)),take('total'),grad,fixed)


def estimates(real,geom,den,raw,mean):
    """Leading dimension always indexes alternative parameter values."""
    T=geom/(den[:,0,:,None]*den[:,1,None,:])
    p=np.einsum('bij,bqij->bq',T,raw)
    W,U,V,gU,gV,gY,eW,eU,eV,eY=real.T
    u=U/W
    r=p[:,0]/W
    v=V/W-mean*u
    z=p[:,1]/W-mean*r
    gu=gU/W
    gv=gV/W-mean*gu
    return np.column_stack([u,r,u-r,v,z,v-z,gu,eU/eW,gv,(eV-mean*eU)/eW,gY/W,eY/eW,
                            mean,u-gu,v-gv])


def total(w,matrix):
    return np.einsum('b,b...->...',w,matrix)


def derivative(a,band,delta):
    """Derivative of observed signed sums via the moving endpoints' marginal."""
    gr=a.grad[band]
    g0=g.grid_matrix(a.marks.windows[band],gr.shape[-1])
    d=delta@g0.T
    return np.column_stack([d[:,0]@gr[0],np.einsum('bij,ij->b',d,gr[1:])])


def fit(a,fold,band,refs,k=g.DEFAULT):
    """Return all angular normalizations using the same two-fold pair moments."""
    w=a.weights
    b=a.sky.block
    if not all(np.array_equal(t.block,b) for t in refs.values()):
        raise ValueError('unmatched cells')
    mark=a.marks.windows[band]
    q,dq=m.joint_law(a.hist,w)
    if a.fixed is not None:
        q=a.fixed
        dq.fill(0.)
    signs=a.total[:,band,:]
    da=signs.copy()
    da[:,1:3]+=derivative(a,band,dq)
    mu=q[1].sum()
    dmu=dq[:,1].sum(axis=1)
    obs=total(w,signs)
    if np.any(obs[[0,6]]<=np.max(w[:,None]*signs[:,[0,6]],axis=0)):
        raise ValueError('insufficient support')
    s,loss,change=m.contract(a.cloud(k),a.hist,fold,mark,w,a.fixed)
    out={}
    active=np.ones(len(b),bool)
    for name,t in refs.items():
        st=t.coarsen(k)
        r=st.pairs[:,None,:]*np.eye(2)[fold.astype(int),:,None]
        den=total(w,r)
        if not (den>np.max(w[:,None,None]*r,axis=0)).all():
            raise ValueError('empty reference bin')
        val=total(w,st.angular)
        base=[obs,val,den,s,np.asarray(mu)]
        # Use an infinitesimal complex perturbation after analytic moment derivatives.
        dbase=[da,st.angular,r,loss+change,dmu]
        v=estimates(*(x[None] for x in base))[0]
        score=estimates(*(x[None]+1j*1.e-20*y for x,y in zip(base,dbase))).imag/1.e-20
        # Exact deletions if the marginal stays fixed. Each cell is in a single fold.
        deleted=estimates(*(x[None]-np.einsum('b,b...->b...',w,y)
            for x,y in zip(base,[signs,st.angular,r,loss,np.zeros(len(b))])))
        np.testing.assert_allclose(w@score,0.,atol=1.e-9)
        if not np.isfinite(deleted+score+v).all() or len(v)!=len(STATS):
            raise ValueError('evaluation')
        out[name]=cm.Estimate(b,active,active,STATS,v,score,deleted)
    return out
