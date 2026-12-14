"""Z93. Account for changes in survivor slopes with paired radio covariates."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_survivor as m
from .scatter_regression import grouped

b=m.b
CASES=['main','peak','clear6','clear10','no_cluster','trim','small','strict','ref24']


@dataclass
class Regression:
    X: np.ndarray
    Y: np.ndarray
    groups: np.ndarray

    def solve(self,cols):
        a=self.X[:,cols][:,:,cols]
        eig=np.linalg.eigvalsh(a)
        if np.any(eig[:,0]<np.maximum(1.,eig[:,-1])*1.e-12):
            raise ValueError('rank')
        return np.linalg.solve(a,self.Y[:,cols])

    def decomposition(self,cols,extra):
        """Full minus reduced first slope, also via slopes on the new columns."""
        r=self.solve(cols)[:,0]
        v=self.solve(cols+extra)
        omega=np.linalg.solve(self.X[:,cols][:,:,cols],self.X[:,cols][:,:,extra])
        added=-omega[:,0,:,None]*v[:,len(cols):]
        np.testing.assert_allclose(added.sum(axis=1),v[:,0]-r,atol=1.e-8,rtol=1.e-8)
        return added,omega[:,0],v[:,len(cols):]


def moments(x,y,cell,region):
    """Within-cell normal equations for all rows and every whole-region deletion."""
    ids,i=np.unique(region,return_inverse=True)
    _,j=np.unique(cell,return_inverse=True)
    n,p=x.shape
    k,l=len(ids),j.max()+1
    a=np.c_[x,y]
    a-=a.mean(axis=0)
    if not np.isfinite(a).all() or k<3:
        raise ValueError('design support')
    sums=grouped(np.column_stack([np.ones(n),a]),i*l+j,k*l).reshape(k,l,-1)
    raw=grouped(a[:,:p,None]*a[:,None,:],i,k)
    def leave(z):
        total=z.sum(axis=0,keepdims=True)
        return np.concatenate([total,total-z])
    aggregate=leave(sums)
    h=aggregate[:,:,1:]
    base=h[:,:,:p]/np.maximum(aggregate[:,:,:1],1.)
    gram=leave(raw)-np.swapaxes(base,1,2)@h
    return Regression(gram[:,:,:p],gram[:,:,p:],ids)


def sample(w,z,key,variant,case):
    area='north' if key=='both' else key
    a,values,_,_=b.prepare(w,z,area,'main' if case=='small' else case)
    ok=(a.n10&a.s10) if key=='both' else a['s10' if key=='south' else 'n10']
    if case=='small':
        ok=ok&(abs(a.D)<.20)
    a=a[ok]
    y=values[ok.values]
    fixed,cell=b.design(a,area,case if case=='peak' else 'main')
    shape=np.column_stack([a[k] for k in ['wide','p_wide','sep','noise','p_noise','p_radius']])
    if variant not in ['A','H','B']:
        raise ValueError('prior')
    flag=dict(A=['n_compact'],H=['s_compact'],B=['n_compact','s_compact'])[variant]
    compact=a[flag].values
    q=a[variant].values
    raw=q/.1 if variant=='H' else q
    if variant=='H':
        v=np.clip(raw/2.,-3.,3.)
        hinge=abs(v)
    else:
        v=np.clip(raw,-1.8,.9)+.7
        hinge=np.maximum(v-.2,0.)
    x=np.column_stack([fixed,shape,compact,v,v*v,hinge,raw])
    labels=[(layer,r,'pair') for layer in b.MAPS for r in b.RADII]+[('y4',2.1,k) for k in ['on','ref']]
    val=np.column_stack([y[:,2].reshape(len(a),12),y[:,0,0,1],y[:,1,0,1]])
    return a,cell,x,val,labels


def absorb_flag(data,x,cell,region,index):
    """Drop only a nuisance flag demonstrably absorbed by cell intercepts."""
    missing=np.flatnonzero(abs(data.X[:,index,index])<1.e-9)
    for j in missing:
        keep=np.ones(len(cell),bool) if j==0 else region!=data.groups[j-1]
        single=np.unique(cell[keep])
        paired=np.unique(np.c_[cell[keep],x[keep,index]],axis=0)
        if len(single)!=len(paired):
            raise ValueError('flag still varies within cells')
        if np.max(abs(data.X[j,index]))>1.e-8 or np.max(abs(data.Y[j,index]))>1.e-8:
            raise ValueError('nonzero cross products for an absorbed flag')
        # For this deletion alone solve the reduced equations. A unit dummy
        # block keeps batch dimensions aligned. No nuisance estimate is reported.
        data.X[j,index,:]=0.
        data.X[j,:,index]=0.
        data.X[j,index,index]=1.
        data.Y[j,index]=0.
    return missing


def fit(a,nflags):
    f=list(range(4))
    shape=list(range(4,10))
    flag=list(range(10,10+nflags))
    q=list(range(10+nflags,13+nflags))
    raw=[13+nflags]
    other=f+shape+flag
    sets=dict(base=f,shape=f+shape,compact=other,all=other+q,
             prior=f+q,linear=other+raw,reverse=raw+f[2:],
             reverse_shape=raw+f[2:]+shape+flag,reverse_full=raw+other)
    v={k:a.solve(l)[:,0] for k,l in sets.items()}
    v.update(add_shape=v['shape']-v['base'],add_flag=v['compact']-v['shape'],
           add_spectrum=v['all']-v['compact'],add_prior_first=v['prior']-v['base'],
           add_linear=v['linear']-v['compact'],add_all=v['all']-v['base'],
           add_change=v['reverse_full']-v['reverse_shape'])
    for val in v.values():
        np.testing.assert_allclose(val[:,1],val[:,-2]-val[:,-1],atol=1.e-8,rtol=1.e-8)
    parts=a.decomposition(other,q)
    return v,parts,sets


def estimate(out,w,z,key,variant,case):
    a,cell,x,y,labels=sample(w,z,key,variant,case)
    rec=dict(area=key,case=case,older=variant,n=len(a))
    nflags=2 if variant=='B' else 1
    grid=[]
    for width,offset in b.s.GRID:
        region=b.s.s.region(a.ra.values,width,offset)
        data=moments(x,y,cell,region)
        if variant=='B':
            missing=absorb_flag(data,x,cell,region,11)
            for j in missing:
                out['absorbed'].append(dict(**rec,width=width,offset=offset,flag='s_compact',
                       region=data.groups[j-1] if j else -1))
        values,parts,sets=fit(data,nflags)
        k=len(data.groups)
        crit=t.isf(.0125,k-1)
        if (width,offset)==b.s.GRID[0]:
            for name in ['base','all','reverse_full']:
                h=b.s.q.regression(x[:,sets[name]],y,cell,region)
                np.testing.assert_allclose(np.vstack([h.value,h.delete]),values[name],
                                           atol=1.e-9,rtol=1.e-8)
            if case=='main':
                for i,term in enumerate(['index','square','hinge']):
                    out['identity'].append(dict(**rec,component=term,radio=parts[1][0,i],
                             outcome=parts[2][0,i,1],product=parts[0][0,i,1]))
        for name,v in values.items():
            se=v[1:].std(axis=0)*np.sqrt(k-1.)
            for j,(layer,r,slot) in enumerate(labels):
                if j!=1 and (case!='main' or name not in
                             ['base','compact','all','reverse_full','add_spectrum']):
                    continue
                point=v[0,j]
                err=se[j]
                meta=dict(**rec,term=name,layer=layer,radius=r,slot=slot)
                pointmeta=dict(**meta,width=width,offset=offset,regions=k)
                grid.append(dict(**pointmeta,value=point,se=err,low=point-crit*err,
                        high=point+crit*err,min_delete=v[1:,j].min(),max_delete=v[1:,j].max()))
                if case=='main' and j==1 and name in ['base','all','add_spectrum','reverse_full']:
                    out['delete'].extend(dict(**pointmeta,region=g,value=t0) for g,t0 in
                               zip(data.groups,v[1:,j],strict=True))
    out['grid'].extend(q for q in grid if case=='main' and q['slot']=='pair' and
            q['layer']=='y4' and q['radius']==2.1)
    for (name,layer,r,slot),tab in pd.DataFrame(grid).groupby(['term','layer','radius','slot'],sort=False):
        row=tab.iloc[0]
        out['main'].append(dict(**rec,term=name,layer=layer,radius=r,slot=slot,
              value=row.value,se=row.se,max_se=tab.se.max(),low=tab.low.min(),high=tab.high.max(),
              min_delete=tab.min_delete.min(),max_delete=tab.max_delete.max()))


def run():
    w,z=b.d.collect()
    w=b.enrich(w)
    out={k:[] for k in ['main','grid','delete','identity','absorbed']}
    for key,prior in [('south','H'),('north','A'),('both','B'),('both','A'),('both','H')]:
        for case in CASES if key!='both' or prior=='B' else ['main','peak']:
            estimate(out,w,z,key,prior,case)
        print(key,prior,'complete',flush=True)
    for k,rows in out.items():
        b.d.write('spectrum_'+k,rows)
    frame=pd.DataFrame(out['main'])
    print(frame.query('case=="main" and term=="add_spectrum" and layer=="y4" and radius==2.1 and slot=="pair"')
                  .to_string(index=False))


if __name__=='__main__':
    run()
