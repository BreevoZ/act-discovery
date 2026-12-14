"""Z57. Transfer fixed B slopes to distinct holes with one active sign."""
import numpy as np
from scipy.special import log_softmax
from . import microwave_axis_pixel as h,microwave_exterior_check as c

e,x,l,p,rs=c.e,c.x,c.l,c.p,c.rs
REPS=19999
TERMS=['score','dipole']


def index(d,values):
    return values[np.arange(len(values)),d['axis']]


def geometry(d,rotate=False):
    image=d['image']
    difference=image[:,:,0]-image[:,:,2]
    t=image[:,:,1]
    if rotate:
        difference=difference[...,::-1]*[-1.,1.]
        t=t[...,::-1]*[-1.,1.]
    k=d['axis']
    op=index(d,d['orient'])
    projection=np.where(k==0,d['cosine'],1.)
    row=np.arange(len(k))
    raw=difference[row,:,k]
    temp=t[row,:,k]
    z=np.column_stack([raw/2.,temp/20.])
    return op,projection,z,raw[:,0]


def strata(d):
    code=np.column_stack([d['cell'],d['axis'],d['orient'],d['hit']])
    return np.unique(code,axis=0,return_inverse=True)[1]


def frequencies(d,keep=None):
    counts=np.bincount(2*d['axis']+d['label'],weights=keep,minlength=4).reshape(2,2)
    if np.any(counts<=0.):
        raise ArithmeticError('no support')
    return np.log(counts/counts.sum(axis=1,keepdims=True))


def scores(d,geo,b,prior):
    op,projection,z,_=geo
    v=op*projection*(z@b[3:])
    null=prior[d['axis']]
    alt=log_softmax(null+v[:,None]*[1.,-1.],axis=1)
    return (alt-null)/l.LOG2,null,alt


def signed(d,geo,group):
    """Numerator and denominator for both labels. Stratum means are fixed by permutations."""
    op,projection,_,raw=geo
    s=op[:,None]*[1,-1]
    np.testing.assert_equal(l.at(s,d['label']),d['sign'])
    mu=np.bincount(group,d['sign'])/np.bincount(group)
    z=s-mu[group,None]
    return z*raw[:,None],z*s*projection[:,None]


def pair(z):
    return np.stack([z[...,0],z[...,1]/z[...,2]],axis=-1)


def reference(d,geo,delta,reps=REPS):
    group=strata(d)
    num,wt=signed(d,geo,group)
    q=np.stack([delta,num,wt],axis=-1)
    obs=l.at(q,d['label'])
    result=x.randomize(q,d['label'],group,reps,seed=584681)
    if np.min(result['draws'][:,2])<=0:
        raise ArithmeticError('no varying signs')
    return obs,pair(result['draws']),result


def bcells(b,d,width,offset):
    if width==6. and offset==0.:
        return b['cell'],d['cell']
    sky=p.m.x.coordinates(d['site'][:,1],d['site'][:,0])
    return c.coarse(b,width,offset),rs.sky_blocks(*sky,width,offset)


def full(b,a,d,width=6.,offset=0.):
    """B source data for slopes, A source data for intercepts, A target data for scores."""
    left,base=bcells(b,a,width,offset)
    _,right=bcells(b,d,width,offset)
    cells=np.unique(np.r_[left,base,right])
    mat=c.design(b,'difference_T')[-1]
    co=l.fit(mat,b['label'])
    prior=frequencies(a)
    geo=geometry(d)
    y=d['label']
    delta,null,alt=scores(d,geo,co,prior)
    num,wt=signed(d,geo,strata(d))
    value=np.column_stack([l.at(delta,y),l.at(num,y),l.at(wt,y)])
    point=pair(value.mean(axis=0))
    size=np.zeros((len(cells),3),int)
    loo=np.zeros((len(cells),2))
    fixed=np.zeros_like(loo)
    for k,hid in enumerate(cells):
        lfit,afit,test=left!=hid,base!=hid,right!=hid
        size[k]=[(~mask).sum() for mask in (lfit,afit,test)]
        bco=l.fit(mat,b['label'],lfit,co) if size[k,0] else co
        acount=frequencies(a,afit) if size[k,1] else prior
        fixed[k]=pair(value[test].mean(axis=0))
        loo[k]=fixed[k]
        if size[k,0] or size[k,1]:
            adj=scores(d,geo,bco,acount)[0]
            loo[k,0]=l.at(adj,y)[test].mean()
    return dict(cells=cells,size=size,point=point,loo=loo,se=l.jackknife(point,loo)[0],
             fixed=l.jackknife(point,fixed[size[:,2]>0])[0],prior=prior,co=co,
             delta=delta,null=null,alt=alt)


def record(out,key,r,d):
    y=d['label']
    terms,null,sim=reference(d,geometry(d),r['delta'])
    np.testing.assert_allclose(pair(terms.mean(axis=0)),r['point'])
    for k,name in enumerate(TERMS):
        rand=null[:,k]
        point=r['point'][k]
        out['test'].append(dict(**key,term=name,value=point,se=r['se'][k],fixed=r['fixed'][k],
            low=r['loo'][:,k].min(),high=r['loo'][:,k].max(),strata=sim['groups'],
            variable=sim['variable'],null=rand.mean(),sd=rand.std(ddof=1),upper=rand.max(),
            reps=REPS,p=(1+(rand>=point-1.e-12).sum())/(REPS+1)))
    for j,label in enumerate(['count','transfer']):
        z=r['null'] if j==0 else r['alt']
        pred=z.argmax(axis=1)
        acc=pred==y
        out['metrics'].append(dict(**key,model=label,bits=-l.at(z,y).mean()/l.LOG2,accuracy=acc.mean(),
            balanced=.5*(acc[y==0].mean()+acc[y==1].mean()),confidence=np.exp(z.max(axis=1)).mean(),
            brier=((np.exp(z[:,0])-(1-y))**2).mean()))
    for k,cell in enumerate(r['cells']):
        n=r['size'][k]
        out['deletions'].append(dict(**key,cell=cell,removed_b=n[0],removed_a=n[1],removed_test=n[2],
               score=r['loo'][k,0],dipole=r['loo'][k,1]))
    for k,v in enumerate(r['co'][3:]):
        out['slopes'].append(dict(**key,map='difference' if k<4 else 'temperature',low=4+k%4,weight=v))
    for j,name in enumerate(['west','north']):
        out['slopes'].append(dict(**key,map=name+'_prior',low=None,weight=np.exp(r['prior'][j,0])))


def checks(out,tag,d,r):
    for rotate in [False,True]:
        geo=geometry(d,rotate)
        num,wt=signed(d,geo,strata(d))
        delta=scores(d,geo,r['co'],r['prior'])[0]
        values=l.at(np.stack([delta,num,wt],axis=-1),d['label'])
        for name,k in [('all',np.ones(len(num),bool)),('miss',~d['hit']),('hit',d['hit']),
                       ('west',d['axis']==0),('north',d['axis']==1)]:
            _,n,z=rs.counts(d['cell'][k],values[k])
            avg,_,loo=rs.summarize(n,z)
            point=pair(avg)
            se=l.jackknife(point,pair(loo))[0]
            out['checks'].append(dict(tag=tag,rotation=int(rotate),sample=name,fields=k.sum(),cells=len(n),
                varying=(values[k,2]>0).sum(),weight=z[:,2].sum(),score=point[0],se=se[0],
                dipole=point[1],dipole_se=se[1]))


def run():
    tags=p.q.rp.TAGS
    A={tag:h.select(h.collect(tag)) for tag in tags}
    B={tag:x.select(e.collect(tag)) for tag in tags}
    out={k:[] for k in ['test','deletions','metrics','checks','slopes','grids']}
    for i,tag in enumerate(tags):
        source=tags[1-i]
        b,a,d=B[source],A[source],A[tag]
        key=dict(tag=tag,training=source,slopes=len(b['label']),baseline=len(a['label']),fields=len(d['label']))
        r=full(b,a,d)
        record(out,key,r,d)
        checks(out,tag,d,r)
        print(key,r['point'],r['se'],flush=True)
        for w,f in [(12.,0.),(18.,9.)]:
            z=full(b,a,d,w,f)
            np.testing.assert_allclose(z['point'],r['point'])
            for j,name in enumerate(TERMS):
                out['grids'].append(dict(tag=tag,width=w,offset=f,cells=len(z['cells']),term=name,
                    value=z['point'][j],se=z['se'][j],fixed=z['fixed'][j]))
    assert len(out['test'])==4
    for row,holm in zip(out['test'],rs.holm([v['p'] for v in out['test']]),strict=True):
        row['holm']=holm
    for key,v in out.items():
        h.a.h.write('axis_'+key,v)


if __name__=='__main__':
    run()
