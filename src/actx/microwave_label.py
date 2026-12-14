"""Z55. Four possible assignments given the same sky measurement."""
import numpy as np
from . import microwave_label_pixel as p

rs=p.rs
MAPS=p.m.MAPS
MODELS=['count','temperature','all']
FEATURES=[[],[MAPS.index('tsznull')],list(range(4))]
LOG2=np.log(2.)
LABELS=['ff','fo','of','oo']
SIMPLE=np.eye(4)[:,:3]
SIGNS=99999


def subset(d,k):
    return {a:v[k] for a,v in d.items()}


def samples(tag):
    d=p.collect(tag)
    return {key:subset(d,k) for key,k in [('miss',~d['hit']),('hit',d['hit']),('combined',slice(None))]}


def features(image,orient,cosine):
    """West coordinate offsets have smaller physical projection away from Dec zero."""
    x=image/p.SCALES[None,:,None]*orient[:,None,:]
    x[:,:,0]*=cosine[:,None]
    return p.CLASSES@x.swapaxes(1,2)


def design(z,maps):
    b=np.broadcast_to(SIMPLE,(*z.shape[:2],3))
    return np.ascontiguousarray(np.concatenate([b,z[:,:,maps]],axis=2))


def candidates(d,image=None):
    z=features(d['image'] if image is None else image,d['orient'],d['cosine'])
    return [design(z,maps) for maps in FEATURES]


def softmax(x,b):
    """Return log probabilities, with row offsets removed."""
    z=(x.reshape(-1,len(b))@b).reshape(x.shape[:2])
    z-=z.max(axis=1,keepdims=True)
    return z-np.log(np.exp(z).sum(axis=1,keepdims=True))


def at(z,y):
    return z[np.arange(len(y)),y]


def derivatives(x,y,w,b):
    """Penalized sum loss, gradient and Hessian."""
    log=softmax(x,b)
    prob=np.exp(log)
    flat=x.reshape(-1,len(b))
    mean=np.einsum('ij,ijk->ik',prob,x)
    h=flat.T@((w[:,None]*prob).reshape(-1,1)*flat)-mean.T@(w[:,None]*mean)
    h[np.diag_indices(len(b))]+=np.arange(len(b))>=3
    g=(mean-at(x,y)).T@w
    g[3:]+=b[3:]
    return .5*(b[3:]@b[3:])-w@at(log,y),g,h


def fit(x,y,keep=None,start=None):
    """Direct solution for intercepts, damped Newton otherwise."""
    w=np.ones(len(y)) if keep is None else np.asarray(keep,dtype=float)
    n=np.bincount(y,weights=w,minlength=4)
    if len(n)!=4 or n.min()<=0 or np.any(w<0):
        raise ValueError('class support')
    b=np.r_[np.log(n[:3]/n[3]),np.zeros(x.shape[2]-3)]
    if len(b)==3:
        return b
    if start is not None:
        b=start.copy()
    for _ in range(60):
        f,g,h=derivatives(x,y,w,b)
        if np.max(abs(g))<=2.e-10*n.sum():
            return b
        direction=np.linalg.solve(h,g)
        slope=g@direction
        if not np.isfinite(slope) or slope<=0.:
            raise ArithmeticError('Newton direction')
        step=1.
        while step>1.e-12:
            candidate=b-step*direction
            value=.5*np.sum(candidate[3:]**2)-w@at(softmax(x,candidate),y)
            if value<=f-1.e-4*step*slope+5.e-14*f:
                b=candidate
                break
            step*=.5
        else:
            raise ArithmeticError('no descent')
    raise ArithmeticError('Newton convergence')


def train(x,y,keep=None,start=None):
    if start is None:
        start=[None]*len(x)
    return [fit(a,y,keep,b) for a,b in zip(x,start,strict=True)]


def predict(x,b):
    return np.stack([softmax(a,v) for a,v in zip(x,b,strict=True)],axis=1)


def true_scores(z,y):
    return z[np.arange(len(y)),:,y]/LOG2


def gains(z,y):
    point=true_scores(z,y)
    return point[:,2:]-point[:,:2]


def jackknife(value,deletions):
    n=len(deletions)
    if n<3:
        raise ValueError('too few blocks')
    dif=deletions.mean(axis=0)-deletions
    pseudo=value+(n-1.)*dif
    return np.sqrt((n-1.)*np.mean(dif**2,axis=0)),pseudo


def transfer(a,b,cells=None,construct=candidates):
    """Delete geographic blocks from both data sets, retraining where needed."""
    train_cell,test_cell=(a['cell'],b['cell']) if cells is None else cells
    u,v=construct(a),construct(b)
    codes=np.union1d(train_cell,test_cell)
    co=train(u,a['label'])
    pred=predict(v,co)
    point=gains(pred,b['label'])
    mean=point.mean(axis=0)
    loo=np.zeros((len(codes),2))
    joint=np.zeros((len(codes),sum(map(len,co))))
    n=np.zeros((len(codes),2),int)
    for k,cell in enumerate(codes):
        left,right=train_cell!=cell,test_cell!=cell
        n[k]=[(~left).sum(),(~right).sum()]
        if n[k,0]:
            fitco=train(u,a['label'],left,co)
            effect=gains(predict(v,fitco),b['label'])
        else:
            effect,fitco=point,co
        joint[k]=np.concatenate(fitco)
        loo[k]=effect[right].mean(axis=0)
    se,pseudo=jackknife(mean,loo)
    coef_se=jackknife(np.concatenate(co),joint[n[:,0]>0])[0]
    _,counts,values=rs.counts(test_cell,point)
    conditional=rs.summarize(counts,values)[1]
    return dict(co=co,pred=pred,mean=mean,error=se,conditional=conditional,loo=loo,
           pseudo=pseudo,se=coef_se,cells=codes,n=n)


def diagnostics(out,key,y,pred):
    for j,name in enumerate(MODELS):
        log=pred[:,j]
        prob=np.exp(log)
        guess=prob.argmax(axis=1)
        confidence=prob.max(axis=1)
        correct=guess==y
        c=np.bincount(y*4+guess,minlength=16).reshape(4,4)
        ref=dict(**key,model=name)
        ave=np.diag(c)/c.sum(axis=1)
        brier=((prob-np.eye(4)[y])**2).sum(axis=1).mean()
        bins=np.minimum(np.floor((confidence-.25)*8+1.e-12).astype(int),5)
        ece=0.
        for k in np.unique(bins):
            ok=bins==k
            acc=correct[ok].mean()
            expect=confidence[ok].mean()
            ece+=ok.mean()*abs(acc-expect)
            out['confidence'].append(dict(**ref,low=.25+k/8.,high=.375+k/8.,
                count=ok.sum(),accuracy=acc,expected=expect))
        q=np.percentile(confidence,[10,50,90,99])
        out['metrics'].append(dict(**ref,bits=-at(log,y).mean()/LOG2,brier=brier,
             accuracy=correct.mean(),balanced=ave.mean(),confidence=confidence.mean(),
             p10=q[0],median=q[1],p90=q[2],p99=q[3],ece=ece))
        for k,label in enumerate(LABELS):
            out['confusion'].append(dict(**ref,truth=label,recall=ave[k],**dict(zip(LABELS,c[k]))))


def record(out,key,result):
    r=result
    left,right=(r['n']>0).T
    trials=r['pseudo']
    sign=rs.sign(trials/np.linalg.norm(trials,axis=0),n=SIGNS)
    for j,against in enumerate(MODELS[:2]):
        x=r['loo'][:,j]
        out['test'].append(dict(**key,against=against,train_cells=left.sum(),test_cells=right.sum(),
             shared=(left&right).sum(),bits=r['mean'][j],se=r['error'][j],
             fixed=r['conditional'][j],low_delete=x.min(),high_delete=x.max(),signs=SIGNS,p=sign[j]))
    for k,cell in enumerate(r['cells']):
        out['deletions'].append(dict(**key,cell=cell,train_removed=r['n'][k,0],test_removed=r['n'][k,1],
               count=r['loo'][k,0],temperature=r['loo'][k,1]))
    offset=0
    for name,maps,coef in zip(MODELS,FEATURES,r['co'],strict=True):
        for val,label in zip(coef,LABELS[:3]+[MAPS[b] for b in maps],strict=True):
            out['coefficients'].append(dict(**key,model=name,term=label,estimate=val,se=r['se'][offset]))
            offset+=1
    print(key,r['mean'],r['error'],flush=True)


def run():
    tags=p.q.rp.TAGS
    d={tag:samples(tag) for tag in tags}
    out={k:[] for k in ['metrics','confidence','confusion','coefficients','test','deletions']}
    for i,tag in enumerate(tags):
        source=tags[1-i]
        for flag in ['miss','hit']:
            a,b=d[source][flag],d[tag][flag]
            if np.intersect1d(a['site'],b['site']).size:
                raise ValueError('shared training fields')
            key=dict(training=source,tag=tag,status=flag,train_size=len(a['site']),fields=len(b['site']))
            r=transfer(a,b)
            diagnostics(out,key,b['label'],r['pred'])
            record(out,key,r)
    assert len(out['test'])==8
    for line,adjusted in zip(out['test'],rs.holm([row['p'] for row in out['test']]),strict=True):
        line['holm']=adjusted
    for name,rows in out.items():
        p.a.h.write('label_'+name,rows)


if __name__=='__main__':
    run()
