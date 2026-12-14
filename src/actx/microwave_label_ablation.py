"""Z55d. Separate correlated map contributions to an out-of-region score."""
from itertools import permutations
import numpy as np
from . import microwave_label as l

p,rs=l.p,l.rs
NAMES=l.MAPS+['cib4_minus_y4','triple_minus_y4']
EXTRA=[[4],[5],[1,4],[1,5],[1,4,5]]


def variants():
    for k in range(16):
        yield [j for j in range(4) if k&(1<<j)]
    yield from EXTRA


def form(d):
    x=l.features(d['image'],d['orient'],d['cosine'])
    return np.concatenate([x,x[:,:,[2,3]]-x[:,:,[0]]],axis=-1)


def evaluate(a,b):
    x,z=form(a),form(b)
    y=b['label']
    scores=[]
    guesses=[]
    for idx in variants():
        co=l.fit(l.design(x,idx),a['label'])
        pred=l.softmax(l.design(z,idx),co)
        scores.append(l.at(pred,y)/l.LOG2)
        guesses.append(pred.argmax(axis=-1))
    return np.array(scores).T,(np.array(guesses)==y).mean(axis=1)


def increments(values):
    """Average score changes over all 4! orders of adding the maps."""
    z=np.zeros((len(values),4))
    for order in permutations(range(4)):
        k=0
        for j in order:
            nxt=k|(1<<j)
            z[:,j]+=values[:,nxt]-values[:,k]
            k=nxt
    z/=24.
    np.testing.assert_allclose(z.sum(axis=1),values[:,15]-values[:,0],atol=1.e-12)
    return z


def summary(block,z):
    _,n,total=rs.counts(block,z)
    return rs.summarize(n,total)[:2]


def run():
    tags=p.q.rp.TAGS
    data={tag:l.samples(tag) for tag in tags}
    subset=[]
    share=[]
    for i,tag in enumerate(tags):
        for flag,b in data[tag].items():
            a=data[tags[1-i]][flag]
            z,acc=evaluate(a,b)
            key=dict(tag=tag,status=flag,fields=len(z))
            gain,error=summary(b['cell'],z-z[:,:1])
            loss,sigma=summary(b['cell'],z[:,15:16]-z)
            for j,features in enumerate(variants()):
                names='+'.join(NAMES[t] for t in features) or 'count'
                subset.append(dict(**key,maps=names,accuracy=acc[j],gain=gain[j],se=error[j],
                                   missing=loss[j],missing_se=sigma[j]))
            avg,err=summary(b['cell'],increments(z))
            for j,name in enumerate(l.MAPS):
                k=15^(1<<j)
                share.append(dict(**key,map=name,alone=gain[1<<j],alone_se=error[1<<j],
                    average=avg[j],average_se=err[j],last=loss[k],last_se=sigma[k]))
    p.a.h.write('label_subsets',subset)
    p.a.h.write('label_increments',share)


if __name__=='__main__':
    run()
