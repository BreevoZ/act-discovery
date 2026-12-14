import numpy as np
from actx import detector_model as b


def sample():
    rng=np.random.default_rng(7542)
    n=11
    count=150
    hit=rng.random((64,3,7))<.28
    det=rng.integers(0,64,count)
    hit[:,0]=hit[:,1:].any(axis=1)
    return dict(det=det,hit=hit[det],cell=rng.integers(0,n,count),block=np.arange(n),
        q=rng.uniform(.8,2.,size=(n,3)),h=rng.normal(size=(n,3,2,3)),
        pairs=rng.integers(0,12,size=(count,3)),clean=det%4!=0,
        table=rng.normal(size=(count,3,7,22)))


def test_detector_and_area():
    data=sample()
    for field in b.FIELDS:
        meta=b.info(data,field)
        a,o,p=b.detector(data,meta)
        for metric,truth in zip(['observed','predicted','residual'],[o,p,o-p]):
            term,score=b.summary(data,meta,metric,True)
            np.testing.assert_allclose(term.sum(axis=0),truth.sum(axis=0),atol=2.e-13)
            np.testing.assert_allclose(term[:,:,:,0],term[:,:,:,1]-term[:,:,:,2],atol=2.e-13)
            np.testing.assert_allclose(score.sum(axis=0),0.,atol=2.e-13)
            for old,new in zip((term,score),b.summary(data,meta,metric)):
                np.testing.assert_allclose(old[:,:,0,0],new,atol=2.e-13)


def test_derivative_and_deletion():
    data=sample()
    meta=b.info(data,'clean')
    total,obs,pred=b.detector(data,meta)
    raw=b.make(data,meta)
    def direct(w):
        tab=raw*w[meta['cell'],None,None,None,None]
        q=w@data['q']
        h=np.einsum('n,nbwi->bwi',w,data['h'])@b.d.t.al.TRACE
        val=tab.sum(axis=0)
        center=np.einsum('bwi,bifu->bwfu',h/q[:,None,None],val[:,:3])
        product=val[:,3:5]+val[:,5:]-center
        return np.einsum('db,bfu->dfu',b.m.DESIGN,(product[:,0]-product[:,1])/q[:,None,None])
    terms,score=b.summary(data,meta)
    ref=direct(np.ones(len(terms)))
    np.testing.assert_allclose(ref,terms.sum(axis=0),atol=1.e-12)
    h=1.e-4
    ray=np.random.default_rng(275).normal(size=len(terms))
    plus,minus=[direct(1.+t*ray) for t in [h,-h]]
    np.testing.assert_allclose((plus-minus)/(2*h),np.einsum('n,ndfu->dfu',ray,score),
                                atol=5.e-8,rtol=1.e-7)
    j=np.argmax(meta['counts'])
    assert meta['counts'][j]>1
    sub=data.copy()
    sub['clean']=data['clean']&(data['det']!=meta['det'][j])
    delta=b.summary(sub,b.info(sub,'clean'))[0].sum(axis=0)-ref
    np.testing.assert_allclose(delta,(pred-obs)[j,:,0,0],atol=1.e-13)

def test_object_fields():
    from actx import detector_stats as a
    data=sample()
    meta=b.info(data,'clean')
    res=b.detector(data,meta)
    rows=list(a.objects(meta,*res,{}))
    np.testing.assert_array_equal([line['strict_pairs'] for line in rows],meta['pairs'][:,2])
    np.testing.assert_allclose([line['local'] for line in rows],
                          [line['strict']-line['compose'] for line in rows],atol=2.e-13)
