"""Z42. Per-detection influence, overlap of opposite directions and geographic uncertainty."""
import numpy as np
import pandas as pd
from . import detector_model as b
from .compact import write_csv

s,d=b.s,b.d
SHIFTS=b.SHIFTS
D=b.DESIGNS
J=D.index('local')
TAGS=['negative','positive','both','neither']
PAIR=[b.I,b.J]
OFFSETS={str(k):np.eye(d.N)[j] for j,k in enumerate(SHIFTS)}
for k in [2,4,6]:
    OFFSETS['even'+str(k)]=.5*(OFFSETS[str(k)]+OFFSETS[str(-k)])
FILES=['check','survey','profile','components','mask','influence','deletion','overlap','objects']


def spread(y):
    sq=y@y
    if sq<1.e-26:
        return dict(squared=0.,effective=0.,norm=0.,peak=0.)
    return dict(squared=sq,effective=sq**2/(y**4).sum(),norm=np.sqrt(sq),
                peak=max(abs(y))/np.sqrt(sq))


def influence(y):
    eps=1.e-14
    return dict(positive=np.count_nonzero(y>eps),negative=np.count_nonzero(y<-eps),
                magnitude=abs(y).sum(),value=y.sum(),pos=y[y>0].sum(),neg=y[y<0].sum(),
                minimum=y.sum()-y.max(),maximum=y.sum()-y.min(),**spread(y))


def leave(y):
    for key,q in [('absolute',-abs(y)),('negative',y),('positive',-y)]:
        idx=np.argsort(q,kind='stable')
        total=y.sum()
        for k in [1,2,5,10,20,50,100]:
            if k>=len(y):
                continue
            v=y[idx[:k]]
            keep=y[idx[k:]]
            yield dict(order=key,k=k,value=keep.sum(),removed=v.sum(),
                fraction=v.sum()/total if abs(total)>1.e-14 else np.nan,
                energy=v@v/(y@y),**spread(keep))


def survey(data,meta):
    n=data['n'].sum(axis=0)
    c=meta['counts']
    pairs=meta['pairs'].sum(axis=0)
    return dict(groups=len(data['block']),detections=len(c),multiple=np.sum(c>1),
            pairs=pairs[0],strict_pairs=pairs[2],real=n[0,0],random=n[0,1:].sum(),
            real_strict=n[2,0],random_strict=n[2,1:].sum())


def compare(obs,pred,term,metric):
    values=dict(observed=obs,predicted=pred,residual=obs-pred)
    y=values[metric].sum(axis=0)
    np.testing.assert_allclose(y,term.sum(axis=0),atol=1.e-12)


def overlap(hit,y):
    both=hit.all(axis=1)
    def row(keep):
        l,r=y[keep].T
        return dict(n=keep.sum(),negative=l.sum(),positive=r.sum(),even=.5*(l+r).sum(),
                dot=l@r,cosine=(l@r)/np.sqrt((l@l)*(r@r)) if (l@l)*(r@r)>0 else 0.,
                sum_square=((l+r)**2).sum()/4.)
    for name,keep in zip(TAGS+['all'],[hit[:,0]&~both,hit[:,1]&~both,both,~hit.any(axis=1),np.ones(len(y),bool)]):
        yield dict(tag=name,**row(keep))


def catalog():
    with d.e.catalog.table('act') as a:
        return {k:a[k].astype(float if k!='flags' else int) for k in
            ['RADeg','decDeg','redshift','fixed_SNR','flags']}


def objects(meta,total,obs,pred,cat):
    k=meta['det']
    mask=b.masks((obs-pred)[:,J,0,0])
    for i,j in enumerate(k):
        r=dict(det=int(j),**{col:v[j] for col,v in cat.items()},
            cells=meta['counts'][i],pairs=meta['pairs'][i,0],strict_pairs=meta['pairs'][i,2])
        for label,idx in zip(['left','right'],PAIR):
            r[label+'_code']=int(meta['hit'][i,1,idx])+2*int(meta['hit'][i,2,idx])
        for l,name in enumerate(b.MASKS):
            r[name]=.5*(mask[i,l,b.I]+mask[i,l,b.J])
        for pos,key in enumerate(D):
            v=obs[i,pos,0,0,0]-pred[i,pos,0,0,0]
            r[key]=.5*(v[b.I]+v[b.J])
        r['untagged']=total[i,J,0,0]
        for key,y in [('obs',obs),('pred',pred)]:
            r[key+'_left']=y[i,J,0,0,0,b.I]
            r[key+'_right']=y[i,J,0,0,0,b.J]
        yield r


def verify(history,area,field,term,u):
    check=history[(history.area==area)&(history.field==field)&(history['mode']=='even')&
                  history.arcmin.isin([120,240,360])]
    if len(check)!=9:
        raise ValueError('historical entries')
    err=0.
    for row in check.itertuples():
        w=OFFSETS['even'+str(int(row.arcmin/60))]
        j=D.index(row.design)
        y=term[:,j,0,0,0]@w
        score=u[:,j,0,0,0]@w
        err=max(err,abs(y.sum()-row.value),abs(s.scale(score)-row.se))
    if err>1.e-12:
        raise ArithmeticError('profile difference')
    return len(check),err


def case(meta,data,area,field,cat,history,out):
    ident=dict(area=area,field=field)
    out['survey'].append(dict(**ident,**survey(data,meta)))
    total,obs,pred=b.detector(data,meta)
    for metric in b.PARTS:
        term,u=b.summary(data,meta,metric,True)
        compare(obs,pred,term,metric)
        if metric=='residual':
            count,err=verify(history,area,field,term,u)
            out['check'].append(dict(**ident,comparisons=count,error=err))
        for j,col in enumerate(D):
            for tag,w in OFFSETS.items():
                y=term[:,j,0,0,0]@w
                du=u[:,j,0,0,0]@w
                out['profile'].append(dict(**ident,design=col,metric=metric,tag=tag,value=y.sum(),se=s.scale(du)))
        for design in ['main','compose','strict','local']:
            j=D.index(design)
            w=OFFSETS['even4']
            for p,piece in enumerate(b.PIECES):
                for k,win in enumerate(b.WINDOWS):
                    y=term[:,j,p,k,0]@w
                    du=u[:,j,p,k,0]@w
                    out['components'].append(dict(**ident,design=design,metric=metric,
                        piece=piece,window=win,value=y.sum(),se=s.scale(du)))
            for y,du,name in zip(b.masks(term[:,j,0,0]).transpose(1,0,2),
                              b.masks(u[:,j,0,0]).transpose(1,0,2),b.MASKS):
                for tag in ['-4','4','even4']:
                    v=OFFSETS[tag]
                    out['mask'].append(dict(**ident,design=design,metric=metric,tag=tag,
                        mask=name,value=(y@v).sum(),se=s.scale(du@v)))
    for design in ['main','compose','strict','change','local']:
        j=D.index(design)
        x=(obs-pred)[:,j,0,0,0]
        for tag,w in OFFSETS.items():
            y=x@w
            out['influence'].append(dict(**ident,design=design,tag=tag,**influence(y)))
            if tag=='even4':
                out['deletion'].extend(dict(**ident,design=design,**r) for r in leave(y))
        hit=meta['hit'][:,0][:,PAIR]
        out['overlap'].extend(dict(**ident,design=design,**r) for r in overlap(hit,x[:,PAIR]))
    if area=='west' and field=='clean':
        out['objects'].extend(objects(meta,total,obs,pred,cat))


def finish(out):
    for key,rows in out.items():
        write_csv(s.OUT/('detector_'+key+'.csv'),pd.DataFrame(rows))


def run():
    z,prior=d.collect(read_only=True)
    out={name:[] for name in FILES}
    history=pd.read_csv(s.OUT/'sweep_symmetry.csv')
    cat=catalog()
    for area in b.AREAS:
        data=b.cells(z,prior,area,'A')
        for field in b.FIELDS:
            meta=b.info(data,field)
            case(meta,data,area,field,cat,history,out)
    print(pd.DataFrame(out['survey']).to_string(index=False))
    print(pd.DataFrame(out['influence']).query("tag=='even4' and area=='west' and field=='clean'").to_string(index=False))
    finish(out)


if __name__=='__main__':
    run()
