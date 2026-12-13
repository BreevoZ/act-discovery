"""Z12c. Width at a fixed observed multiplicity with another redshift survey."""
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import width_xray as x,selection_rings as rings
from .compact import signature,write_npz
from .geometry import ARCMIN

m,w,c,cs,cm=x.wm,x.w,x.c,x.cs,x.cm
OUT=w.OUT
BASE=w.BASE/'union'
TAGS=['cmass','low']
OTHER={'cmass':'low','low':'cmass'}
LEVELS=['original','projected','close','both','paired']
SENSITIVITY=['main','one','wide','ten_arcsec','coverage']
ALL=['B_close','B_wing','B_far','B_projected']
ACT=['act','act_best','y4','cib4','triple','temp']


def interior(a):
    lo,hi=w.LIMITS['cmass']
    u=c.C*np.log1p(a.z.values)
    return (u>=c.C*np.log1p(lo)+6000.)&(u<=c.C*np.log1p(hi)-6000.)


def northern(ref):
    a=ref[interior(ref)&(ref.dec.values>25.)].copy()
    a['block']=w.vd.cells(a)
    a=a.loc[a.groupby('block').id.transform('size')>=300]
    return a.sort_values('block',kind='stable',ignore_index=True)


def reference(tag):
    t=w.vd.catalog(w.tracer(OTHER[tag]))
    lo,hi=w.LIMITS['cmass']
    return t[(t.z>lo)&(t.z<hi)].reset_index(drop=True)


def separation(a,b):
    tree=cKDTree(c.points(a.ra.values,a.dec.values))
    h=tree.query(c.points(b.ra.values,b.dec.values),workers=4)[0]
    return 120*np.arcsin(h*.5)/ARCMIN


def combine(a,b,keep):
    cols=['ra','dec','id','weight','z']
    left=a[cols]
    right=b.loc[keep,cols].copy()
    if (left.id<0).any() or (right.id<0).any():
        raise ValueError('nonnegative IDs required')
    right['id']=-right.id-1
    r=pd.concat([left,right],ignore_index=True)
    if not r.id.is_unique:
        raise ValueError('survey namespace')
    return r


def joint_counts(ref,extra,centers,a_counts):
    """Union minus A. Subtract only additive, unnormalized counts, distances and weights."""
    both=w.Neighbors(ref).count(centers)
    delta=both-a_counts
    if np.min(delta)<-1.e-8:
        raise ValueError('lost a neighbor in union')
    check=delta[:,:,[0,2,3,6,7]]
    if not np.array_equal(check,np.round(check)):
        raise ValueError('noninteger count')
    # Independent binning of the angular counts for 2,048 centers.
    check_ids=np.linspace(0,len(centers)-1,min(2048,len(centers))).astype(int)
    probe=centers.iloc[check_ids]
    t=rings.Counts(extra.ra,extra.dec,extra.weight,w.EDGES)
    expected=t.count(probe.ra,probe.dec)
    np.testing.assert_allclose(delta[check_ids][:,:,[1,0]],expected,rtol=1.e-11,atol=1.e-9)
    return delta


def outcomes(a,y,clusters):
    incidence=x.matches(a,clusters,True)[0]
    q={name:y[:,w.CHANNELS.index(name+'_2.1')] for name in ['y4','cib4','triple']}
    return dict(act=incidence['any3'],act_best=incidence['best'],**q,
                temp=y[:,w.CHANNELS.index('tsznull_2.1')])


def estimate(a,primary,other,coverage,outcome,variant,levels):
    wide=variant=='wide'
    g,f,terms=w.controls(a,primary,wide=wide)
    terms['coverage']=coverage
    k=g[:,2:].sum(axis=1)
    chosen=(k>0)&(coverage>=(10 if variant=='coverage' else 5))
    if variant=='one':
        chosen&=k==1
    b=other[:,2 if wide else 1:4].sum(axis=1)
    kb,nb=b[:,2],b[:,0]
    values=dict(B_close=kb,B_wing=b[:,3],B_far=b[:,6],B_projected=nb,**outcome)
    if np.any(kb>nb) or np.any(b[:,3]>kb):
        raise ValueError('nested comparison')
    ans={}
    for level in levels:
        keys=g
        if level in ('projected','both'):
            keys=np.c_[keys,nb.astype(np.int64)]
        if level in ('close','both','paired'):
            keys=np.c_[keys,kb.astype(np.int64)]
        ok=chosen&(kb>0) if level=='paired' else chosen
        names=[key for key in values if not (key=='B_close' and level in ('close','both','paired'))
               and not (key=='B_projected' and level in ('projected','both'))]
        mat=m.gram(keys,f,terms,np.column_stack([values[key] for key in names]),ok)
        p=len(mat.order)
        E=[]
        sign=[]
        for j,key in enumerate(names):
            ix=[*range(p+1),p+1+j]
            v=cs.View(mat.blocks,mat.n,mat.variance[:,ix][:,:,ix])
            E.append(x.estimate(v))
            sign.append(cs.sign_check(v,seed=471389) if (variant=='main' and key in ['B_close','act','y4','B_wing']) else np.nan)
        def concat(k):
            return np.concatenate([getattr(e,k) for e in E],axis=-1)
        meta=dict(**mat.data,centers_A=len(a),angular_a=g[ok,1].sum(),close_a=k[ok].sum(),
                  wing_a=f[ok].sum(),angular_b=nb[ok].sum(),close_b=kb[ok].sum(),
                  wing_b=b[ok,3].sum(),cover=coverage[ok].mean())
        t={name:np.asarray(val) for name,val in meta.items()}
        t.update(n=mat.n,block=mat.blocks,fields=np.array(names),value=concat('value'),
                 score=concat('score'),deleted=concat('deleted'),sign=np.asarray(sign))
        ans[level]=t
    return ans


def decode(t):
    b,n=t['block'],t['n']
    names=t['fields'].tolist()
    h,v,d=t['score'],t['value'],t['deleted']
    if (v.shape!=(len(names),) or h.shape!=(len(b),len(names)) or d.shape!=h.shape or
        not np.isfinite(h+d).all() or not np.isfinite(v).all() or np.any(np.diff(b)<=0) or
        n.sum()!=t['centers']):
        raise ValueError('invalid union regression')
    e=cm.Estimate(b,n>0,n>0,names,v,h,d)
    return e,n,t['sign'],{k:a.item() for k,a in t.items() if a.ndim==0}


def read(path,key):
    with np.load(path,allow_pickle=False) as z:
        arrays={k:z[k] for k in z.files if k not in ('ident','digest')}
        if str(z['ident'])!=key or str(z['digest'])!=signature(*arrays.values()):
            raise ValueError('inconsistent counter-survey inputs')
    levels=list(dict.fromkeys(k.split('__')[0] for k in arrays))
    return {level:decode({k.split('__')[1]:v for k,v in arrays.items() if k.startswith(level+'__')})
            for level in levels}


def dependencies():
    return signature(Path(__file__),Path(m.__file__),Path(x.__file__),Path(cs.__file__),
        Path(rings.__file__),Path(rings.__file__).with_suffix('.cpp'),
        *(w.key(tag) for tag in TAGS),*(x.raw(k) for k in x.REFS),x.DATA/'checksums.json')


def build(tag,place,variants,ref,other,dist,clusters,a,y=None):
    use=interior(a)
    centers=a.loc[use].reset_index(drop=True)
    survey=rings.Counts(other.ra,other.dec,other.weight,[0,10,20])
    cover=survey.count(centers.ra,centers.dec)[:,1,1]
    del survey
    out=outcomes(centers,y[use],clusters) if place=='act' else {}
    base=w.Neighbors(ref).count(centers)
    for cut in [3.,10.]:
        chosen=[k for k in variants if (k=='ten_arcsec')==(cut==10.)]
        if not chosen:
            continue
        left=dist>cut
        unique=other[left]
        joint=combine(ref,other,left)
        alt=joint_counts(joint,unique,centers,base)
        del joint
        for v in chosen:
            levels=LEVELS if v=='main' else ['original','projected','close']
            group=estimate(centers,base,alt,cover,out,v,levels)
            arrays={}
            for level,reg in group.items():
                reg.update(reference_a=np.asarray(len(ref)),reference_b=np.asarray(len(other)),
                           exclusive=np.asarray(len(unique)))
                decode(reg)
                arrays.update({level+'__'+k:a for k,a in reg.items()})
            yield v,arrays
        del alt


def run():
    start=monotonic()
    base=dependencies()
    outcomes={}
    catalogs=None
    for tag in TAGS:
        for place,variants in [('act',SENSITIVITY),('north',['main'])]:
            paths={v:BASE/f'{tag}_{place}_{v}.npz' for v in variants}
            keys={v:signature(base,tag,place,v) for v in variants}
            todo=[k for k in variants if not paths[k].exists()]
            if todo:
                if catalogs is None:
                    catalogs=x.catalogs()
                a,r,y=w.population(tag)
                t=reference(tag)
                distance=separation(r,t)
                if place=='north':
                    a=northern(r)
                    y=None
                print(tag,place,len(a),len(r),len(t),np.sum(distance>3.),round(monotonic()-start,1),flush=True)
                for v,arrays in build(tag,place,todo,r,t,distance,catalogs[1],a,y):
                    write_npz(paths[v],ident=keys[v],digest=signature(*arrays.values()),**arrays)
                del a,r,y,t
            for v in variants:
                regs=read(paths[v],keys[v])
                for name,entry in regs.items():
                    outcomes[tag,place,v,name]=entry
                print(tag,place,v,regs['original'][-1]['eligible'],round(monotonic()-start,1),flush=True)
    return outcomes


if __name__=='__main__':
    run()
