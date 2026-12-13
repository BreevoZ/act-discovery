"""Z24d. Decompose the strict-near change into central and offset requirements."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import even_offsets as o,even_bound_sky as s,even_offset_stats as st
from .compact import signature,write_csv
from .inference import group_sum,holm
from .pair_reference import cached

OUT=o.OUT
STAGES=['usual','strict_center','usual_pairs','both','joint','lost']
SIGNAL=['center','symmetric','odd','quadratic']
PAIRS=[('strict_center','usual'),('usual_pairs','usual'),('both','strict_center'),
       ('both','usual_pairs'),('joint','both'),('joint','strict_center'),
       ('joint','usual'),('joint','lost'),('joint','joint_usual'),('joint_usual','both')]
FIELDS=o.FIELDS


def fit(tab,q,cube,normal,strict,penalty):
    usual,p=o.select(normal,'near')
    tight,h=o.select(strict,'near')
    active=usual&strict[:,0]
    if (tight&~active).any() or (q==0.).any():
        raise ValueError('mask logic')
    which=[active,tight,active&~tight]
    info=np.zeros((len(which),len(o.d.INFO)))
    total=np.zeros((4,len(SIGNAL),2,4))
    w=np.zeros((len(q),3))
    for i,use in enumerate(which):
        if not use.any():
            continue
        meta,r=o.d.fit(tab.iloc[use],q[use],[penalty])
        info[i]=meta[0]
        w[use,i]=r[:,0]
        y,_=o.predict(cube[use],p[use],'near')
        total[i]=(r[:,0]@y.reshape(len(y),-1)).reshape(len(SIGNAL),2,4)
        if i==1:
            z,_=o.predict(cube[use],h[use],'near')
            total[3]=(r[:,0]@z.reshape(len(z),-1)).reshape(len(SIGNAL),2,4)
            np.testing.assert_allclose(z[:,0],y[:,0])
    gram=w.T@w
    return dict(info=info,total=total,gram=gram)


def extra(block,penalty):
    start=monotonic()
    ms=o.ms
    stamp=signature(Path(__file__),Path(o.__file__),Path(ms.__file__),o.d.key(),penalty,
        ms.v.d.key('lrg'),ms.sp.path('lrg'),ms.sky.filename('lrg'),
        Path(ms.sp.__file__),Path(ms.sky.__file__),ms.sky.RA,SIGNAL)
    data=None
    parts=[]
    with ThreadPoolExecutor(max_workers=o.d.WORKERS) as pool:
        for first in range(0,len(block),o.d.CHUNK):
            batch=block[first:first+o.d.CHUNK]
            def build():
                nonlocal data
                if data is None:
                    tab=o.d.vd.sample('lrg')
                    b,by,q,_,_,use,cube,valid,strict=ms.prepare()
                    np.testing.assert_array_equal(b,block)
                    data=tab,by,q,use,cube,valid,strict
                tab,by,q,use,cube,valid,strict=data
                def single(k):
                    i=by[k]
                    i=i[use[i]]
                    return dict(block=k,**fit(tab.iloc[i],q[i],cube[i],valid[i],strict[i],penalty))
                return o.stack(list(pool.map(single,batch)))
            path=o.BASE/f'eligible_{first:04d}.npz'
            z=cached(path,signature(stamp,batch),build)
            np.testing.assert_array_equal(z['block'],batch)
            parts.append(z)
            if data is not None and (first//o.d.CHUNK+1)%6==0:
                print('strict overlap',first+len(batch),'of',len(block),round(monotonic()-start,1),flush=True)
    z={k:np.concatenate([v[k] for v in parts]) for k in parts[0]}
    np.testing.assert_array_equal(z['info'][:,0,0],z['info'][:,1:,0].sum(axis=1))
    np.testing.assert_allclose(z['gram'][:,1,2],0.,atol=1.e-10)
    return z


def collect():
    block,j,meta,primary,variants=s.collect()
    offset=o.collect()
    np.testing.assert_array_equal(block,offset['block'])
    ext=extra(block,o.d.b.GRID[j])
    np.testing.assert_allclose(ext['info'][:,1],offset['info'][:,2],atol=1.e-7)
    np.testing.assert_allclose(ext['total'][:,3],offset['total'][:,2,:4],atol=1.e-7)
    def center(x):
        # B, y4, T, cib4 in plate order. Full precision on the two central samples.
        return x.reshape(len(block),6,2)[:,[0,3,1,2]].transpose(0,2,1)[:,None]
    out={'usual':(np.stack([meta[k][:,j] for k in o.d.INFO],axis=1),center(primary['score'][:,j])),
         'strict_center':(variants['info'][:,0],center(variants['score'][:,0])),
         'usual_pairs':(offset['info'][:,0],offset['total'][:,0,:4]),
         'both':(ext['info'][:,0],ext['total'][:,0]),
         'joint':(ext['info'][:,1],ext['total'][:,3]),
         'lost':(ext['info'][:,2],ext['total'][:,2]),
         'joint_usual':(ext['info'][:,1],ext['total'][:,1])}
    return block,out,ext['gram'].sum(axis=0)


def summarize(data):
    fitted={}
    summary=[]
    for name,(x,t) in data.items():
        a=dict(zip(o.d.INFO,x.T))
        den=a['exposure']
        use=den>1.e-9
        if abs(t[~use]).max(initial=0)>1.e-6:
            raise ValueError('empty contribution')
        D=den.sum()
        mean=t.sum(axis=0)/D
        infl=(t-den[:,None,None,None]*mean[None])/D
        np.testing.assert_allclose(infl.sum(axis=0),0.,atol=1.e-8)
        fitted[name]=mean,infl,use
        summary.append(dict(sample=name,n=a['n'].sum(),sites=a['sites'].sum(),active=use.sum(),
                   effective=D**2/a['energy'].sum(),peak=den.max()/D,angular=a['angular'].sum()/D,
                   bound=a['transport'].sum()/D,exposure=D))
    return fitted,pd.DataFrame(summary)


def compare(block,fits):
    rows=[]
    for left,right in [(name,None) for name in STAGES+['joint_usual']]+PAIRS:
        a,x,ok=fits[left]
        if right is not None:
            v,z,use=fits[right]
            stop=min(len(a),len(v))
            a,x=a[:stop]-v[:stop],x[:,:stop]-z[:,:stop]
            ok=ok|use
        for width,offset in [st.GEO[0],(18.,0.)]:
            g=st.merge_blocks(block,width,offset)
            w=group_sum(x,g)
            n=np.count_nonzero(group_sum(ok.astype(int),g))
            e=np.linalg.norm(w,axis=0)*np.sqrt(n/(n-1.))
            for i,label in enumerate(SIGNAL[:len(a)]):
                if (left,right)==('joint','joint_usual') and i==0:
                    np.testing.assert_allclose(a[i],0.,atol=1.e-9)
                    continue
                for j,rad in enumerate(o.RADII):
                    for k,field in enumerate(FIELDS):
                        mu=a[i,j,k]
                        se=e[i,j,k]
                        if se<=0.:
                            raise ValueError('empty paired error')
                        rows.append(dict(sample=left,reference=right or 'none',signal=label,
                            width=width,field=field,radius=rad,regions=n,value=mu,se=se,
                            p=2*student.sf(abs(mu/se),n-1)))
    t=pd.DataFrame(rows)
    for width in [6.,18.]:
        sel=(t.signal=='center')&(t.reference!='none')&(t['sample']!='joint_usual')&(
             t.width==width)&(t.field=='B')&(t.radius==1.5)
        if sel.sum()!=8:
            raise ValueError('center contrasts')
        t.loc[sel,'diagnostic']=holm(t.loc[sel,'p'].to_numpy())
    return t


def run():
    block,data,gram=collect()
    fits,g=summarize(data)
    t=compare(block,fits)
    order=['both','joint','lost']
    norm=np.sqrt(np.diag(gram))
    cov=pd.DataFrame([dict(first=order[i],second=order[j],gram=gram[i,j],
                   cosine=gram[i,j]/norm[i]/norm[j]) for i in range(3) for j in range(i,3)])
    for name,tab in [('values',t),('design',g),('overlap',cov)]:
        write_csv(OUT/f'even_strict_{name}.csv',tab)
    print(g.round(5).to_string(index=False))
    print(cov.round(5).to_string(index=False))
    print(t[(t.signal=='center')&(t.width==6.)&(t.field=='B')&(t.radius==1.5)][
          ['sample','reference','value','se','p','diagnostic']].round(6).to_string(index=False))


if __name__=='__main__':
    run()
