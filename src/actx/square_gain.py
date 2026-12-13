"""Z25b. Optical profiles of nuisance response capable of leaking into distinct-label scores."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import velocity_square_stats as a
from .inference import group_sum,holm
from .compact import write_csv

OUT=a.OUT
m=a.m
PRIMARY=[(f,r) for f in ['y4','cib4'] for r in [1.5,2.1]]


def context(g):
    w=g[:,0,0]
    if len(w)<4 or w.min()<=0. or not np.isfinite(g).all():
        raise ValueError('D exposure')
    slope=g[:,1,0]/w
    center=np.average(slope,weights=w)
    h=slope-center
    within=g[:,1,1]-slope*g[:,1,0]
    if within.min()<0. or not within.sum()>0. or not w@h**2>1.e-10*within.sum():
        raise ValueError('no identifiable contrast')
    return w,slope,h,within


def gain(w,s,t):
    """Minimize weighted dispersion of nonnegative gains with mean 1 and E[gain*s]=t.

    KKT gives the positive part of an affine function. Start with all regions active.
    If a trial solution goes negative, move its cutoff in the direction of the tilt.
    """
    w=np.asarray(w,float)
    s=np.asarray(s,float)
    if w.shape!=s.shape or w.ndim!=1 or not len(w) or w.min()<=0. or not np.isfinite([w,s]).all() or not np.isfinite(t):
        raise ValueError('gain constraints')
    if not s.min()<=t<=s.max():
        return None
    p=w/w.sum()
    if t in (s.min(),s.max()):
        return (s==t)/p[s==t].sum()
    active=np.ones(len(p),bool)
    for _ in range(1+len(s)):
        mass=p[active].sum()
        mean=p[active]@s[active]/mass
        h=s-mean
        v=p[active]@(h[active]**2)
        if v<=0.:
            raise ArithmeticError('singular support')
        tmp=1./mass+((t-mean)/v)*h
        new=tmp>0.
        if np.array_equal(new,active):
            ans=np.maximum(tmp,0.)
            np.testing.assert_allclose([p@ans,p@(ans*s)],[1.,t],atol=1.e-9,rtol=1.e-9)
            return ans
        if np.any(new&~active):
            raise ArithmeticError('gain support did not contract')
        active=new
    raise ArithmeticError('gain optimizer failed')


def general(g,s,cols):
    """X and one or more area-scaled D columns, given residual Gram and score."""
    G,K=np.shape(cols)
    x=np.zeros((G,2,K+1))
    x[:,1,0]=1.
    x[:,0,1:]=cols
    t=x.transpose(0,2,1)
    gram=t@g@x
    score=t@s
    full=gram.sum(axis=0)
    if np.linalg.cond(full)>1.e9:
        raise ArithmeticError('weak profile')
    inv=np.linalg.inv(full)
    value=inv@score.sum(axis=0)
    influence=inv@(score-gram@value)
    np.testing.assert_allclose(influence.sum(axis=0),0.,atol=1.e-8)
    return value,influence,1./inv[0,0]


def pieces(g,s):
    w,b,h,r=context(g)
    W=w.sum()
    H=w@h**2
    I=r.sum()
    joint,u,loo=a.joint(g,s)
    score=s[:,1]-b[:,None]*s[:,0]
    local,v,loo_l=a.scalar(r,score)
    spread=np.sqrt(H/W)
    added,inf,info=general(g,s,np.column_stack([np.ones(len(b)),h/spread]))
    trend=h@s[:,0]/H
    contrast=joint[1]-local
    signal=trend*H/(I+H)
    np.testing.assert_allclose(added[0],local,atol=1.e-10)
    np.testing.assert_allclose(inf[:,0],v,atol=1.e-10)
    np.testing.assert_allclose(info,I,rtol=1.e-10)
    np.testing.assert_allclose(added[2],(trend-local)*spread,atol=1.e-10)
    np.testing.assert_allclose(signal+local*(I/(I+H)),joint[1],atol=1.e-10)
    np.testing.assert_allclose(contrast,(trend-local)*H/(I+H),atol=1.e-10)
    scale=np.sqrt(W*H)/(I+H)
    return dict(pool=joint[1],local=local,delta=contrast,within_part=local*I/(I+H),
                mix_part=signal,gain_mean=s[:,0].sum(axis=0)/W,
                gain_per_sd=added[2],free_rms=abs(joint[1])/scale,
                loo_min=(loo[:,1]-loo_l).min(axis=0),loo_max=(loo[:,1]-loo_l).max(axis=0)),u[:,1]-v


def positive(g,s):
    """Test whether a nonnegative D response alone can produce both pooled coefficients."""
    w,b,h,r=context(g)
    W=w.sum()
    out=[]
    for j in range(s.shape[2]):
        mean=s[:,0,j].sum()/W
        goal=s[:,1,j].sum()/(mean*W) if mean>0. else np.nan
        response=gain(w,b,goal) if mean>0. else None
        row=dict(target=goal,minimum=b.min(),maximum=b.max(),positive=int(response is not None))
        if response is not None:
            trial=g[:,:,0]*(mean*response[:,None])
            np.testing.assert_allclose(trial.sum(axis=0),s[:,:,j].sum(axis=0),atol=1.e-7,rtol=1.e-9)
            row.update(cv=np.sqrt(w@(response-1.)**2/W),peak=response.max(),
                       active=np.count_nonzero(response),at_floor=w[response==0.].sum()/W)
        out.append(row)
    return out


def diagnostic(g,s,profile):
    w,b,h,r=context(g)
    W=w.sum()
    H=w@h**2
    full=H+r.sum()
    rows=[]
    for name,f in profile.items():
        if f.min()<=0. or not np.isfinite(f).all():
            raise ValueError('optical gain must be positive')
        mult=f/(w@f/W)
        direct=(w*h)@mult/full
        sd=np.sqrt(w@(mult-1.)**2/W)
        rho=direct*full/(sd*np.sqrt(W*H)) if sd>1.e-10 else 0.
        for label,cols in [('replace',mult[:,None]),('augment',np.column_stack([np.ones(len(w)),mult]))]:
            if name=='constant' and label=='augment':
                continue
            t,u,info=general(g,s,cols)
            peak=mult.max()
            change=(s[:,0].sum(axis=0)/W)*direct
            err=np.linalg.norm(u[:,0],axis=0)*np.sqrt(len(w)/(len(w)-1))
            for i,(field,radius) in enumerate(a.OBS):
                rows.append(dict(profile=name,mode=label,field=field,radius=radius,
                          cv=sd,peak=peak,alignment=rho,info=info/full,example=change[i],
                          estimate=t[0,i],se=err[i]))
    return rows


def read_profile(tag,block):
    tab,q,marks,labels,_,_=m.o.collect(tag)
    np.testing.assert_array_equal(labels,block)
    with np.load(m.o.vp.path(tag)) as aux:
        rms=aux['rms'][:,0]
        np.testing.assert_array_equal(aux['block'],block)
    d=pd.Series(marks['diagonal']).groupby(tab.block)
    np.testing.assert_array_equal(d.mean().index.to_numpy(),block)
    return dict(constant=np.ones(len(block)),rms2=rms*rms,rms=rms,
                inv_sd=1./d.std(ddof=0).to_numpy(),inv_mean=1./d.mean().to_numpy())


def main(tag):
    z=m.collect(tag)
    block=z['block']
    profile=read_profile(tag,block)
    rows=[]
    examples=[]
    cells=[]
    support=[]
    for j,case in enumerate(m.CASES):
        g=z['gram'][:,j,1:3,1:3]
        s=z['score'][:,j,1:3]
        w,b,h,r=context(g)
        W=w.sum()
        H=w@h**2
        sd=np.sqrt(H/W)
        I=r.sum()
        comp,delta=pieces(g,s)
        support.append(dict(survey=tag,case=case,weighted_mean=w@b/W,sd=sd,minimum=b.min(),
                        maximum=b.max(),info=I,between=H,fraction=H/(I+H),peak=max(w*h*h/H),
                        gain_loading=np.sqrt(W*H)/(I+H)))
        if case=='main':
            for row in diagnostic(g,s,profile):
                examples.append(dict(survey=tag,**row))
            for i,k in enumerate(block):
                row=dict(survey=tag,block=k,n=z['n'][i,0],weight=w[i],slope=b[i],within=r[i],
                         between=w[i]*h[i]**2,leak=w[i]*h[i]/(I+H),rms=profile['rms'][i],
                         avg=1./profile['inv_mean'][i],sd=1./profile['inv_sd'][i])
                for f,radius in PRIMARY:
                    j0=a.OBS.index((f,radius))
                    row[f+'_'+str(int(10*radius))]=s[i,0,j0]/w[i]
                cells.append(row)
        constraint=positive(g,s)
        for width,offset in a.GEO if j==0 else [a.GEO[0],(18.,0.)]:
            reg=a.merge_blocks(block,width,offset)
            u=group_sum(delta,reg)
            N=len(u)
            se=np.linalg.norm(u,axis=0)*np.sqrt(N/(N-1.))
            if N<4 or (se<=0.).any():
                raise ArithmeticError('gain contrast inference')
            p=2.*student.sf(abs(comp['delta']/se),N-1)
            for i,(field,radius) in enumerate(a.OBS):
                rows.append(dict(survey=tag,case=case,width=width,offset=offset,groups=N,
                                 field=field,radius=radius,**{name:v[i] for name,v in comp.items()},
                                 se=se[i],p=p[i],max_influence=abs(u[:,i]).max()/se[i],
                                 **constraint[i]))
    return rows,examples,cells,support


def run():
    columns=['paired','profiles','regions','support']
    data=[main(tag) for tag in m.o.SAMPLES]
    for name,parts in zip(columns,zip(*data)):
        z=pd.concat([pd.DataFrame(q) for q in parts],ignore_index=True)
        if name=='paired':
            use=z.field.isin(['y4','cib4'])&z.radius.isin([1.5,2.1])
            by=['case','width','offset']
            groups=z[use].groupby(by)
            if (groups.size()!=12).any():
                raise ValueError('family size')
            z.loc[use,'holm']=groups.p.transform(holm)
            print(z[(z.width==6)&(z['case']=='main')&use][
                ['survey','field','radius','pool','local','delta','se','p','holm','free_rms','positive','cv']
                ].round(6).to_string(index=False))
        if name=='support':
            print(z[z['case']=='main'].round(6).to_string(index=False))
        write_csv(OUT/f'square_gain_{name}.csv',z)


if __name__=='__main__':
    run()
