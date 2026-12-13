"""Z3b. Paired dipole measurements and the spectrally predicted nulls."""
from itertools import combinations
from .compact import write_csv
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .gradients import LOW,MAIN,SUB,LABELS,OFFSET,NEAR,PIVOT,OUT,path,FOLD,atomic
from .velocity_stats import moments,groups,holm,resample

FEATURES=MAIN+['B_minus_T','Y_minus_qT','Y_minus_qB','C_minus_qCT','Y_minus_C']
SIGNALS=['B','Y','T']
NULLS=['B_minus_T','Y_minus_qT']
PRIMARY='primary'
# low refers to the lower half of H. high refers to a separate 4500 to 10000 band.
CHECKS=[PRIMARY,'ordinary','cool','lo','upper','hi','loose','near','far','north','south',
        'minus','plus','upper_z','lower_z']
MINIMUM=300


def load(block,layout='main'):
    with np.load(path(block,layout)) as f:
        for k,v in [('block',block),('layout',layout),('labels',LABELS),('offset',OFFSET)]:
            np.testing.assert_equal(f[k],v)
        return {k:f[k] for k in ['id','tracer','z','flags','north','redshift']}


def labels(name):
    fields=MAIN if name not in ['lo','upper','hi'] else SUB
    return list(fields)+[s for s in FEATURES[len(MAIN):]
                  if s.split('_minus_')[0] in fields and s.split('_minus_')[1] in fields]


def summarize_block(data,tag,version=PRIMARY):
    """Compute central, control and parity products and diagnostic gradient powers."""
    use=data['tracer']==list(PIVOT).index(tag)
    if version in ['north','south']:
        use&=data['north']==(version=='north')
    if use.sum()<MINIMUM:
        return None
    flags=data['flags']
    valid=flags>=(1 if version=='loose' else 2)
    ctrl=valid[:,1:]
    distance=OFFSET[1:]
    if version in ['near','far','minus','plus']:
        take={'near':abs(distance)<=24,'far':abs(distance)>=36,
              'minus':distance<0,'plus':distance>0}[version]
        ctrl=ctrl&take
    nctrl=ctrl.sum(axis=1)
    use&=valid[:,0]&(nctrl>=(2 if version in ['near','far','minus','plus'] else 4))
    if version in ['upper_z','lower_z']:
        # Split by z only, never by the observed amplitude at the target.
        z=data['redshift']
        use&=(z>PIVOT[tag])==(version=='upper_z')
    n=use.sum()
    if n<MINIMUM:
        return None
    z=data['z'][use].astype(np.complex128)
    # Two columns of weights for target mean and matched displacement mean per target.
    w=ctrl[use]/nctrl[use,None]
    key='g'+{'ordinary':'B','cool':'cool'}.get(version,'T')
    g=z[:,:,LABELS.index(key)]
    def pair(a):
        return np.stack([a[:,0].sum(),np.einsum('ij,ij->',w,a[:,1:])])
    def field(k):
        return z[:,:,LABELS.index(k)]
    def base(k):
        if version=='lo':
            return field('lo_'+k)
        if version=='hi':
            return field('hi_'+k)
        if version=='upper':
            return field(k)-field('lo_'+k)
        return field(k)
    def moment(k):
        q=k.split('_minus_')
        a=base(q[0]) if len(q)==1 else base(q[0])-base(q[1])
        # Complex real = -G · H, imaginary = G_y H_x - G_x H_y.
        return pair(-np.conj(g)*a)
    v=np.stack([moment(k) for k in labels(version)],axis=-1)
    return dict(n=n,control=nctrl[use].sum(),power=pair(abs(g)**2),v=v)


def table(layout='main'):
    manifest=pd.read_csv(OUT/f'gradients_{layout}.csv')
    rows={}
    for b in manifest.block:
        d=load(b,layout)
        for tag in PIVOT:
            for name in (CHECKS if layout=='main' else [PRIMARY]):
                v=summarize_block(d,tag,name)
                if v:
                    rows.setdefault((tag,name),[]).append(dict(block=b,**v))
    return {k:{j:np.stack([v[j] for v in val]) for j in val[0]} for k,val in rows.items()}


def summarize(tag,version,d):
    n=d['n']
    K=labels(version)
    v=d['v']
    t=np.stack([v[:,0]-v[:,1],v[:,0],v[:,1]],axis=1)
    t=np.stack([t.real,t.imag],axis=2)
    y,S,V=moments(t.reshape(len(n),-1),n)
    m=y.reshape(t.shape[1:])
    err=np.sqrt(V.diagonal()).reshape(m.shape)
    H=S.reshape(t.shape)
    base=dict(survey=tag,variant=version,n=n.sum(),regions=len(n))
    for a,kind in enumerate(['paired','central','shifted']):
        for j,parity in enumerate(['scalar','rotated']):
            for i,k in enumerate(K):
                if version!=PRIMARY and (a!=0 or k not in SIGNALS+NULLS or j!=0):
                    continue
                value=m[a,j,i]
                se=err[a,j,i]
                stat=value/se
                p=2.*student.sf(abs(stat),len(n)-1)
                family=None
                tail=p
                if version==PRIMARY and a==0:
                    if not j and k in SIGNALS:
                        family='signal'
                        tail=student.sf(stat*(-1. if k=='Y' else 1.),len(n)-1)
                    elif (j and k in SIGNALS) or (not j and k in NULLS):
                        family='null'
                yield 'moments',dict(**base,kind=kind,parity=parity,field=k,
                        value=value,se=se,t=stat,p=p,tail=tail,family=family)
                if family:
                    for lab,g in groups(H[:,a,j,i,None],d['block']):
                        e=np.linalg.norm(g)*np.sqrt(len(g)/(len(g)-1))
                        yield 'geography',dict(**base,parity=parity,field=k,**lab,groups=len(g),
                                               value=value,se=e,t=value/e)
    if version!=PRIMARY:
        return
    for j,k in enumerate(K):
        if k in SIGNALS:
            yield 'resample',dict(**base,field=k,**resample(n,t[:,0,0,j],H[:,0,0,j],m[0,0,j],
                                            72819+list(PIVOT).index(tag)))
    for i,k in combinations(range(len(K)),2):
        r=V[i,k]/err[0,0,i]/err[0,0,k]
        yield 'covariance',dict(survey=tag,first=K[i],second=K[k],cov=V[i,k],r=r)
    for i,b in enumerate(d['block']):
        yield 'cells',dict(survey=tag,block=b,n=n[i],controls=d['control'][i],
                       power_center=d['power'][i,0]/n[i],power_shift=d['power'][i,1]/n[i],
                       **{k:t[i,0,0,a]/n[i] for a,k in enumerate(K)},
                       **{'rot_'+k:t[i,0,1,K.index(k)]/n[i] for k in SIGNALS})


def main():
    out={}
    for (tag,name),d in table().items():
        for level,row in summarize(tag,name,d):
            out.setdefault(level,[]).append(row)
    frames={k:pd.DataFrame(v) for k,v in out.items()}
    f=frames['moments']
    for family,num in [('signal',9),('null',15)]:
        k=f.family==family
        assert k.sum()==num
        f.loc[k,'holm']=holm(f.loc[k,'tail'].values)
    for name,frame in frames.items():
        write_csv(OUT/f'gradient_{name}.csv',frame)
    print(f[f.family.notna()][['survey','n','parity','field','value','se','t','tail','holm']].round(7).to_string(index=False))


if __name__=='__main__':
    main()

