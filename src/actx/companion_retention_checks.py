"""Z59. Sensitivity to assignment, galaxy sample, flux, competition and veto."""
import numpy as np
from . import companion_retention as r,companion_mask_checks as c

m,a,rs=r.m,r.a,r.rs
EDGES=(0,5,15,50,100,300)


def bands(flux):
    for k,lo in enumerate(EDGES):
        hi=EDGES[k+1] if k+1<len(EDGES) else np.inf
        yield 'ge'+str(lo),(flux>=lo)&(flux<hi)


def definitions(g,v):
    win=v['win']
    dist=v['dist']
    take=(dist<=10.)&win
    joint=g['required'][v['row'],v['slot']]<=40000
    yield 'base',take,None
    yield 'loose10',dist<=10.,None
    yield 'losing10',(dist<=10.)&~win,None
    yield 'mutual5',win&(dist<=5.),None
    yield 'mutual20',win&(dist<=20.),None
    yield 'no_second20',take&(v['other']>20.),None
    yield 'no_second45',take&(v['other']>45.),None
    yield 'isolated',take&(v['other']>45.)&(v['next_radio']>45.),None
    yield 'compact',take&(v['compact']==1),None
    yield 'extended',take&(v['compact']!=1),None
    yield 'bright15',take&(v['flux']>=15.),None
    yield 'joint',take&joint,None
    yield 'alone',take&~joint,None
    yield 'cap20',take,np.minimum(20.,v['flux'])
    yield 'cap100',take,np.minimum(100.,v['flux'])
    yield 'cap300',take,np.minimum(300.,v['flux'])
    yield 'raw',take,v['flux']
    for name,t in bands(v['flux']):
        yield name,take&t,None


def stats(x):
    avg=x.sum(axis=0)
    return np.vstack([avg,avg-x])


def rate(numerator,denominator):
    """Both arms, plus their difference using paired deletions."""
    if (denominator<=0.).any():
        raise ArithmeticError('nonpositive aggregate denominator')
    x=numerator/denominator
    v=np.column_stack([x,x[:,0]-x[:,1]])
    se=np.sqrt(len(v)-2.)*np.std(v[1:],axis=0)
    return dict(near=v[0,0],near_se=se[0],projected=v[0,1],projected_se=se[1],
         delta=v[0,2],se=se[2],lo_delete=v[1:,2].min(),hi_delete=v[1:,2].max())


def diagnostics(h,keep,g,v):
    all_rows,clean=r.support(h,keep)
    rates=[]
    primary=[]
    n=len(g['mask'])
    ones=np.ones(n)
    rows=[]
    for label,select,value in definitions(g,v):
        on,off,y=r.measure(v,n,select,value)
        primary.extend(dict(test=label,**q) for q in m.profile(h,dict(on=on,off=off,net=y))[0])
        for term,x in [('on',on),('net',y)]:
            z=all_rows.totals(x)
            accepted=all_rows.totals(x*keep)
            final=clean.totals(x)
            for what,t in [('before',z),('kept',accepted),('after',final),('change',final-z)]:
                rows.append(dict(test=label,term=term,stage=what,
                     **r.summary(all_rows.cells,all_rows.mass,t)))
            for what,t in [('survival',accepted),('relative',final)]:
                rates.append(dict(test=label,term=term,kind=what,**rate(stats(t),stats(z))))
    rates.append(dict(test='galaxies',term='on',kind='survival',
                 **rate(stats(all_rows.totals(keep)),stats(all_rows.totals(ones)))))
    return primary,rows,rates


def designs(q,s,v):
    inner=s['inner'].astype(int)
    yield 'primary',{}
    yield 'survey',dict(survey=True)
    yield 'depth',dict(depth='kind')
    yield 'fine_z',dict(dz=50)
    yield 'disjoint',dict(use=c.selected_pairs(s))
    yield 'empty1',dict(use=inner[:,0]==0)
    yield 'empty2',dict(use=inner[:,:2].sum(axis=1)==0)
    yield 'inner',dict(extra=list(inner[:,:2].T))
    yield 'inside10',dict(use=v['mas']<=600000)
    yield 'outside5',dict(use=v['mas']>300000)
    yield 'outside10',dict(use=v['mas']>600000)
    yield 'outside20',dict(use=v['mas']>1200000)
    for name,k in c.splits(q,s):
        if name in ['ngc','sgc','z0.45','z0.65','z0.85','deep','shallow','one','several']:
            yield name,dict(use=k)

def thresholds(g):
    b=g['mask'][:,0]
    for which,k in [('aperture',12),('central',3),('S',1),('I',2),('S37',4),('I37',8)]:
        yield which,(b&k)==0
    yield 'S40',g['required'][:,0]>40000


def run():
    q,s,g,v=a.inputs()
    h=m.design(q,s)
    keep=(g['mask'][:,0]&12)==0
    primary,rows,rates=diagnostics(h,keep,g,v)
    a.write('definitions',primary)
    a.write('survival',rows)
    a.write('ratio',rates)
    print('definitions',len(primary),flush=True)
    terms=r.scores(g,v)
    y={k:terms[k] for k in ['count','flux','total']}
    results=[]
    for what,opt in designs(q,s,v):
        z=m.design(q,s,**opt)
        rows,_,(base,clean)=r.stages(z,keep,y)
        before=m.profile(z,y)[0]
        for stage,values,frame in [('prior',before,z),('all',rows,base),
                                   ('retained',rows,clean),('change',rows,clean)]:
            for row in values:
                if row.get('stage',stage)==stage:
                    results.append(dict(test=what,stage=stage,**frame.info(),**{
                        key:row[key] for key in ['outcome','near','projected','delta','se','lo_delete','hi_delete']}))
    a.write('checks',results)
    cuts=[]
    for name,ok in thresholds(g):
        terms,_,samples=r.stages(h,ok,y)
        cuts.extend(dict(veto=name,all_n=len(samples[0].row),retained_n=len(samples[1].row),**term)
                    for term in terms)
    a.write('veto',cuts)


if __name__=='__main__':
    run()
