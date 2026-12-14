"""Z109. Repeatability of signed radio shapes after removing neighbor cross-products."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_repeat_sample as a

TERMS=['same','near','excess','imag','imag_same','imag_near','auto1','auto2',
       'observed','weighted','first','second','psf','norm1','norm2','distance']
MODES=['base','close','closer','wide','same_group','cross_group','similar_flux','reliable',
       'low_beam','high_beam','measured','tight','strong','weak','mid0','south','north']


def differences(p,x,y):
    i,j=p.i,p.j
    f=p.frame()
    s=(x[i].conj()*y[i]+x[j].conj()*y[j])*.5
    n=(x[i].conj()*(f*y[j])+(f*x[j]).conj()*y[i])*.5
    z=(x[i]-f*x[j]).conj()*(y[i]-f*y[j])*.5
    np.testing.assert_allclose(s-n,z,rtol=0.,atol=1.e-12)
    return s,n,z


def products(p,u,v):
    f=p.frame()
    return .5*((u[p.i]-f*u[p.j]).conj()*(v[p.i]-f*v[p.j])).real


def features(w,p):
    x,y=w.e1.values,w.e2.values
    u,v=a.unit(x),a.unit(y)
    s,n,z=differences(p,u,v)
    auto1=p.relative(u).real
    auto2=p.relative(v).real
    full=products(p,u,a.unit(w.raw2.values))
    psf=products(p,u,a.unit(w.beam.values))
    norm1=products(p,u,u)
    norm2=products(p,v,v)
    out=np.column_stack([s.real,n.real,z.real,z.imag,s.imag,n.imag,auto1,auto2,full,
         products(p,x,y),products(p,x,v),products(p,u,y),psf,norm1,norm2,p.sep])
    if not np.isfinite(out).all() or out.shape[1]!=len(TERMS):
        raise ArithmeticError('pair features')
    return out


def select(w,p,mode):
    i,j=p.i,p.j
    same=(w.p_field.values[i]==w.p_field.values[j])&(w.tile.values[i]==w.tile.values[j])
    ok=(p.sep<2.)&(w.code.values[i]==w.code.values[j])
    if mode not in MODES:
        raise ValueError('mode')
    if mode=='wide':
        ok=(p.sep>=2.)&(w.code.values[i]==w.code.values[j])
    if mode in ['close','closer']:
        ok&=p.sep<(1. if mode=='close' else .5)
    if mode in ['same_group','cross_group']:
        ok&=same if mode=='same_group' else ~same
    if mode=='similar_flux':
        ok&=abs(np.log(w.F.values[i]/w.F.values[j]))<.2
    masks={'reliable':abs(w.major_calc-w.p_axis)<.1,'low_beam':abs(w.beam)<.1,
           'high_beam':abs(w.beam)>=.1,'measured':w.p_axis>0.,'tight':w.sep<=2.,
           'strong':w.amp2>=.1,'weak':w.amp2<.1,'mid0':w.mid_flag==0,
           'south':w.dec< -40.,'north':w.dec>=-40.}
    if mode in masks:
        k=masks[mode].values
        ok&=k[i]&k[j]
    return ok


def deletes(p,values,block):
    """For a deletion lose each incident edge once, including edges internal to a block."""
    i,j=p.i,p.j
    ids,k=np.unique(np.r_[block[i],block[j]],return_inverse=True)
    x,y=np.split(k,2)
    different=x!=y
    count=np.bincount(np.r_[x,y[different]],minlength=len(ids))
    if len(ids)<3 or count.max()>=len(x):
        raise ValueError('deletion support')
    lost=np.zeros((len(ids),values.shape[1]))
    np.add.at(lost,x,values)
    np.add.at(lost,y[different],values[different])
    return ids,count,(values.sum(axis=0)-lost)/(len(x)-count[:,None])


def blocks(w):
    yield from a.t.blocks(w)
    yield 'field',0,0,w.p_field.values


def evaluate(out,w,p,meta):
    vec=features(w,p)
    for mode in MODES:
        k=select(w,p,mode)
        if k.sum()<2:
            out['variants'].append(dict(**meta,mode=mode,total=len(w),pairs=k.sum()))
            continue
        q=p.subset(k)
        ix=np.r_[q.i,q.j]
        mass=np.bincount(ix)/len(ix)
        point=vec[k].mean(axis=0)
        loc=dict(**meta,mode=mode,total=len(w),sources=(mass>0.).sum(),pairs=k.sum(),
                 effective=1./(mass@mass),heaviest=mass.max())
        row={**loc,**dict(zip(TERMS,point,strict=True))}
        row['contrast_corr']=row['excess']/np.sqrt(row['norm1']*row['norm2'])
        out['variants'].append(row)
        if mode!='base':
            continue
        fit=[]
        primary=meta['flag']==1 and meta['structure']=='both'
        for axis,width,phase,labels in blocks(w):
            ids,num,h=deletes(q,vec[k],labels)
            df=len(ids)-1
            se=h.std(axis=0)*np.sqrt(df)
            half=t.isf(.0125,df)*se
            low=point-half
            high=point+half
            fit.append([low,high,se,h.min(axis=0),h.max(axis=0)])
            diag=dict(**meta,axis=axis,width=width,phase=phase,blocks=len(ids),max_loss=max(num)/len(ix)*2)
            for j,term in enumerate(TERMS):
                out['grids'].append(dict(**diag,term=term,value=point[j],err=se[j],low=low[j],high=high[j]))
            if primary:
                for group,lost,terms in zip(ids,num,h,strict=True):
                    out['delete'].append(dict(**diag,group=group,removed=lost,
                           **dict(zip(TERMS[:6],terms[:6],strict=True))))
        intervals=np.array(fit)
        for j,term in enumerate(TERMS):
            trials=intervals[:,:,j]
            out['main'].append(dict(**loc,term=term,primary=int(primary and term=='excess'),
                   value=point[j],low=trials[:,0].min(),high=trials[:,1].max(),se=trials[:,2].max(),
                   minimum=trials[:,3].min(),maximum=trials[:,4].max()))


def run():
    w=a.collect()
    out={k:[] for k in ['variants','grids','delete','main']}
    for meta,g in a.strata(w):
        v=w[g].reset_index(drop=True)
        p=a.t.d.pairs(v,.05,4.)
        if meta['structure']=='both':
            a.t.d.check(v,p)
        evaluate(out,v,p,meta)
    for key,rows in out.items():
        a.write(key,rows)
    tab=pd.DataFrame(out['main'])
    print(tab[tab.term.isin(['excess','imag'])][[
        'flag','band','structure','term','sources','pairs','value','low','high']].round(5).to_string(index=False))


if __name__=='__main__':
    run()
