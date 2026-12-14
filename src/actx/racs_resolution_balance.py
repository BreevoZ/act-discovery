"""Z99. Nonnegative overlap weights for an observational comparison on common support."""
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import t
from . import racs_resolved as r
from .compact import ROOT,write_csv

b=r.b
PRIMARY=['joint','first','plain']
MODELS=PRIMARY+['no_color','peaks','old','old_first','old_joint','size','bright','faint','more','narrow']
RESP=['site','site_on','site_off','reject','remaining','inpaint','match20','coord2']
EXTRA=['joint','first','plain','no_color','old','old_first','old_joint','peaks','bright','faint']


def write(key,rows):
    write_csv(ROOT/'results'/('racs_resolution_balance_'+key+'.csv'),pd.DataFrame(rows))


def restrict(w,case):
    if case not in MODELS:
        raise ValueError('specification')
    if case in ['old','old_first','old_joint']:
        return w[w.s10]
    if case in ['bright','faint']:
        return w[w.F>=40.] if case=='bright' else w[w.F<40.]
    if case=='narrow':
        return w[(w.sep<=3.)&(w.n_sep<=5.)&(w.wide<1.07)]
    return w


def design(a,case):
    """Only include second-epoch brightness or NVSS flux when explicitly requested."""
    ra=np.deg2rad(a.ra.values)
    dec=(a.dec.values+32.5)/7.5
    z=np.log(a.wide.values)
    early=np.log(a.noise.values)
    late=np.log(a.p_noise.values)
    code=a.code.values
    x=dict(cos=np.cos(ra),sin=np.sin(ra),cos2=np.cos(2.*ra),sin2=np.sin(2.*ra),
           dec=dec,dec2=dec**2,M=code,n_flag=a.n_compact.values,
           noise=early,noise2=early**2,p_noise=late,p_noise2=late**2,
           major=a.p_beam1.values,minor=a.p_beam2.values,radius=a.radius.values,
           p_radius=a.p_radius.values,sep=a.sep.values,n_sep=a.n_sep.values,
           size=z,size2=z*z,code_size=z*code)
    if case in ['plain','first','old_first']:
        flux=a.flux.values
        color=None if case=='plain' else a.A1.values
    elif case=='old':
        flux=a.s_flux.values
        color=a.B.values
    elif case=='peaks':
        flux=a.F.values/np.sqrt(a.wide.values*a.p_wide.values)
        color=np.log(a.n_flux.values/flux)/b.b.NORTH
    else:
        flux=a.F.values
        color=None if case=='no_color' else a.A.values
    g=np.log(flux/40.)
    x.update(g=g,g2=g*g,g3=g**3,hinge=np.maximum(g,0.),g_size=g*z,g_noise=g*late,g_code=g*code)
    # F is split exactly at g=0. The hinge duplicates g or vanishes.
    if case in ('bright','faint'):
        del x['hinge']
    if color is not None:
        c=np.clip(color,-1.8,.9)+.7
        x.update(color=c,color2=c*c,color3=c**3,steep=np.maximum(c+.2,0.),
                flat=np.maximum(c-.2,0.),gc=g*c,gc2=g*c*c,ggc=g*g*c,
                c_size=z*c,c_code=c*code,c_flag=c*a.n_compact.values)
    if case not in ['plain','first','old','old_first']:
        u=np.clip(a.D.values,-b.CAP,b.CAP)/.1
        x.update(change=u,amplitude=abs(u),change2=u*u,g_change=g*u,g_amp=g*abs(u))
        if color is not None:
            x.update(c_change=c*u,c_amp=c*abs(u))
    if case=='more':
        for j,q in enumerate([-.5,-.3,0.,.3,.5]):
            x['c_step'+str(j)]=(c>=q).astype(float)
        for j,q in enumerate([25.,35.,55.,80.,120.]):
            x['f_step'+str(j)]=(flux>=q).astype(float)
        x.update(tilt=dec*g,angle=dec*c,clipped=abs(c),raw=color,
                 west=a.pa_cos.values,north=a.pa_sin.values)
    if case=='size':
        x.update(second=np.log(a.p_wide.values),inv_snr=1./a.snr.values)
    mat=np.column_stack(list(x.values()))
    if not np.isfinite(mat).all() or np.any(mat.std(axis=0)<1.e-9):
        raise ValueError('unusable predictors')
    mat=(mat-mat.mean(axis=0))/mat.std(axis=0)
    if np.linalg.matrix_rank(mat)!=len(x):
        raise ValueError('collinear predictors')
    return np.c_[np.ones(len(mat)),mat],['intercept',*x]


class Unsupported(ArithmeticError):
    def __init__(self,q,margin):
        super().__init__('no overlap')
        self.mass=float(q.sum())
        self.margin=float(margin.min())
        self.n_error=int(np.sum(margin<=0.))


def logistic(x,f,start=None):
    if (not np.all(x[:,0]==1.) or not np.isin(f,[0.,1.]).all() or
        not 0.<np.mean(f)<1. or not np.isfinite(x).all()):
        raise ValueError('binary model')
    beta=np.zeros(x.shape[1]) if start is None else start.copy()
    sign=1.-2.*f
    for i in range(40):
        eta=x@beta
        q=expit(sign*eta)
        score=x.T@(sign*q)
        if abs(score).max()/len(f)<1.e-10:
            if min(q[f==0].sum(),q[f==1].sum())<1.:
                raise Unsupported(q,-sign*eta)
            return beta,q,i
        loss=np.logaddexp(0.,sign*eta).sum()
        info=x.T@((q*(1.-q))[:,None]*x)
        step=np.linalg.solve(info,score)
        delta=x@step
        for j in range(30):
            if np.logaddexp(0.,sign*(eta-delta)).sum()<=loss+1.e-10:
                break
            step*=.5
            delta*=.5
        else:
            raise ArithmeticError('descent')
        beta-=step
    raise ArithmeticError('convergence')


def overlap(x,f,start=None):
    beta,q,iterations=logistic(x,f,start)
    w0=q*(f==0)
    w1=q*(f==1)
    weight=w1/w1.sum()-w0/w0.sum()
    imbalance=x.T@weight
    if abs(imbalance).max()>2.e-8:
        raise ArithmeticError('balance')
    return beta,weight,iterations,imbalance,q.sum()


def score(x,f,y,keep,beta=None):
    beta,weights,_,gap,_=overlap(x[keep],f[keep],beta)
    return weights@y[keep],abs(gap).max()


def diagnostics(out,meta,a,x,columns,y):
    f=a.resolved.values
    beta,w,it,gap,mass=overlap(x,f)
    weight=abs(w)
    for idx,col in enumerate(columns):
        before=x[f==1,idx].mean()-x[f==0,idx].mean()
        out['balance'].append(dict(**meta,feature=col,raw=before,gap=gap[idx],beta=beta[idx]))
    for j in [0,1]:
        mask=f==j
        v=weight[mask]
        g=a[mask]
        row=dict(**meta,flag=j,count=len(v),steps=it,terms=len(columns),overlap=mass/len(a),
                 effective=1./(v@v),max_weight=v.max(),min_weight=v.min(),
                 share_top10=np.sort(v)[-10:].sum(),adjusted=v@y[mask,0],
                 negative=(v<0.).sum(),max_gap=abs(gap).max())
        for col in ['F','flux','n_flux','A','A1','A2','wide','p_wide','p_axis','snr','D']:
            row[col]=v@g[col].values
        row['absolute']=v@abs(g.D.values)
        row['flat']=v@(g.A.values>=-.5)
        out['support'].append(row)
    return beta,w@y


def estimate(out,w,case):
    a=restrict(w,case)
    x,columns=design(a,case)
    y=a[RESP].values*100.
    f=a.resolved.values
    ra=a.ra.values
    meta=dict(case=case,n=len(a))
    beta,point=diagnostics(out,meta,a,x,columns,y)
    cache={}
    runs=[]
    for width,phase in (b.s.GRID if case in EXTRA else b.s.GRID[:1]):
        region=b.s.s.region(ra,width,phase)
        ids=np.unique(region)
        rows=[]
        for j in ids:
            keep=region!=j
            key=keep.tobytes()
            if key not in cache:
                cache[key]=score(x,f,y,keep,beta)
            val,error=cache[key]
            rows.append(val)
            out['delete'].append(dict(**meta,width=width,phase=phase,region=j,value=val[0],
                                      n_keep=keep.sum(),max_gap=error))
        val=np.vstack([point,rows])
        np.testing.assert_allclose(val[:,0],val[:,1]-val[:,2],atol=1.e-10)
        runs.append((width,phase,val))
    print(case,len(a),len(x.T),point[0],flush=True)
    return runs


def summarize(out,case,runs):
    rows=[]
    for width,phase,val in runs:
        k=len(val)-1
        se=val[1:].std(axis=0)*np.sqrt(k-1.)
        crit=t.isf(.05/6.,k-1)
        for j,key in enumerate(RESP):
            v=val[:,j]
            sigma=se[j]
            rows.append(dict(case=case,term=key,width=width,phase=phase,regions=k,value=v[0],
                  se=sigma,low=v[0]-crit*sigma,high=v[0]+crit*sigma,
                  min_delete=v[1:].min(),max_delete=v[1:].max()))
    out['grid'].extend(rows)
    for term,q in pd.DataFrame(rows).groupby('term',sort=False):
        r=q.iloc[0]
        out['main'].append(dict(case=case,term=term,primary=int(case in PRIMARY and term=='site'),
           grids=len(q),minimum=q.regions.min(),value=r.value,se=r.se,max_se=q.se.max(),
           low=q.low.min(),high=q.high.max(),min_delete=q.min_delete.min(),max_delete=q.max_delete.max()))


def changes(runs,ref):
    result=[]
    for (w,p,v),(l,h,y) in zip(runs,ref,strict=True):
        if (w,p)!= (l,h) or v.shape!=y.shape:
            raise ValueError('unaligned deletion')
        result.append((w,p,v-y))
    return result


def run():
    w,_,_,_=r.d.collect()
    out={k:[] for k in ['main','grid','delete','support','balance','failure']}
    runs={}
    for case in MODELS:
        try:
            runs[case]=estimate(out,w,case)
        except Unsupported as error:
            if case!='size' or error.n_error:
                raise
            out['failure'].append(dict(case=case,reason=str(error),overlap_mass=error.mass,
                min_margin=error.margin,incorrect=error.n_error,n=len(w)))
            print('size separates the flags',out['failure'][-1],flush=True)
            continue
        summarize(out,case,runs[case])
    for case,ref in [('joint','first'),('joint','no_color'),('first','plain'),
                     ('old_joint','old_first'),('old_joint','old')]:
        np.testing.assert_array_equal(restrict(w,case).r1,restrict(w,ref).r1)
        summarize(out,case+'_minus_'+ref,changes(runs[case],runs[ref]))
    for key,rows in out.items():
        write(key,rows)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
