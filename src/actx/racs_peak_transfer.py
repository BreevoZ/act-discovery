"""Z113. Fit a two-parameter radio weighting rule on ACT north, then lock it."""
import itertools
import numpy as np
from scipy.special import expit,softmax
from . import racs_peak_bands as b

GRID=np.arange(-.5,3.501,.25)
LATTICE=np.asarray(list(itertools.product(GRID,repeat=2)))
KEYS=['TT','PT','TP','PP','unit','wide','K','KV']
COMP=[('wide',r) for r in ['PP','unit','TT','PT','TP','K','KV']]
COMP.extend([('PP','TT'),('PT','TT'),('TP','TT'),('K','TT'),('KV','TT'),('unit','PP')])
NAMES=['log','brier','precision']
AREAS=['south','spt']


def weights(grid,energy):
    if grid.shape!=(len(energy),2) or not np.isfinite(energy).all():
        raise ValueError('energy')
    restricted=((grid>=0.)&(grid<=1.)).all(axis=1)
    if not restricted.any():
        raise ValueError('no restricted support')
    return np.column_stack([softmax(-np.where(restricted,energy,np.inf)),softmax(-energy)])


def mixture(grid,prob,energy):
    wt=weights(grid,energy)
    if not np.logical_and(prob>=0.,prob<=1.).all():
        raise ValueError('invalid probability')
    rows=[]
    for col,name in enumerate(['unit','wide']):
        p=wt[:,col]
        boundary=[(0.,1.),(grid.min(),grid.max())][col]
        rows.append(dict(model=name,low=p@grid[:,0],mid=p@grid[:,1],ess=1./(p@p),
                max_weight=p.max(),best_low=grid[p.argmax(),0],best_mid=grid[p.argmax(),1],
                outer=p[np.isin(grid,boundary).any(axis=1)].sum(),high_low=p[grid[:,0]>1.].sum(),
                high_mid=p[grid[:,1]>1.].sum()))
    return prob@wt,wt,rows


def features(w):
    """The first models are placed in the same order as the weighting lattice."""
    _,color,_,_,both,_=b.a.designs(w)
    return [b.mixed(w,i,j) for i,j in LATTICE]+[color,both]


def learn(mats,y,north,test,grid=LATTICE,warm=None,verify=False):
    """Fit coefficients and compute weights without reading test labels."""
    if (north&test).any() or len(mats)!=len(grid)+2:
        raise ValueError('sample or design')
    train=y[north]
    coeff=[]
    obj=[]
    fit=[]
    for j,q in enumerate(mats):
        x=q[north]
        phi=b.f.fit(x,train,None if warm is None else warm[j])
        eta=x@phi
        if verify:
            err=x.T@(train-expit(eta))-np.r_[0.,phi[1:]]
            if np.abs(err).max()>1.e-7:
                raise ArithmeticError('solution')
        coeff.append(phi)
        obj.append(np.sum(np.logaddexp(0.,eta)-eta*train)+.5*phi[1:]@phi[1:])
        fit.append(expit(q[test]@phi))
    pred=np.column_stack(fit)
    energy=np.asarray(obj[:-2])
    mean,wt,rows=mixture(grid,pred[:,:-2],energy)
    pts=[np.flatnonzero((grid==pair).all(axis=1)).item() for pair in b.STATES.values()]
    out=np.column_stack([pred[:,pts],mean,pred[:,-2:]])
    return out,coeff,energy,wt,rows


def evaluate(p,y):
    if np.any((p<0.)|(p>1.)) or len(y)<10 or not np.isfinite(p).all():
        raise ValueError('scoring')
    loss=-np.log(np.maximum(np.where(y[:,None]>0,p,1.-p),1.e-300))
    brier=(p-y[:,None])**2
    n=int(np.floor(len(p)*.1))
    chosen=np.argsort(-p,axis=0,kind='stable')[:n]
    hits=y[chosen].sum(axis=0)
    value=np.stack([loss.mean(axis=0),brier.mean(axis=0),hits/n],axis=1)
    risk=value*np.array([-1000.,-1000.,100.])
    return np.stack([risk[KEYS.index(m)]-risk[KEYS.index(h)] for m,h in COMP]),value,hits,loss


def diagnose(out,p,y,flat,area):
    delta,risk,hits,loss=evaluate(p,y)
    for j,key in enumerate(KEYS):
        out['risk'].append(dict(area=area,model=key,n=len(y),events=int(y.sum()),rate=y.mean(),
               log=risk[j,0],brier=risk[j,1],precision=risk[j,2],chosen=len(y)//10,
               hits=int(hits[j]),prediction=p[:,j].mean(),bias=p[:,j].mean()-y.mean()))
        group=np.searchsorted(b.z.LIMITS[1:-1],p[:,j],side='right')
        for k in np.unique(group):
            g=group==k
            out['calibration'].append(dict(area=area,model=key,lo=b.z.LIMITS[k],hi=b.z.LIMITS[k+1],
               n=g.sum(),events=int(y[g].sum()),rate=y[g].mean(),prediction=p[g,j].mean()))
    for model,base in COMP:
        diff=loss[:,KEYS.index(base)]-loss[:,KEYS.index(model)]
        for key,g in [('flat',flat),('steep',~flat),('hit',y>0),('miss',y==0)]:
            out['parts'].append(dict(area=area,model=model,base=base,part=key,n=g.sum(),
                 events=int(y[g].sum()),total=diff[g].sum(),mean=1000.*diff[g].mean()))
    return delta


def tasks(ra,north,sky):
    jobs={}
    for width,phase in b.d.s.GRID:
        reg=b.d.s.s.region(ra,width,phase)
        for area,mask in sky.items():
            ids=np.unique(reg[north|mask])
            for k in ids:
                train=north&(reg!=k)
                sig=np.packbits(train).tobytes()
                if sig not in jobs:
                    jobs[sig]=(train,[])
                row=dict(width=width,phase=phase,block=k,blocks=len(ids),area=area)
                jobs[sig][1].append((row,mask&(reg!=k)))
    return list(jobs.values())


def intervals(out,central,rows):
    bands={}
    for row,val in rows:
        key=row['area'],row['width'],row['phase']
        bands.setdefault(key,[]).append(val)
        out['delete'].append(dict(**row,**{a+'_vs_'+s:val[i,0] for i,(a,s) in enumerate(COMP)}))
    for area in AREAS:
        estimates=central[area]
        grids=[]
        for (tag,width,phase),samples in bands.items():
            if tag!=area:
                continue
            m=np.asarray(samples)
            df=len(m)-1
            err=m.std(axis=0)*np.sqrt(df)
            half=b.t.isf(.0125,df)*err
            if not np.isfinite(half).all():
                raise ValueError('grid')
            grids.append([err,estimates-half,estimates+half,m.min(axis=0),m.max(axis=0)])
            for i,(model,base) in enumerate(COMP):
                out['grid'].append(dict(area=area,width=width,phase=phase,blocks=len(m),
                   model=model,base=base,value=estimates[i,0],se=err[i,0],
                   low=estimates[i,0]-half[i,0],high=estimates[i,0]+half[i,0]))
        if len(grids)!=len(b.d.s.GRID):
            raise ValueError('not all partitions')
        data=np.array(grids)
        for i,(model,base) in enumerate(COMP):
            for j,score in enumerate(NAMES):
                v=data[:,:,i,j]
                out['main'].append(dict(area=area,model=model,base=base,score=score,
                   primary=int(i==j==0),value=estimates[i,j],se=v[:,0].max(),
                   low=v[:,1].min(),high=v[:,2].max(),min_delete=v[:,3].min(),max_delete=v[:,4].max()))


def run():
    w=b.a.collect()
    out={k:[] for k in ['main','grid','risk','calibration','parts','delete','fits','weights','coeff']}
    w=w[w.north|w.south|w.spt].reset_index(drop=True)
    sky={area:w[area].values for area in AREAS}
    north=w.north.values
    test=~north
    labels={'south':w.act_site_on.values,'spt':w.spt_sync_on.values}
    y=np.where(north,labels['south'],np.nan)
    flat=w.alphaT.values>=-.5
    mats=features(w)
    pred,full,energy,wt,details=learn(mats,y,north,test,verify=True)
    for j,(x,q) in enumerate(LATTICE):
        out['weights'].append(dict(low=x,mid=q,unit=wt[j,0],wide=wt[j,1],
                   energy=energy[j],offset=energy[j]-energy.min()))
    for j,phi in enumerate(full):
        name='grid'+str(j) if j<len(LATTICE) else KEYS[-2+j-len(LATTICE)]
        for k,v in enumerate(phi):
            out['coeff'].append(dict(model=name,column=k,value=v))
    out['fits'].extend(dict(job=-1,n=north.sum(),**d) for d in details)
    print(details,flush=True)
    # Independent construction at the two endpoints and an unextrapolated fit.
    total,color,peak,_,both,_=b.a.designs(w)
    direct=[total,peak,color,both]
    fit=b.a.u.learn(direct,y,north)
    np.testing.assert_allclose(expit(b.a.u.apply(direct,fit,test)),pred[:,[0,3,6,7]],atol=1.e-9)
    central={area:diagnose(out,pred[g[test]],labels[area][g],flat[g],area) for area,g in sky.items()}
    jobs=tasks(w.ra.values,north,sky)
    print('unique training masks',len(jobs),flush=True)

    def solve(item):
        j,(train,tests)=item
        if np.array_equal(train,north):
            p,info=pred,details
        else:
            p,_,_,_,info=learn(mats,y,train,test,warm=full)
        if j==0:
            alt,*_=learn(mats,y,train,test,verify=True)
            np.testing.assert_allclose(p,alt,atol=1.e-6)
        rows=[]
        for meta,k in tests:
            q=meta['area']
            score=evaluate(p[k[test]],labels[q][k])[0]
            rows.append((dict(**meta,job=j,train=train.sum(),n=k.sum()),score))
        return rows,[dict(job=j,n=train.sum(),**h) for h in info]

    log=[]
    with b.ThreadPoolExecutor(max_workers=3) as pool:
        for num,(rows,fits) in enumerate(pool.map(solve,enumerate(jobs))):
            log.extend(rows)
            out['fits'].extend(fits)
            if (num+1)%20==0:
                print('completed',num+1,'of',len(jobs),flush=True)
    intervals(out,central,log)
    b.save('peak_transfer',[out])


if __name__=='__main__':
    run()
