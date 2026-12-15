"""Z149. Separating the reference uncertainty and significance in ACT profile transfer."""
import numpy as np
import pandas as pd

from . import lrg_forecast as f
from .compact import write_csv

q,m,p,t = f.q,f.m,f.p,f.t
MODELS = ["observed","score","continuous","uncertainty","amplitude"]
FITTED = MODELS[1:]
FAMILY = [("calibration",["step","error"]),("precision",f.TOLERANCE)]
SEED = 1496932
DIM = 8 + 36*13


def write(name,rows):
    write_csv(m.o.ROOT/"results"/("lrg_amplitude_"+name+".csv"),pd.DataFrame(rows))


def scales(site):
    with m.s.c.catalog.table("act") as hd:
        q0,e,y = (hd[k].astype(float) for k in ["fixed_SNR","fixed_err_y_c","fixed_y_c"])
    if not np.isfinite(q0+e+y).all() or np.any(np.minimum.reduce([q0,e,y])<=0.):
        raise ValueError("invalid reference measurement")
    loc = site["center"]
    np.testing.assert_array_equal(site["score"],q0[loc])
    err = abs(q0*e/y-1.)
    return np.stack([np.ones(len(loc)),q0[loc],e[loc],y[loc]],axis=1), err.max(),err[loc].max()

def summary(site, marks, fold):
    keep = (site["n_orbit"]>=8) & np.isin(site["dz"],f.ORDER_IDS)
    rows = []
    for i,region in enumerate(f.REGIONS[:2]):
        for pop in ["unique","random","LRG"]:
            base = keep & (fold==i)
            if pop!="unique":
                base &= site["tag"]//2==int(pop=="random")
            for cat, ok in [("all",True),("lower",site["score"]<6.),("upper",site["score"]>=6.)]:
                ids = np.flatnonzero(base & ok)
                if pop=="unique":
                    ids = ids[np.unique(site["center"][ids],return_index=True)[1]]
                for name,x in zip(FITTED[1:],marks[ids,1:].T,strict=True):
                    lo,med,hi = np.quantile(x,[.16,.5,.84])
                    rows.append(dict(region=region,pop=pop,level=cat,n=len(x),field=name,
                                     mean=x.mean(),p16=lo,median=med,p84=hi))
    return rows


def pack(n,group,site,marks):
    old = f.pack(n,group,site)
    keep = (site["n_orbit"]>=8) & np.isin(site["dz"],f.ORDER_IDS)
    j = group[keep]
    cls = np.searchsorted(f.ORDER_IDS,site["dz"][keep])
    pop = site["tag"][keep]//2
    code,nb = q.bins(site["r"][keep],6,site["score"][keep])
    key = np.ravel_multi_index((j,cls,code),(len(n),3,nb))
    u = site["u"][keep]-1.
    v = marks[keep]
    vals = np.column_stack([pop*site["orbit"][keep,0],pop[:,None]*v,((1-pop)*u)[:,None]*v,
                            (pop*u)[:,None]*v])
    data = np.stack([np.bincount(key,weights=x,minlength=len(n)*3*nb) for x in vals.T],axis=1)
    np.testing.assert_allclose(data[:,[1,0,5,9]],old[:,8:].reshape(-1,4),atol=1.e-14)
    return np.concatenate([old[:,:8],data.reshape(len(n),-1)],axis=1)


def unpack(x):
    if x.shape[1:]!=(2,DIM):
        raise ValueError("paired inputs")
    n = x[:,:,:2]
    obs = x[:,:,2:8].reshape(len(x),2,2,3)
    marks = x[:,:,8:].reshape(len(x),2,3,12,13)
    return n,obs,marks


def valid(x):
    n,_,v = unpack(x)
    return (n>0).all(axis=(1,2)) & (v[...,1:5]>0.).all(axis=(1,2,3,4))


def forecast(raw):
    if not valid(raw).all():
        raise ArithmeticError("profile coverage")
    n, obs, v = unpack(raw)
    coef = v[:,::-1,...,:1]/v[:,::-1,...,1:5]
    numerator = v[...,5:].reshape(len(v),2,3,12,2,4)
    estimated = np.einsum("nrlbmp,nrlbp->nrmlp",numerator,coef)
    pair = np.concatenate([obs[...,None],estimated],axis=-1)
    pair = np.concatenate([pair,pair.sum(axis=1,keepdims=True)],axis=1)
    n = np.concatenate([n,n.sum(axis=1,keepdims=True)],axis=1)
    values = pair/n[:,:,:,None,None]
    values = np.concatenate([values,values[:,:,0:1]-values[:,:,1:2]],axis=2)
    return np.concatenate([values,values[:,:,:,1:].sum(axis=3,keepdims=True)],axis=3)

def terms(x):
    # No sign flip. Positive error denotes an underprediction.
    obs,s,u,e,y = np.moveaxis(x,-1,0)
    a = .5*((u-s)+(y-e))
    b = .5*((e-s)+(y-u))
    out = dict(score_part=a,uncertainty_part=b,step=y-s)
    np.testing.assert_allclose(a+b,out["step"],atol=1.e-14)
    for label,value in zip(FITTED,[s,u,e,y],strict=True):
        out["error_"+label] = obs-value
    return out


def contrasts(y):
    chosen = y[:,:2,2][:,:,[0,3]]
    obs,s,_,_,a = np.moveaxis(chosen,-1,0)
    return [np.stack([a-s,obs-a],axis=-1),np.stack([a-.8*obs,1.2*obs-a],axis=-1)]


def distributions(blocks,seed,reps):
    # Avoid a separate 150 MB array of raw requirements on the whole trial set.
    rng = np.random.default_rng(seed)
    parts = []
    for j in range(0,reps,512):
        size = min(reps-j,512)
        x = np.empty((size,2,DIM))
        for i,v in enumerate(blocks):
            k = len(v)
            x[:,i] = rng.multinomial(k, np.full(k,1./k),size=size) @ v
        good = valid(x)
        if good.any():
            parts.append(forecast(x[good]))
    return np.concatenate(parts) if parts else np.empty((0,3,3,4,5))


def detail(center,dist,meta,out):
    observed = center[0]
    for i,name in enumerate(f.REGIONS):
        for j,pop in enumerate(p.POPS):
            for k,order in enumerate(f.LABELS):
                x = observed[i,j,k]
                d = dist[:,i,j,k]
                keys = dict(**meta,region=name,pop=pop,order=order)
                for l,model in enumerate(MODELS):
                    out["levels"].append(dict(**keys,model=model,value=x[l],se=d[:,l].std(ddof=1)))
                    if j==2 and order in f.GROUPS and l:
                        cov = np.cov(d[:,[0,l]],rowvar=False)
                        kind,lo,hi = p.ref.fieller(x[0],x[l],cov)
                        out["ratios"].append(dict(**keys,model=model,kind=kind,
                                value=x[l]/x[0] if x[0] else np.nan,lo=lo,hi=hi))
    point,boot = terms(center[:,:,2]),terms(dist[:,:,2])
    for name,v in point.items():
        a = np.concatenate([v,v[:,1:2]-v[:,:1]],axis=1)
        b = np.concatenate([boot[name],boot[name][:,1:2]-boot[name][:,:1]],axis=1)
        for i,region in enumerate(f.REGIONS+["second_first"]):
            for k,order in enumerate(f.LABELS):
                out["effects"].append(dict(**meta,term=name,region=region,order=order,
                                              value=a[0,i,k],se=b[:,i,k].std(ddof=1)))


def joint(blocks,grid,reps=t.REPS):
    dist = distributions(blocks,SEED,reps)
    meta = dict(width=grid[0],offset=grid[1],first=len(blocks[0]),second=len(blocks[1]),
                draws=reps,missing=reps-len(dist),usable=bool(len(dist)>=.99*reps))
    out = {k:[] for k in ["levels","effects","test","ratios","cov"]}
    if not meta["usable"]:
        return meta,out
    center = forecast(np.stack([v.sum(axis=0) for v in blocks])[None])
    detail(center,dist,meta,out)
    for (family,terms0),point,boot in zip(FAMILY,contrasts(center),contrasts(dist),strict=True):
        tags = [(i,j,k) for i in f.REGIONS[:2] for j in f.GROUPS for k in terms0]
        obs,d = point.ravel(),boot.reshape(len(dist),-1)
        cov = np.cov(d,rowvar=False)
        se,crit,lo,hi = t.simultaneous(obs,d)
        mx = (abs(d-obs)/se).max(axis=1)
        for k,(region,order,name) in enumerate(tags):
            keys = dict(**meta,family=family,region=region,order=order,term=name)
            adj = (1+np.count_nonzero(mx>=abs(obs[k])/se[k]))/(len(dist)+1)
            out["test"].append(dict(**keys,value=obs[k],se=se[k],critical=crit,
                                    lo=lo[k],hi=hi[k],adjusted=adj))
            for a,(area,cls,label) in enumerate(tags):
                out["cov"].append(dict(**keys,other_region=area,other_order=cls,
                                       other_term=label,cov=cov[k,a]))
    return meta,out


def audit(levels,n,group,site,marks,fold,x):
    regions = t.assignment(levels)[0]
    def total(w):
        return np.stack([w[regions==k].sum(axis=0) for k in range(2)])[None]
    obs = forecast(total(x))[0]
    ref = f.predict(total(f.pack(n,group,site)))[0]
    np.testing.assert_allclose(obs[..., :2],ref[..., [0,3]],atol=1.e-13)
    known = pd.read_csv(m.o.ROOT/"results"/"lrg_forecast_effects.csv")
    known = known[(known.width==6) & known.model.isin(["score","observed"])]
    if len(known)!=72:
        raise ValueError("missing Z148")
    for row in known.itertuples():
        target = obs[f.REGIONS.index(row.region),p.POPS.index(row.pop),
                     f.LABELS.index(row.order),MODELS.index(row.model)]
        np.testing.assert_allclose(target,row.value,atol=1.e-13)
    ok = site["n_orbit"]>=8
    h = m.o.geo.ARCMIN/2.
    edges = np.arcsin(np.sqrt(np.arange(1.,6.)/6.)*np.sin(2.1*h))/h
    cell = np.searchsorted(edges,site["r"],side="right")+6*(site["score"]>=6.)
    worst = 0.
    for region in range(2):
        for j,cls in enumerate(f.ORDER_IDS):
            train = ok & (fold!=region) & (site["tag"]>=2) & (site["dz"]==cls)
            means = np.empty((12,4))
            for k in range(12):
                index = train & (cell==k)
                means[k] = site["orbit"][index,0].mean()/marks[index].mean(axis=0)
            for pop in range(2):
                use = ok & (fold==region) & (site["tag"]//2==pop) & (site["dz"]==cls)
                weight = (site["u"][use]-1.)/n[regions==region,pop].sum()
                estimate = weight@(means[cell[use]]*marks[use])
                worst = max(worst,abs(estimate-obs[region,pop,j,1:]).max())
    if worst>1.e-13:
        raise ArithmeticError("region audit")
    return worst,abs(obs[..., :2]-ref[..., [0,3]]).max()


def run():
    levels,n,group,site = q.load()
    fold,_ = f.support(levels,n,group,site)
    marks,identity,event_identity = scales(site)
    x = pack(n,group,site,marks)
    maximum,old = audit(levels,n,group,site,marks,fold,x)
    tables = dict(summary=summary(site,marks,fold),coverage=[],effects=[],levels=[],test=[],
                  ratios=[],cov=[],audit=[dict(full_error=identity,site_error=event_identity,
                                               direct=maximum,previous=old)])
    for grid in t.m.GRIDS:
        meta, data = joint(f.by_grid(levels,x,grid),grid)
        tables["coverage"].append(meta)
        for name,rows in data.items():
            tables[name].extend(rows)
    for name,rows in tables.items():
        write(name,rows)
    print(tables["audit"])
    print(pd.DataFrame(tables["test"]).head(16)[["region","order","term","value","lo","hi","adjusted"]].to_string(index=False))


if __name__=="__main__":
    run()
