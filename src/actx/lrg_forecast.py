"""Z148. Exchange ACT radial forecasts between disjoint sets of clusters."""
import numpy as np
import pandas as pd

from . import lrg_orbit as q
from .compact import write_csv

m, p, z, t = q.m, q.p, q.z, q.t
SEED = 1483229
ORDER_IDS = (0,2,3)
LABELS = ["compatible","foreground","background","separated"]
GROUPS = ["compatible","separated"]
MODELS = ["observed","constant","radius","score"]
CHANGES = ["radius_step","score_step","radius_error","score_error"]
TOLERANCE = ["above_lower","below_upper"]
REGIONS = ["first","second","pooled"]


def write(name, rows):
    write_csv(m.o.ROOT/"results"/("lrg_forecast_"+name+".csv"),pd.DataFrame(rows))


def pack(n,group,site):
    """By cell, two denominators, observed numerators and four arrays per bin."""
    keep = (site["n_orbit"]>=8) & np.isin(site["dz"],ORDER_IDS)
    j = group[keep]
    order = np.searchsorted(ORDER_IDS, site["dz"][keep])
    pop = site["tag"][keep]//2
    k, nb = q.bins(site["r"][keep], 6, site["score"][keep])
    inc = site["u"][keep]-1.
    field = site["actual"][keep,0]
    orbit = site["orbit"][keep,0]
    head = np.ravel_multi_index((j,pop,order),(len(n),2,3))
    obs = np.bincount(head,weights=inc*field,minlength=len(n)*6)
    key = np.ravel_multi_index((j,order,k),(len(n),3,nb))
    bins = np.stack([np.bincount(key,weights=w,minlength=len(n)*3*nb)
            for w in [pop,pop*orbit,(1-pop)*inc,pop*inc]],axis=1)
    return np.concatenate([n,obs.reshape(len(n),6),bins.reshape(len(n),-1)],axis=1)


def unpack(raw):
    """Axes of raw are replicate, region and flat statistic."""
    if raw.shape[1:] != (2,152):
        raise ValueError("paired regional total expected")
    n = raw[:,:,:2]
    y = raw[:,:,2:8].reshape(len(raw),2,2,3)
    cells = raw[:,:,8:].reshape(len(raw),2,3,2,6,4)
    return n,y,cells


def valid(raw):
    n,_,bins = unpack(raw)
    return (n>0.).all(axis=(1,2)) & (bins[...,0]>0.).all(axis=(1,2,3,4))


def predict(raw):
    """Always train in the opposite region. Population denominators are pooled last."""
    n,y,cells = unpack(raw)
    if not valid(raw).all():
        raise ArithmeticError("missing area or profile bin")
    # Last dimensions of counts and signal are redshift order, SNR class and radius.
    count,signal = np.moveaxis(cells[:,::-1,...,:2],-1,0)
    coeff = np.moveaxis(cells[...,2:],-1,2)
    output = [y]
    for axes in [(-2,-1),(-2,),()]:
        x = signal.sum(axis=axes,keepdims=True)/count.sum(axis=axes,keepdims=True)
        output.append((coeff*x[:,:,None]).sum(axis=(-2,-1)))
    forecast = np.stack(output,axis=-1)
    n = np.concatenate([n,n.sum(axis=1,keepdims=True)],axis=1)
    both = np.concatenate([forecast,forecast.sum(axis=1,keepdims=True)],axis=1)/n[:,:,:,None,None]
    both = np.concatenate([both,both[:,:,0:1]-both[:,:,1:2]],axis=2)
    return np.concatenate([both,both[:,:,:,1:].sum(axis=3,keepdims=True)],axis=3)


def contrasts(predictions):
    chosen = predictions[:,2,2][:,[0,3]]
    d,c,r,s = np.moveaxis(chosen,-1,0)
    model = np.stack([r-c,s-r,d-r,d-s],axis=-1)
    goal = np.stack([s-.8*d,1.2*d-s],axis=-1)
    np.testing.assert_allclose(model[:,:,2]-model[:,:,3],model[:,:,1],atol=1.e-13)
    return model,goal


def by_grid(levels,x,scale):
    blocks = p.split_blocks(levels,x,scale)
    if len(blocks)!=2:
        raise ValueError("need both regions")
    return blocks


def draw(blocks,reps,seed):
    rng = np.random.default_rng(seed)
    result = np.empty((reps,2,blocks[0].shape[1]))
    for i in range(0,reps,512):
        take = result[i:i+512]
        for k,g in enumerate(blocks):
            n = len(g)
            take[:,k] = rng.multinomial(n,np.full(n,1./n),size=len(take)) @ g
    return result


def support(levels,n,group,site):
    fold, gap = t.assignment(levels)
    where = fold[group]
    if gap<=.25 or len(np.intersect1d(site["center"][where==0],site["center"][where==1])):
        raise ValueError("overlap")
    ring, _ = q.bins(site["r"],6)
    score = site["score"]>=6.
    rows = []
    for k,region in enumerate(REGIONS[:2]):
        for pop,name in enumerate(p.POPS[:2]):
            use = (where==k) & (site["tag"]//2==pop) & (site["n_orbit"]>=8)
            for order in ORDER_IDS:
                ok = use & (site["dz"]==order)
                for s in [0,1]:
                    sel = ok & (score==s)
                    counts = np.bincount(ring[sel],minlength=6)
                    rows.append(dict(region=region,pop=name,gap=gap,cells=len(np.unique(levels[fold==k]//2)),
                            n=n[fold==k,pop].sum(),order=m.SLICES[order],high=s,events=sel.sum(),
                            centres=len(np.unique(site["center"][sel])),
                            **{"rad"+str(k):int(v) for k,v in enumerate(counts)}))
    return where,rows


def verify(levels, n, site, where, obs):
    """Use direct sums over target sites, without the compressed cell layout."""
    fold = t.assignment(levels)[0]
    ok = site["n_orbit"]>=8
    h = q.m.o.geo.ARCMIN/2.
    edges = np.arcsin(np.sqrt(np.arange(1.,6.)/6.)*np.sin(2.1*h))/h
    k = np.searchsorted(edges,site["r"],side="right")
    marked = k+6*(site["score"]>=6.)
    largest = 0.
    for region in range(2):
        for j,cls in enumerate(ORDER_IDS):
            train = ok & (where!=region) & (site["tag"]>=2) & (site["dz"]==cls)
            for pop in range(2):
                use = ok & (where==region) & (site["tag"]//2==pop) & (site["dz"]==cls)
                den = n[fold==region,pop].sum()
                coeff = (site["u"][use]-1.)/den
                values = [coeff@site["actual"][use,0]]
                for code in [np.zeros_like(k),k,marked]:
                    pred = np.zeros(use.sum())
                    for b in np.unique(code[use]):
                        mu = site["orbit"][train & (code==b),0].mean()
                        pred[code[use]==b] = mu
                    values.append(coeff@pred)
                diff = abs(np.array(values)-obs[region,pop,j]).max()
                if diff>1.e-13:
                    raise AssertionError("mismatched direct forecast")
                largest = max(largest,diff)
    prev = pd.read_csv(m.o.ROOT/"results"/"lrg_orbit_effects.csv").query(
            "case=='default' and nb==6 and field=='y4' and term=='change'").set_index("order")
    for k,name in enumerate(LABELS[:3]+["sum"]):
        np.testing.assert_allclose(obs[2,2,k,0],prev.loc[name,"value"],atol=1.e-13)
    return largest


def details(obs,d,meta):
    a, b = [], []
    for r,region in enumerate(REGIONS):
        for j,pop in enumerate(p.POPS):
            for k,order in enumerate(LABELS):
                keys = dict(**meta,region=region,pop=pop,order=order)
                y = obs[r,j,k]
                x = d[:,r,j,k]
                for l,model in enumerate(MODELS):
                    diff = x[:,0]-x[:,l]
                    a.append(dict(**keys,model=model,value=y[l],se=x[:,l].std(ddof=1),
                                  error=y[0]-y[l],error_se=diff.std(ddof=1)))
                    if l and j==2 and order in GROUPS:
                        cov = np.cov(x[:,[0,l]],rowvar=False)
                        kind,lo,hi = p.ref.fieller(y[0],y[l],cov)
                        ratio = y[l]/y[0] if y[0]!=0. else np.nan
                        b.append(dict(**keys,model=model,value=ratio,kind=kind,lo=lo,hi=hi,
                                      var_d=cov[0,0],var_f=cov[1,1],cov=cov[0,1]))
    return a,b


def joint(blocks,grid,reps=t.REPS):
    total = np.stack([g.sum(axis=0) for g in blocks])[None]
    raw = draw(blocks,reps,SEED)
    ok = valid(raw)
    meta = dict(width=grid[0],offset=grid[1],first=len(blocks[0]),second=len(blocks[1]),
                draws=reps,missing=int((~ok).sum()),usable=bool(ok.mean()>=.99))
    output = {name:[] for name in ["test","cov","effects","ratios"]}
    if not meta["usable"]:
        return meta,output
    center = predict(total)
    trial = predict(raw[ok])
    output["effects"], output["ratios"] = details(center[0],trial,meta)
    truth, dist = contrasts(center), contrasts(trial)
    for family,keys,obs,d in zip(["steps","precision"],[CHANGES,TOLERANCE],truth,dist,strict=True):
        obs = obs.ravel()
        d = d.reshape(len(d),-1)
        se,crit,lo,hi = t.simultaneous(obs,d)
        cov = np.cov(d,rowvar=False)
        mx = (abs(d-obs)/se).max(axis=1)
        for i in range(len(obs)):
            row = dict(**meta,family=family,order=GROUPS[i//len(keys)],term=keys[i%len(keys)])
            adj = (1+np.count_nonzero(mx>=abs(obs[i])/se[i]))/(len(d)+1)
            output["test"].append(dict(**row,value=obs[i],se=se[i],critical=crit,
                                  lo=lo[i],hi=hi[i],adjusted=adj))
            for j in range(len(obs)):
                output["cov"].append(dict(**row,other=GROUPS[j//len(keys)],second_term=keys[j%len(keys)],
                                          cov=cov[i,j]))
    return meta,output


def run():
    levels,n,group,site = q.load()
    x = pack(n,group,site)
    where,rows = support(levels,n,group,site)
    point = predict(np.stack([g.sum(axis=0) for g in by_grid(levels,x,(6,0))])[None])[0]
    discrepancy = verify(levels,n,site,where,point)
    tables = dict(support=[dict(**item,direct_error=discrepancy) for item in rows],
                  coverage=[],test=[],cov=[],effects=[],ratios=[])
    for grid in t.m.GRIDS:
        meta,output = joint(by_grid(levels,x,grid),grid)
        tables["coverage"].append(meta)
        for key,items in output.items():
            tables[key].extend(items)
    for name,items in tables.items():
        write(name,items)
    print("support",len(rows),"gap",rows[0]["gap"],"direct error",discrepancy)
    print(pd.DataFrame(tables["test"]).head(12)[["order","term","value","lo","hi","adjusted"]].to_string(index=False))


if __name__=="__main__":
    run()
