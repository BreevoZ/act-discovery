"""Z150. Joint sky errors for the direction component on four maps and matched apertures."""
import numpy as np
import pandas as pd

from . import lrg_spectral_sums as a, lrg_orbit as q

r,m,z,t = q.r,q.m,q.z,q.t
WINDOWS = ["native","sites","matched","broad"]
LABELS = ["compatible","foreground","background","separated"]
FIELDS = m.a.FIELDS + ["single_delta","triple_delta"]
STAT = ["angle","angle_raw","actual","reference_term"]
SUBSETS = ["main","complete","radio"]
REDSHIFT = (0,2,3)
SEED = 1506431
GROUPS = [LABELS[0],LABELS[-1]]
PRIMARY = [("native",[(w,j,k) for w in ["native"] for j in GROUPS for k in FIELDS]),
           ("match",[(w,j,k) for w in ["matched","broad","broad_matched"]
                     for j in GROUPS for k in FIELDS[-2:]])]


def summaries(n,group,site,paired,case="main"):
    if case not in SUBSETS:
        raise ValueError("case")
    ok0, ok = site["n_orbit"]>=8, paired["keep"].copy()
    if np.any(ok & ~ok0) or np.any(paired["counts"]>site["n_orbit"]):
        raise ValueError("angular support")
    if case=="complete":
        ok0 &= site["n_orbit"]==16
        ok &= paired["counts"]==16
    if case=="radio":
        ok0 &= site["radio"]
        ok &= site["radio"]
    raw = site["actual"]
    desc = [(ok0,raw,site["orbit"]),(ok,raw,site["orbit"]),
            (ok,raw,paired["narrow"]),(ok,paired["broad"],paired["orbit"])]
    sums = []
    for keep,f,orbit in desc:
        use = keep & np.isin(site["dz"],REDSHIFT)
        weight = site["u"][use]-1.
        diff = (f-orbit)[use]
        marks = np.column_stack([np.ones(len(weight)),weight,diff,
                                 diff*weight[:,None],f[use]*weight[:,None]])
        shape = (len(n),2,len(REDSHIFT))
        key = np.ravel_multi_index((group[use],site["tag"][use]//2,
                    np.searchsorted(REDSHIFT,site["dz"][use])),shape)
        sums.append(np.stack([np.bincount(key,weights=x,minlength=np.prod(shape))
                              for x in marks.T],axis=1).reshape(shape+(14,)))
    body = np.stack(sums,axis=2)
    return np.concatenate([n[:,:,None],body.reshape(len(n),2,-1)],axis=2).reshape(len(n),-1)


def unpack(raw):
    nuf = raw.reshape(len(raw),2,169)
    return nuf[:,:,0],nuf[:,:,1:].reshape(len(raw),2,4,3,14)


def valid(raw):
    n,v = unpack(raw)
    return (n>0).all(axis=1) & (v[:,1,:,:,0]>0.).all(axis=(1,2))


def estimate(raw):
    if not valid(raw).all():
        raise ArithmeticError("empty random class or population")
    n,v = unpack(raw)
    mu = v[:,1,:,:,2:6]/v[:,1,:,:,:1]
    prob = v[:,0,:,:,1]/n[:,0,None,None]-v[:,1,:,:,1]/n[:,1,None,None]
    correction = mu*prob[...,None]
    terms = v[:,0,:,:,6:]/n[:,0,None,None,None]-v[:,1,:,:,6:]/n[:,1,None,None,None]
    angular,actual = np.split(terms,2,axis=-1)
    x = np.stack([angular-correction,angular,actual,correction],axis=3)
    x = np.concatenate([x,x[:,:,1:].sum(axis=2,keepdims=True)],axis=2)
    return np.concatenate([x,x[...,2:]-x[...,:1]],axis=-1)


def select(x):
    v = x[:,:,:,0]
    # Keep the redshift groups together when taking map and window differences.
    base = v[:,0][:,[0,3]]
    match = v[:,2:4][:,:,[0,3],-2:]
    extended = np.concatenate([match,match[:,1:]-match[:,:1]],axis=1)
    return [base.reshape(len(x),-1),extended.reshape(len(x),-1)]


def support(blocks,case):
    full = sum(v.sum(axis=0,keepdims=True) for v in blocks)
    n,v = unpack(full)
    usable = all(valid(full-b).all() for b in blocks)
    rows = []
    for i,pop in enumerate(q.p.POPS[:2]):
        for j,win in enumerate(WINDOWS):
            for k,order in enumerate(LABELS[:3]):
                item = v[0,i,j,k]
                rows.append(dict(case=case,pop=pop,window=win,order=order,usable=usable,
                       events=int(item[0]),n=int(n[0,i]),change=item[1]/n[0,i]))
    if not usable:
        return rows,[]
    names = [WINDOWS,LABELS,STAT,FIELDS]
    estimates = [dict(case=case,**result) for result in
                 r.prior.point_rows(blocks,estimate,["window","order","stat","field"],names)]
    return rows,estimates


def residuals(x):
    y = x[:,:3]
    return np.stack([y[:,0]-y[:,1],y[:,1]-y[:,2],y[:,0]-y[:,2]],axis=1)


def joint(blocks,grid,reps=t.REPS):
    raw = z.boot(blocks,reps=reps,seed=SEED)
    ok = valid(raw)
    meta = dict(width=grid[0],offset=grid[1],blocks=sum(map(len,blocks)),draws=len(raw),
                missing=int((~ok).sum()),usable=ok.mean()>=.99)
    out = {k:[] for k in ["test","cov","loss","map_cov"]}
    if not meta["usable"]:
        return meta,out
    point = estimate(sum(g.sum(axis=0,keepdims=True) for g in blocks))
    draws = estimate(raw[ok])
    for (family,keys),p0,d in zip(PRIMARY,select(point),select(draws),strict=True):
        obs = p0[0]
        se,crit,lo,hi = t.simultaneous(obs,d)
        cov = np.cov(d,rowvar=False)
        mx = (abs(d-obs)/se).max(axis=1)
        for k,(win,order,mark) in enumerate(keys):
            hdr = dict(**meta,family=family,window=win,order=order,field=mark)
            adj = (1+np.count_nonzero(mx >= abs(obs[k])/se[k]))/(len(d)+1)
            out["test"].append(dict(**hdr,value=obs[k],se=se[k],critical=crit,
                                     lo=lo[k],hi=hi[k],adjusted=adj))
            for j,(other,cls,label) in enumerate(keys):
                out["cov"].append(dict(**hdr,other_window=other,other_order=cls,
                      other_field=label,cov=cov[k,j]))
    # Distinguish dropped sites from removal of some of the angles at retained sites.
    lost = residuals(point)[0]
    errs = residuals(draws).std(axis=0,ddof=1)
    for i,tag in enumerate(["sites","angles","total"]):
        for j in [0,3]:
            for k,stat in enumerate(STAT[:3]):
                if stat=="actual" and tag=="angles":
                    np.testing.assert_allclose(lost[i,j,k],0.,atol=1.e-13)
                    continue
                for l,name in enumerate(FIELDS):
                    out["loss"].append(dict(**meta,removed=tag,order=LABELS[j],stat=stat,
                                  field=name,value=lost[i,j,k,l],se=errs[i,j,k,l]))
    for i,win in enumerate(WINDOWS):
        for j in [0,3]:
            sample = draws[:,i,j,0,:4]
            corr = np.corrcoef(sample,rowvar=False)
            cov = np.cov(sample,rowvar=False)
            for k,fi in enumerate(FIELDS[:4]):
                for l,fj in enumerate(FIELDS[:4]):
                    out["map_cov"].append(dict(**meta,window=win,order=LABELS[j],first=fi,second=fj,
                                           cov=cov[k,l],correlation=corr[k,l]))
    return meta,out


def audit(records):
    ref = pd.read_csv(m.o.ROOT/"results"/"lrg_orbit_effects.csv")
    base = ref[(ref["case"]=="default") & (ref.nb==6)]
    checked = 0
    for row in records:
        if row["case"]!="main" or row["window"]!="native" or row["field"] not in FIELDS[:4]:
            continue
        label = row["order"]
        if row["field"]!="y4" and label=="compatible":
            continue
        if row["stat"]=="reference_term":
            continue
        term = "change" if row["stat"]=="actual" else row["stat"]
        source = base[(base.field==row["field"]) & (base.order==("sum" if label=="separated" else label)) &
                     (base.term==term)]
        if len(source)!=1:
            raise ValueError("previous measurement")
        np.testing.assert_allclose([row["value"],row["se"]],
                                   [source.iloc[0].value,source.iloc[0].se],atol=1.e-13)
        checked += 1
    if checked!=39:
        raise ValueError("missing native test")


def run():
    levels,n,group,site = q.load()
    paired = a.fetch()
    tables = dict(support=[],effects=[],test=[],cov=[],coverage=[],loss=[],map_cov=[])
    for case in SUBSETS:
        values = summaries(n,group,site,paired,case)
        rows, data = support(r.group(levels,values,(6,0)),case)
        tables["support"].extend(rows)
        tables["effects"].extend(data)
        if case=="main":
            for grid in t.m.GRIDS:
                meta,out = joint(r.group(levels,values,grid),grid)
                tables["coverage"].append(meta)
                for key,items in out.items():
                    tables[key].extend(items)
    audit(tables["effects"])
    for key,data in tables.items():
        a.write(key,data)
    print(pd.DataFrame(tables["test"]).head(24)[["window","order","field","value",
                                                  "lo","hi","adjusted"]].to_string(index=False))


if __name__=="__main__":
    run()
