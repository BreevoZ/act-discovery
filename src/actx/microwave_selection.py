"""Z50b. Check ACT cluster neighborhoods and radio detections in the map tests."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import microwave as h,radio_stats as r,catalog

m,s,p=h.m,h.s,r.p
TERMS=['total','incidence','within','hit_part','miss_part','hit_diff','miss_diff',
       'first_hit','other_hit','first_miss','other_miss']


def distance(t):
    m.pr.check_inputs(['act'])
    with catalog.table('act') as cat:
        u,v,sig=[cat[z].astype(float) for z in ['RADeg','decDeg','fixed_SNR']]
    if len(u)!=10040:
        raise ValueError('cluster catalog')
    ra,dec=r.r.locations(t,'both')
    result={}
    for key,use in [('all',np.ones(len(u),bool)),('six',sig>=6.)]:
        tree=cKDTree(p.xyz(u[use],v[use]))
        rows=[]
        for dx,dy in m.OFFSETS:
            a=(ra-dx/120.)%360.
            b=dec+dy/120.
            d,i=tree.query(p.xyz(a,b))
            sep=2.*np.arcsin(d/2.)/m.ARCMIN
            np.testing.assert_allclose(sep,abs(p.geo.vector(a,b,u[use][i],v[use][i])),
                            rtol=0.,atol=3.e-9)
            rows.append(sep)
        result[key]=np.array(rows).T
    return result


def radio(t,tag):
    """Coverage and central and eight offset counts, identified through the ACT component."""
    q=r.rp.targets(tag)
    z=r.project(q,r.rp.data(q,tag))
    idx=pd.Index(t.component)
    field=idx.get_indexer(q.component)
    chosen=q['mask'].eq('S')&q.group.eq('single')
    if np.any(field[chosen]<0) or not q.component[chosen].is_unique:
        raise ValueError('component id')
    loc=field[chosen]
    np.testing.assert_array_equal(t.iloc[loc][['x','y']].values,q.loc[chosen,['x','y']].values)
    selected=np.zeros(len(t),bool)
    selected[loc]=True
    hit=chosen.values[z['center']]
    j=field[z['center'][hit]]
    reg=z['slot'][hit]
    rad=np.hypot(z['west'][hit],z['north'][hit])
    cut={}
    for size in [25,40,60]:
        kee=rad<=size
        n=np.zeros((len(t),9),int)
        np.add.at(n,(j[kee],reg[kee]),1)
        cut[str(size)]=n
    return selected,cut


def clusters(out,t,data,dist):
    ok,z=h.prepare(data[0])
    for group,radius in [('all',5.),('all',10.),('all',15.),('all',25.),('six',15.)]:
        far=dist[group]>radius
        label=group+str(int(radius))
        k=ok&far[:,:1]
        h.evaluate(out,t,k,z,label)
        if label!='all15':
            continue
        # Respect actual control positions. Only change their own validity flags.
        ds=[dict(d,flags=d['flags']&safe[:,None]) for d,safe in zip(data,far.T,strict=True)]
        n,off=h.controls(ds)
        for key,value in [('common',z),('control',off),('paired',z-off)]:
            h.evaluate(out,t,k&(n>=2),value,label+'_'+key)


def components(group,j,size,radio,z):
    """All four groups required separately in each sky cell for this identity."""
    v=np.zeros((size,2,2,z.shape[1]+1))
    use=group>=0
    np.add.at(v,(j[use],group[use],radio[use].astype(int)),np.column_stack([np.ones(use.sum()),z[use]]))
    n=v[:,:,:,0]
    cnt=n.sum(axis=2)
    keep=n.min(axis=(1,2))>0.
    weight=cnt.prod(axis=1)/np.maximum(1.,cnt.sum(axis=1))*keep
    freq=n[:,:,1]/np.maximum(1.,cnt)
    m=v[:,:,:,1:]/np.maximum(1.,n[:,:,:,None])
    mean=(v[:,:,:,1:].sum(axis=2)/np.maximum(1.,cnt[:,:,None]))
    total=mean[:,0]-mean[:,1]
    off,on=m[:,:,0],m[:,:,1]
    mix=(freq[:,0]-freq[:,1])[:,None]*(on-off).mean(axis=1)
    p=freq.mean(axis=1)[:,None]
    hit=on[:,0]-on[:,1]
    miss=off[:,0]-off[:,1]
    a,b=p*hit,(1.-p)*miss
    np.testing.assert_allclose(total[keep],(mix+a+b)[keep],atol=1.e-10)
    values=np.stack([total,mix,a+b,a,b,hit,miss,on[:,0],on[:,1],off[:,0],off[:,1]],axis=-1)
    return weight,weight[:,None,None]*values,(cnt.sum(axis=1)*keep).astype(int),weight[:,None]*freq


def stratified(block,parts,radio):
    code,j=np.unique(block,return_inverse=True)
    layers=[components(g,j,len(code),radio,z) for g,z in parts]
    w,v,n,f=[np.stack(x,axis=1) for x in zip(*layers)]
    ok=(w>0.).any(axis=1)
    base=dict(regions=len(code),shared=ok.sum(),support1=n[:,0].sum(),support2=n[:,-1].sum(),
         weight1=w[:,0].sum(),weight2=w[:,-1].sum())
    if ok.sum()<4 or (w.sum(axis=0)<=w.max(axis=0)).any():
        return dict(**base,valid=0),[]
    w=w[ok]
    point,se,_=s.estimate(w,v[ok].reshape(len(w),w.shape[1],-1))
    a,b=s.estimate(w,f[ok])[0]
    records=[]
    for value,err in zip(point.reshape(-1,len(TERMS)),se.reshape(-1,len(TERMS))):
        records.append(dict(**dict(zip(TERMS,value)),**dict(zip((k+'_se' for k in TERMS),err))))
    return dict(**base,valid=1,q1=a,q2=b),records


def check(out,t,ok,z,survey,radio,label,width=6.,offset=0.):
    keys=s.class_labels(t)
    block=s.rs.sky_blocks(t.ra.values,t.dec.values,width,offset)
    tests=h.groupings(keys,z)
    for name in ['core_AB','edge_AB','radial','transverse']:
        use=ok[:,int(name=='edge_AB')]
        coeff=[(g[use],v[use]) for g,v in tests[name]]
        design,stats=stratified(block[use],coeff,radio[use])
        base=dict(tag=survey,case=label,width=width,offset=offset,test=name,fields=use.sum(),**design)
        out['design'].append(base)
        for mapname,row in zip(h.NAMES,stats):
            out['composition'].append(dict(**base,map=mapname,**row))


def run():
    t,data=m.collect()
    ok,z=h.prepare(data[0])
    out=dict(estimates=[],design=[],composition=[])
    dist=distance(t)
    clusters(out,t,data,dist)
    for tag in r.rp.TAGS:
        sel,counts=radio(t,tag)
        k=sel[:,None]&ok
        hit=counts['40'][:,0]>0
        for key,x in [('all',sel),('hit',hit),('miss',~hit)]:
            h.evaluate(out,t,k&x[:,None],z,tag+'_'+key)
        check(out,t,k,z,tag,hit,'main')
        check(out,t,k,z,tag,hit,'grid',12.,0.)
        check(out,t,k,z,tag,hit,'grid',6.,3.)
        check(out,t,k&(dist['all'][:,:1]>15.),z,tag,hit,'all15')
        for size in ['25','60']:
            check(out,t,k,z,tag,counts[size][:,0]>0,'radius'+size)
        check(out,t,k,z,tag,(counts['40'][:,1:]>0).any(axis=1),'off_any')
    for key,rows in out.items():
        h.write('selection' if key=='estimates' else key,rows)
    tab=pd.DataFrame(out['composition'])
    print(tab[(tab.case=='main')&tab['map'].isin(m.MAPS[:2])][['tag','test','map','shared',
          'q1','q2','total','incidence','within','within_se']].to_string(index=False))


if __name__=='__main__':
    run()
