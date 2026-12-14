"""Z38. Block summaries for all combinations of ACT coverage cuts and their controls."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from . import coverage_gate as g, pair_field as p, pair_field_estimator as m
from . import catalog, width_xray as west
from .compact import signature

c,s,grid,cell,al=p.c,p.s,p.grid,p.cell,p.al
BASE=p.survey.BASE/'coverage'
AREAS=['full','west']
CL=['matched','other','act_near','act_other_near','act_partial',
    'xmatch','xother','x_near','x_other_near','x_partial']
FIELDS=g.FRACTIONS+cell.FIELDS+CL
H=al.FILTERS['broad']
BATCH=4
CHUNK=14000
MAP=slice(len(g.FRACTIONS),len(g.FRACTIONS)+len(cell.FIELDS))


def detection(inputs,cat):
    with catalog.table('xray') as t:
        np.testing.assert_allclose(c.points(t['RA_XFIT'],t['DEC_XFIT']),cat.gas,atol=1.e-13)
        xz=t['BEST_Z'].astype(float)
    if not np.isfinite(xz).all():
        raise ValueError('redshift')
    for xy,z in [(cat.xy,cat.z),(cat.gas,xz)]:
        flags=g.proximity(inputs[0],inputs[3],cell.cluster_xy(inputs[0],xy))
        near=flags[:,:2].any(axis=1)
        yield cKDTree(xy),z,near,flags[:,2]


def labels(tab,info):
    """Catalog bands per .2 in normalized area, including the 3 arcmin hole."""
    tree,z,near,partial=info
    centers=c.points(tab.ra.values,tab.dec.values)
    pairs=cKDTree(centers).sparse_distance_matrix(tree,np.sqrt(1.2)*al.RADII[-1]/tab.chi.min(),
                                                  output_type='ndarray')
    i,j=pairs['i'],pairs['j']
    other=(abs(tab.z.values[i]-z[j])>=.03*(1.+tab.z.values[i])).astype(int)
    a2=p.r.b.INNER*tab.chi.values[i]**2
    dist2=(pairs['v']*tab.chi.values[i])**2
    out=np.zeros((len(tab),5,3))
    for k,r in enumerate(al.RADII):
        idx=np.searchsorted(al.BINS,(dist2-a2)/(r*r-a2),side='right')-1
        t=(idx>=0)&(idx<5)
        a,b=i[t],j[t]
        bands=idx[t]
        weight=H[bands]*np.where(bands==1,.5,1.)
        np.add.at(out[:,:,k],(a,other[t]),weight)
        pick=near[b]
        np.add.at(out[:,:,k],(a[pick],2+other[t][pick]),weight[pick])
        pick=partial[b]&(other[t]==0)
        np.add.at(out[:,4,k],a[pick],weight[pick])
    return out


def verify_labels(tab,det,measured):
    diff=0.
    for j,(tree,z,near,partial) in enumerate(det):
        parts=[]
        for keep in [np.ones(len(z),bool),near,partial]:
            raw=p.r.direct(tab.rename(columns={'q':'weight'}),tree.data[keep],z[keep])
            parts.append(np.einsum('kbf,b->fk',raw,H))
        truth=np.concatenate([parts[0],parts[1],parts[2][:1]])
        diff=max(diff,abs(truth-measured[j*5:(j+1)*5]).max())
    if diff>1.e-12:
        raise ArithmeticError(('catalog audit',diff))
    return diff


def fields(band,loss,tab,det,main):
    n=len(tab)
    y=np.zeros((n,len(FIELDS),3))
    y[:,:len(g.FRACTIONS)]=np.einsum('nkbf,b->nfk',loss,H)
    use=band[main]
    if (use[...,1]<=0.).any():
        raise ArithmeticError('empty band in selection')
    y[main,MAP]=np.einsum('nkbf,b->nfk',use[...,3:8]/use[...,1:2],H)
    y[:,-len(CL):]=np.concatenate([labels(tab,t) for t in det],axis=1)
    return y


def optical(tab,ref):
    """Absorb anchor sign and cross-half factors in both summary arrays."""
    data=ref.measure(tab.ra.values,tab.dec.values,tab.chi.values)
    weight=m.CROSS[tab.list_id.values]
    both=np.einsum('np,npwki->nwki',weight,data)
    z=np.stack([both[:,0]+both[:,1],both[:,4]],axis=1)
    # Undo the count kernel's scale factor to obtain simple weighted pair counts.
    a2=p.r.b.INNER*tab.chi.values**2
    norm=np.sqrt(al.RADII**2-a2[:,None])/12.
    return z[:,:,0],z[:,:,1]*norm[:,None,:]


def moments(tab,flags,sky,t,counts,where):
    """Retain the broad trace, signed optical vector and sky means for each list."""
    design=np.stack([g.balance(tab,flags,w) for w in where],axis=0)
    prod=np.einsum('nwi,nfi->nwf',t@al.TRACE,sky)
    cols=dict(z=tab.z.values,deep=(tab.kind.values%10>=3).astype(float),sky=sky,
              optical=t,counts=counts,product=prod)
    widths={k:v.shape[1:] for k,v in cols.items()}
    total=np.concatenate([v.reshape(len(tab),-1) for v in cols.values()],axis=1)
    result={key:[] for key in ['n','norm','norm2']+list(cols)}
    for li in range(3):
        pick=tab.list_id.values==li
        w=design[:,pick,:]*tab.q.values[None,pick,None]
        result['n'].append((w>0.).sum(axis=1))
        result['norm'].append(w.sum(axis=1))
        result['norm2'].append((w*w).sum(axis=1))
        b=w.transpose(0,2,1)@total[pick]
        start=0
        for k,shape in widths.items():
            end=start+int(np.prod(shape))
            result[k].append(b[...,start:end].reshape(len(where),len(g.DESIGNS),*shape))
            start=end
        if start!=total.shape[1]:
            raise ArithmeticError('summary dimensions')
    return {k:np.stack(v,axis=2) for k,v in result.items()}


def region(inputs,xy,det,ref,anchors,group,block,audit):
    tab=anchors.iloc[group[block]]
    patch=cell.prepare(inputs,tab.ra.values,tab.dec.values,tab.chi.values,xy)
    auxiliary=g.encode(patch,inputs[3])
    n=len(tab)
    sky=np.empty((n,len(FIELDS),3))
    t=np.empty((n,2,3))
    counts=np.empty_like(t)
    flags=np.empty((n,8),bool)
    err=np.zeros(4)
    ties=np.zeros(7,int)
    for start in range(0,n,CHUNK):
        idx=np.arange(start,min(n,start+CHUNK))
        rows=tab.iloc[idx]
        science=cell.rings(patch.measure(indices=idx))
        rings=auxiliary.measure(indices=idx)
        loss,x=g.unions(cell.rings(rings),science)
        err[0]=max(err[0],x)
        take,near=g.gates(loss,science)
        ties+=near
        flags[idx]=take
        sky[idx]=fields(science,loss,rows,det,take[:,0])
        t[idx],counts[idx]=optical(rows,ref)
        if audit:
            j=int(np.argmax(loss[...,-1].max(axis=(1,2))))
            exact=auxiliary.brute(idx[j])
            np.testing.assert_allclose(rings[j],exact,rtol=5.e-10,atol=2.e-14)
            err[1:]=[1.,abs(rings[j]-exact).max(),
                    verify_labels(rows.iloc[[j]],det,sky[idx[j],-len(CL):])]
            audit=False
    area=[np.ones(n,bool),west.west(tab)]
    return dict(block=block,audit=err,ties=ties,**moments(tab,flags,sky,t,counts,area))


def validate(z,ref):
    """Check both extremes of the factorial comparison against original Z31 products."""
    if not all(np.isfinite(v).all() for v in z.values()):
        raise ArithmeticError('nonfinite output')
    check=[]
    np.testing.assert_array_equal(z['block'],ref['block'])
    n,q=z['n'],z['norm']
    if ((n[:,:,7:8]>n[:,:,:8]).any() or (n[:,:,:8]>n[:,:,:1]).any()
        or (n[:,1]>n[:,0]).any() or (q**2>z['norm2']*n+1.e-4).any()):
        raise ArithmeticError('area selection')
    np.testing.assert_array_equal(n[:,0,-1],ref['initial'])
    for k,j in enumerate([0,7]):
        np.testing.assert_array_equal(n[:,0,j],ref['n'][:,k])
        for a,b in [('norm','norm'),('norm2','norm2'),('z','redshift')]:
            np.testing.assert_allclose(z[a][:,0,j],ref[b][:,k],atol=2.e-8)
        old_t=np.einsum('pq,gpqwi->gpwi',m.CROSS,ref['optical'][:,k])
        old_l=ref['obs'][:,k,:,p.FILTERS.index('broad')]
        old_p=np.einsum('pq,gpqwifj,ij->gpwf',m.CROSS,
            ref['cross'][:,k,:,:,:,:,p.FILTERS.index('broad')],al.TRACE)
        ix=[FIELDS.index(name if name!='usable' else 'union') for name in p.FIELDS]
        flip=np.where(np.array(p.FIELDS)=='usable',-1.,1.)
        new_l=np.take(z['sky'][:,0,j],ix,axis=-2)*flip[:,None]
        new_p=np.take(z['product'][:,0,j],ix,axis=-1)*flip
        line=[]
        for current,target in [(z['optical'][:,0,j],old_t),(new_l,old_l),(new_p,old_p)]:
            np.testing.assert_allclose(current,target,rtol=1.e-9,atol=2.e-8)
            line.append(abs(current-target).max())
        check.append(line)
    for name in g.STANDARD:
        np.testing.assert_allclose(q[:,:,g.DESIGNS.index(name),1:].sum(axis=-1),
                                   q[:,:,7,1:].sum(axis=-1),rtol=2.e-10,atol=1.e-8)
    return np.array(check)


def version(cat,blocks):
    return signature(Path(__file__),Path(g.__file__),Path(m.__file__),Path(west.__file__),
        Path(catalog.__file__),p.version(cat,blocks),cat.gas,AREAS,FIELDS,g.DESIGNS,
        H,al.TRACE,CHUNK,BATCH)


def collect(read_only=False):
    start=monotonic()
    parent=p.collect(read_only=True)
    cat=p.d.cp.Catalogs.read()
    blocks=parent['block']
    stamp=version(cat,blocks)
    paths=[BASE/f'{q:04d}.npz' for q in range(0,len(blocks),BATCH)]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('run coverage_extract first')
        s.verify()
        cell.native()
        grid.native()
    data=None
    parts=[]
    with s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=4) as pool:
        for i,path in enumerate(paths):
            group=blocks[i*BATCH:(i+1)*BATCH]
            sl=slice(i*BATCH,(i+1)*BATCH)
            pivot={k:v[sl] for k,v in parent.items()}
            def build():
                nonlocal data
                if data is None:
                    a,b,ref,info=p.survey.prepare(inputs[0])
                    np.testing.assert_array_equal(b,blocks)
                    p.survey.check(info)
                    det=list(detection(inputs,cat))
                    data=cell.cluster_xy(inputs[0],cat.xy),det,ref,a,a.groupby('block').indices
                def job(block):
                    return region(inputs,*data,block,block==group[0])
                z=p.stack(list(pool.map(job,group)))
                diff=validate(z,pivot)
                print('coverage',sl.stop,len(blocks),round(monotonic()-start,1),
                      'Z31',diff.max(),'ties',z['ties'].sum(),flush=True)
                return z
            parts.append(p.cached(path,signature(stamp,group),build))
    z={key:np.concatenate([item[key] for item in parts]) for key in parts[0]}
    answer=validate(z,parent)
    return z,answer


if __name__=='__main__':
    z,check=collect()
    print('checked',check,'areas',z['audit'][:,1].sum(),'ties',z['ties'].sum(axis=0))
