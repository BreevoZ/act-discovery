"""Z98. Add disjoint second-epoch resolved radio sources to the named ACT analyses."""
from pathlib import Path
import numpy as np
import pandas as pd
from . import racs_survivor_sample as base
from .compact import signature,write_csv,ROOT

d,b,u=base.d,base.b,base.u
s,a,pr=d.s,d.a,d.pr
PATH=d.PATH.with_name('resolved_apertures.npz')


def write(key,rows):
    write_csv(ROOT/'results'/('racs_resolved_'+key+'.csv'),pd.DataFrame(rows))


def new_matches(v):
    ids=[]
    counts=[]
    for j,key in enumerate(u.b.GROUPS):
        i,c,n,r=u.b.calibrated(v,key,'resolved')
        bright=(v['avg'][i]>=20.)&(v['avg'][i]<300.)
        mask=(v['dec'][i]>=-40.)&bright
        ok=mask&np.isfinite(c[:,0])
        counts.append(dict(code=key,north=mask.sum(),calibrated=ok.sum(),median_ref=np.median(n[ok]),
                          median_reach=np.median(r[ok]),median_shift=np.median(c[ok,0])))
        idx=i[ok]
        ra,dec=a.positions(v,idx)
        radio=u.Radio(idx,np.full(len(idx),j),ra,dec,v['avg'][idx],v['lr'][idx]-c[ok,0],None)
        ids.append(b.radio(v,radio))
    h=pd.concat(ids,ignore_index=True)
    if not h.r1.is_unique or not h.r2.is_unique:
        raise ValueError('new identities')
    return b.earlier(h),counts


def lookup(tab,archive):
    i=np.searchsorted(archive['index'],tab['index'].values)
    for col,field in [('index','index'),('r1','first'),('r2','second')]:
        np.testing.assert_array_equal(archive[field][i],tab[col])
    return archive['flags'][i]


def tables(v,archive):
    first,past=d.collect()
    old=b.earlier(first[first.dec>=-40.].copy())
    old=old[old.n10].copy()
    idx=old.index.values
    common={k:past[k][idx] for k in ['flags','field','cluster','xray']}
    np.testing.assert_array_equal(common['flags'],lookup(old,archive))
    if (len(old)!=4490 or base.positions(common['flags'],'main')[0].sum()!=3685 or
             base.positions(common['flags'],'clear10')[0].sum()!=2607):
        raise ValueError('Z92 selection mismatch')
    newer,counts=new_matches(v)
    f=lookup(newer,archive)
    ok=newer.n10.values&d.eligible(f)
    for j,rec in enumerate(counts):
        selected=newer.code.values==j
        rec.update(matched=(selected&newer.n10).sum(),footprint=(selected&d.eligible(f)).sum(),
                   both=(selected&ok).sum())
    new=newer[ok].reset_index(drop=True)
    return old,common,new,f[ok],counts


def add_labels(w,labels):
    """Distinguish the 6 arcmin source mask from the first-epoch size ratio."""
    values={('mask_'+name if name.startswith('wide') else name):v for name,v in labels.items()}
    if len(values)!=len(labels) or set(values)&set(w):
        raise ValueError('conflicting ACT and radio features')
    for name,val in values.items():
        w[name]=val


def extend(w,v,archive,z):
    idx=w['index'].values
    flag=v['p_flag'][idx]
    w['resolved']=flag.astype(int)
    if not w.r1.is_unique or not w.r2.is_unique or not w.n_row.is_unique:
        raise ValueError('duplicate matched entries')
    w['p_axis']=v['p_axis'][idx]
    w['p_peak']=v['p_peak'][idx]
    w['snr']=w.p_peak/w.p_noise
    w['norm_axis']=w.p_axis/np.sqrt(w.p_beam1*w.p_beam2)
    w['A1']=np.log(w.n_flux/w.flux)/b.NORTH
    w['A2']=np.log(w.n_flux/w.p_flux)/b.NORTH
    w['pa_cos']=np.cos(2.*np.deg2rad(v['pa'][idx]))
    w['pa_sin']=np.sin(2.*np.deg2rad(v['pa'][idx]))
    np.testing.assert_allclose(.5*(w.A1+w.A2),w.A,atol=1.e-12)
    scene=s.scene(v,archive)
    j=scene['idx'][idx]
    if np.any(j<0):
        raise ValueError('outside Z85')
    np.testing.assert_array_equal(scene['flags'][j],z['flags'])
    for key in ['main','raw_center','required','coord2','match20','match60']:
        good,labels=s.labels(scene,j,key)
        if not good.all():
            raise ValueError('footprint support')
        if key=='main':
            add_labels(w,labels)
        else:
            w[key]=labels['site']
    for name in ['wide','p_wide','p_noise','noise','sep','near','p_near','p_beam1','p_beam2',
                 'flux','p_flux','p_radius','tile','p_field','lr']:
        np.testing.assert_array_equal(w[name],v[name][idx])
    np.testing.assert_allclose(w.wide,w.flux.values/v['peak'][idx],atol=1.e-12)
    if (w.site_on[flag==0].sum()!=404 or w.site_on[base.positions(z['flags'],'main')[0]].sum()!=0):
        raise ValueError('site overlap')
    return w


def version():
    return signature(Path(__file__),d.version(),Path(base.__file__))


def collect(allow=False,rebuild=False):
    v,archive=a.collect()
    old,common,new,f,counts=tables(v,archive)
    if not allow and not PATH.exists():
        raise ValueError('run racs_resolved_data')
    def build():
        return d.build(new,f,*d.directions(new))
    side=pr.cached(PATH,version(),build)
    d.validate(new,f,side)
    if rebuild:
        direct=build()
        if list(side)!=list(direct):
            raise ValueError('schema')
        for key in side:
            np.testing.assert_array_equal(side[key],direct[key])
        print('verified new ACT positions',signature(*direct.values()),flush=True)
    w=pd.concat([old,new],ignore_index=True)
    z={k:np.concatenate([x,side[k]]) for k,x in common.items()}
    w=extend(w,v,archive,z)
    np.testing.assert_array_equal(w.resolved,np.r_[np.zeros(len(old)),np.ones(len(new))])
    n,positions,eligible=side['checked']
    info=dict(added=len(new),eligible=d.d.clear(f).sum(),size=PATH.stat().st_size,
              checked=n,locations=positions,usable=eligible,error=side['error'].item(),
              rounding=side['rounding'].max(),difference=side['check'].max())
    return w,z,counts,info


def flow(w,z):
    mask=z['flags']
    sel={case:base.positions(mask,case)[0] for case in ['main','ref24','clear6','clear10','four']}
    rows=[]
    for f in [0,1]:
        for code in ['all','S','M']:
            for tag in ['all','faint','bright']:
                ii=w.resolved.values==f
                if code!='all':
                    ii&=w.code.values==u.b.GROUPS.index(code)
                if tag!='all':
                    ii&=w.F.values>=40. if tag=='bright' else w.F.values<40.
                h=w[ii]
                if not len(h):
                    continue
                r=dict(flag=f,code=code,band=tag,n=len(h),site=h.site_on.sum(),
                    response=h.site.mean(),off=h.site_off.mean(),reject=h.reject_on.sum(),
                    clear=d.d.clear(mask[ii,0]).sum(),F=h.F.median(),A=h.A.median(),
                    D=h.D.abs().median(),compact=h.n_compact.mean(),size=h.wide.median(),
                    width=h.p_wide.median(),axis=h.p_axis.median(),snr=h.snr.median(),
                    beam=h.p_beam1.median(),flat=(h.A>=-.5).mean())
                r.update({name:ok[ii].sum() for name,ok in sel.items()})
                rows.append(r)
    return rows


def run(rebuild):
    w,z,counts,info=collect(True,rebuild)
    if rebuild:
        return
    write('selection',counts)
    write('audit',[info])
    rows=flow(w,z)
    write('flow',rows)
    print(counts,info,flush=True)
    print(pd.DataFrame(rows).query('band=="all" and code=="all"').to_string(index=False))


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in ([],['--rebuild']):
        raise ValueError('arguments')
    run('--rebuild' in sys.argv)
