"""Z101. Common-beam radio matches, with ACT and SPT selection kept separate."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import racs_increment_sample as b,racs_mid as mid,racs_resolution_cells as cells
from .compact import ROOT,write_csv

u,s=b.u,b.s
RATIO=np.log(1367.5/887.5)
AREAS=['south','spt','north']


def write(key,rows):
    write_csv(ROOT/'results'/('racs_mid_'+key+'.csv'),pd.DataFrame(rows))


def population(v):
    ids=[]
    changes=[]
    codes=[]
    for mode in ['main','resolved']:
        for code,name in enumerate(u.b.GROUPS):
            i,local,_,_=u.b.calibrated(v,name,mode)
            keep=(v['avg'][i]>=20.)&(v['avg'][i]<300.)&np.isfinite(local[:,0])
            ids.append(i[keep])
            changes.append(v['lr'][i[keep]]-local[keep,0])
            codes.append(np.full(keep.sum(),code))
    idx=np.concatenate(ids)
    ra,dec=u.a.positions(v,idx)
    r=u.Radio(idx,np.concatenate(codes),ra,dec,v['avg'][idx],np.concatenate(changes),None)
    w=b.earlier(b.radio(v,r))
    w['resolved']=v['p_flag'][idx].astype(int)
    p=u.radio(v)
    un=w.resolved==0
    np.testing.assert_array_equal(w['index'][un],p.index)
    np.testing.assert_array_equal(w.D[un],p.delta)
    return r,w


def attach(w):
    """The trees for both directions retain the complete flux-limited projections."""
    z=mid.collect()
    if z.isna().any().any() or (z.peak_flux<=0.).any():
        raise ValueError('bad input')
    v=dict(ra=z.ra.values,dec=z.dec_corr.values,id=z.id.values,
           flux=z.total_flux.values,peak=z.peak_flux.values,flag=z.flag.values,code=z.s_code.values)
    tree=cKDTree(u.o.rb.xyz(v['ra'],v['dec']))
    ref=u.b.r.reference()
    index=w.ref.values
    pair=u.b.r.join(index,ref,(tree,v))
    u.b.r.direct(pair,ref[1],v)
    np.testing.assert_array_equal(w.r1,pair['ref_id'])
    np.testing.assert_allclose(pair['near'],w.near,rtol=1.e-9)
    for name in ['id','flux','peak','flag','code','near']:
        w['mid_'+name]=pair['p_'+name]
    w['mid_back']=pair['back']
    w['mid_sep']=pair['sep']
    w['mid_wide']=w.mid_flux/w.mid_peak
    w['Am']=np.log(w.mid_flux/w.F)/RATIO
    w['Am1']=np.log(w.mid_flux/w.flux)/RATIO
    w['Am2']=np.log(w.mid_flux/w.p_flux)/RATIO
    np.testing.assert_allclose(w.Am,.5*(w.Am1+w.Am2),atol=1.e-11)
    if not w.mid_id[w.mid_back].is_unique:
        raise ValueError('mid ID reused')
    positions=abs(u.o.geo.vector(w.ra.values,w.dec.values,v['ra'][pair['row']],v['dec'][pair['row']]))*60.
    np.testing.assert_allclose(positions,w.mid_sep,rtol=1.e-10,atol=1.e-7)
    audit=dict(n=len(w),back=w.mid_back.sum(),tight=(w.mid_sep<=10.).sum(),
               max_arcsec=abs(positions-w.mid_sep.values).max(),matched=eligible(w).sum())
    for j,shift in enumerate([-1.,-.5,.5,1.]):
        i,sep,mutual,near=u.b.d.match(index,ref,(tree,v),shift)
        audit['shift'+str(j)]=(mutual&(sep<=10.)&(near>90.)&(v['flag'][i]!=2)).sum()
    return audit


def eligible(w,case='main'):
    radius=5. if case=='tight' else 10.
    neighbor={'far':180.,'near':60.,'no_gap':0.}.get(case,90.)
    ok=w.mid_back&(w.mid_sep<=radius)&(w.mid_near>neighbor)&(w.mid_flag!=2)
    if case=='mid_compact':
        ok&=w.mid_flag==0
    return ok.values


def instruments(v,z,r,w):
    lat=u.o.SkyCoord(r.ra,r.dec,unit='deg').galactic.b.deg
    dist=u.distances(u.cat.read(),r)
    main,pos,good=u.support(r,lat,'main','main')
    faint,q,aux=u.support(r,lat,'faint','main')
    np.testing.assert_array_equal(q,pos)
    np.testing.assert_array_equal(aux,good)
    y=u.labels(dist,pos,good)
    w['spt']=main|faint
    for name in ['sync','sync_on','sync_off','sync20','sync60','dust','pure','high','all','numeric']:
        w['spt_'+name]=y[name]
    w['spt_id']=np.where(w.spt_sync_on>0.,dist['row'][:,0],-1)
    if not w.spt_id[w.spt&(w.spt_id>=0)].is_unique:
        raise ValueError('multiple radio matches per SPT object')
    scene=s.scene(v,z)
    loc=scene['idx'][r.index]
    if np.any(loc<0):
        raise ValueError('outside ACT archive')
    act,result=s.labels(scene,loc,'main')
    w['south']=act&(w.dec< -40.)
    w['north']=act&(w.dec>=-40.)
    for name in ['site','site_on','site_off','reject','remaining','inpaint']:
        w['act_'+name]=result[name]
    for name in ['match20','match60']:
        good,result=s.labels(scene,loc,name)
        np.testing.assert_array_equal(good,act)
        w['act_'+name]=result['site']
    for area,n,events in [('south',5489,612),('north',4601,414),('spt',4499,359)]:
        mask=w[area]&(w.resolved==0)
        term='spt_sync_on' if area=='spt' else 'act_site_on'
        if mask.sum()!=n or w.loc[mask,term].sum()!=events:
            raise ValueError('Z87 mismatch')
    for flag,n,hits in [(0,4490,404),(1,4880,526)]:
        mask=w.north&(w.resolved==flag)&w.n10
        if mask.sum()!=n or w.act_site_on[mask].sum()!=hits:
            raise ValueError('Z98 mismatch')
    return dict(spt_checks=dist['audit'][0],spt_distance=dist['audit'][1])


def collect():
    v,z=u.a.collect()
    r,w=population(v)
    audit=attach(w)
    audit.update(instruments(v,z,r,w))
    return w,audit


def area_table(w,area):
    a=w.loc[w[area]].copy()
    names=['sync','sync_on','sync_off','sync20','sync60'] if area=='spt' else [
                'site','site_on','site_off','match20','match60']
    prefix='spt_' if area=='spt' else 'act_'
    target=['site','site_on','site_off','match20','match60']
    for name,src in zip(target,names,strict=True):
        a[name]=a[prefix+src]
    np.testing.assert_allclose(a.site,a.site_on-a.site_off)
    return a


def flow(w):
    results=[]
    for area in AREAS:
        a=area_table(w,area)
        for flag in [0,1]:
            for tag in ['all','bright','faint']:
                sky=(a.resolved==flag).to_numpy(copy=True)
                if tag!='all':
                    sky&=(a.F.values>=40.) if tag=='bright' else (a.F.values<40.)
                for found in [1,0]:
                    h=a[sky&(eligible(a)==found)]
                    reasons=[h.mid_sep>10.,~h.mid_back,h.mid_near<=90.,h.mid_flag==2]
                    bad=np.logical_or.reduce(reasons)
                    if (found and bad.any()) or (not found and not bad.all()):
                        raise ValueError('matching logic')
                    row=dict(area=area,flag=flag,tag=tag,found=found,total=sky.sum(),n=len(h),
                        hits=h.site_on.sum(),off=h.site_off.sum(),rate=h.site.mean(),
                        large=reasons[0].sum(),reverse=reasons[1].sum(),
                        neighbor=reasons[2].sum(),spurious=reasons[3].sum(),F=h.F.median())
                    if found:
                        row.update(Am=h.Am.median(),flat=(h.Am>=-.5).sum(),
                           sep=h.mid_sep.median(),flag1=(h.mid_flag==1).sum())
                    results.append(row)
    return results


def run():
    w,audit=collect()
    counts=flow(w)
    write('audit',[audit])
    write('flow',counts)
    print(audit,flush=True)
    print(pd.DataFrame(counts).query("tag=='all'").to_string(index=False))


if __name__=='__main__':
    run()
