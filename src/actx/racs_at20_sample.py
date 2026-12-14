"""Z104. Join the radio-only low1 sample to the AT20G main sky positions."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import racs_mid_sample as d,at20_inputs as a
from .compact import ROOT,write_csv

u=d.u
SHIFTS=(-2.,-1.,-.5,-.25,.25,.5,1.,2.)
CLASS=['compact','diffuse','unknown','absent']


def write(key,rows):
    write_csv(ROOT/'results'/('racs_at20_'+key+'.csv'),pd.DataFrame(rows))


def events(hit,measured,compact,z):
    """One class per anchor. No inference on unobserved structure at nonmatches."""
    if np.any(compact&~measured) or not np.isin(z,[0,1]).all():
        raise ValueError('class labels')
    present=hit&compact
    missing=hit&~measured
    return dict(at20=hit,compact=present,diffuse=hit&measured&~compact,
                unknown=missing,absent=~hit,
                lower=present|(missing&(z==0)),upper=present|(missing&(z==1)))


def attach(w,z):
    ref=u.b.r.reference()
    v=dict(ra=z.ra.values,dec=z.dec.values,id=np.arange(len(z)))
    cat=cKDTree(u.o.rb.xyz(v['ra'],v['dec'])),v
    ix=w.ref.values
    pair=u.b.r.join(ix,ref,cat)
    u.b.r.direct(pair,ref[1],cat[1])
    u.b.d.check(ix,ref[1],pair['row'],v,pair['sep'])
    np.testing.assert_array_equal(pair['ref_id'],w.r1)
    nearest=z.iloc[pair['row']].reset_index(drop=True)
    sep=pair['sep']
    back=pair['back']
    w['at_sep']=sep
    w['at_back']=back
    w['at_near']=pair['p_near']
    w['at_row']=pair['row']
    pos=u.o.rb.xyz(w.ra.values,w.dec.values)
    second=u.b.d.arcsec(cat[0].query(pos,k=2,workers=3)[0][:,1])
    w['at_second']=second
    samples=[]
    fields={}
    hit=back&(sep<=10.)
    if not nearest.name[hit].is_unique or not w.r1.is_unique:
        raise ValueError('ambiguous ID')
    for j,shift in enumerate([0.,*SHIFTS]):
        if not shift:
            i,r,g=pair['row'],sep,back
        else:
            i,r,g,_=u.b.d.match(ix,ref,cat,shift)
            fields[f'shift{j}']=g&(r<=10.)
        for radius in [5.,10.,20.]:
            accepted=g&(r<=radius)
            if not shift:
                fields['radius'+str(int(radius))]=accepted
                fields['high'+str(int(radius))]=accepted&nearest.compact.values
                fields['nocrowd'+str(int(radius))]=accepted&(second>radius)
            for flag in [0,1]:
                for band,b in [('flat',w.Am>=-.5),('steep',w.Am<-.5)]:
                    sel=b.values&(w.resolved.values==flag)
                    h=sel&accepted
                    row=dict(shift=shift,radius=radius,flag=flag,band=band,total=sel.sum(),
                             close=(sel&(r<=radius)).sum(),accepted=h.sum(),
                             compact=z.compact.values[i[h]].sum())
                    if not shift:
                        row.update(multiple=(sel&(second<=radius)).sum(),
                                   disagreement=(nearest.coordinate_conflict&h).sum(),
                                   flux_blank=(nearest.main_flux_blank&h).sum(),
                                   median=np.median(sep[h]) if h.any() else np.nan)
                    samples.append(row)
    fields['shift_average']=np.mean([fields['shift'+str(j+1)] for j in range(len(SHIFTS))],axis=0)
    fields.update(events(hit,nearest.nvis.values>0,nearest.compact.values,w.resolved.values))
    for key in ['minimum','any_compact','fraction']:
        fields[key]=np.where(hit,nearest[key].fillna(0.).values,0.)
    for key,ok in [('quality',nearest.quality_flag=='g'),
                  ('clean',~(nearest.main_flux_blank|nearest.coordinate_conflict)),
                  ('no_negative',~(nearest.vis_1<0.)),('no_e',~nearest.source_flags.str.contains('e',na=False)),
                  ('f50',nearest.flux_20_ghz>=50.),('f100',nearest.flux_20_ghz>=100.),
                  ('upper_flat',nearest.alpha_8p6_20_ghz>=-.5),
                  ('upper_steep',nearest.alpha_8p6_20_ghz<-.5),
                  ('upper_absent',nearest.alpha_8p6_20_ghz.isna())]:
        fields[key]=hit&ok.values
        fields[key+'_compact']=fields[key]&nearest.compact.values
    for key in ['name','nvis','vmean','vis_1','vis_error','flux_20_ghz','alpha_8p6_20_ghz',
                'alpha_4p8_8p6_ghz','alpha_4p8_20_ghz','flux_4p8_ghz','flux_8p6_ghz',
                'quality_flag','source_flags','source_flags_2','main_flux_blank','coordinate_conflict']:
        w['at_'+key]=nearest[key].where(hit)
    w=w.assign(**fields)
    np.testing.assert_array_equal(w[CLASS].sum(axis=1),np.ones(len(w)))
    np.testing.assert_array_equal(w.upper_flat.astype(int)+w.upper_steep+w.upper_absent,w.at20)
    np.testing.assert_array_equal(w.at20,w.radius10)
    np.testing.assert_array_equal(w.compact,w.high10)
    return w,samples


def collect():
    raw,_=d.collect()
    w=raw[d.eligible(raw)].copy().reset_index(drop=True)
    if not w.F.between(20.,300.,inclusive='left').all():
        raise ValueError('flux support')
    return attach(w,a.collect())


def flow(w):
    rows=[]
    for area in ['radio',*d.AREAS]:
        v=w if area=='radio' else d.area_table(w,area)
        for flag in [0,1]:
            for band,k in [('flat',v.Am>=-.5),('steep',v.Am<-.5)]:
                m=k&(v.resolved==flag)
                for key in ['at20',*CLASS]:
                    q=v[m&v[key]]
                    slope=q.at_alpha_8p6_20_ghz.dropna()
                    row=dict(area=area,flag=flag,band=band,group=key,n=m.sum(),size=len(q),
                          upper=len(slope),upper_flat=(slope>=-.5).sum(),
                          slope=slope.median() if len(slope) else np.nan,
                          flux=q.at_flux_20_ghz.median() if key!='absent' and len(q) else np.nan,
                          f50=q.f50.sum(),f100=q.f100.sum(),minimum=q.minimum.sum())
                    if area!='radio':
                        row.update(events=v.site_on[m].sum(),hits=q.site_on.sum(),offset=q.site_off.sum())
                    rows.append(row)
    return rows


def run():
    w,samples=collect()
    table=flow(w)
    write('match',samples)
    write('flow',table)
    names=['r1','r2','mid_id','at_name','at_sep','at_second','resolved','F','Am','at_nvis',
           'at_vmean','compact','minimum','at_flux_20_ghz','at_coordinate_conflict','at_main_flux_blank']
    write('identity',w.loc[w.at20,names])
    print('anchors',len(w),'matches',w.at20.sum(),'ambiguous',(w.at_second<=10.).sum(),
          'shift avg',w.shift_average.sum(),flush=True)
    print(pd.DataFrame(table).query("area=='radio' and group!='absent'").to_string(index=False))


if __name__=='__main__':
    run()
