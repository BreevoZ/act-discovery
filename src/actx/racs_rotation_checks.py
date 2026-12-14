"""Z111b. Which conditional trends survive fixed-beam and catalog-closure controls?"""
import numpy as np
import pandas as pd
from scipy.linalg import qr
from . import racs_rotation as r

m=r.m
p=m.p
NAMES=['amp','margin','flux','slope','signed','absolute','noise','psf1','psf2','radius']
SPECS=['main','positive','invariant','both','both_close','closure','close','very_close',
       'regular','beam','parallel','oblique','perpendicular','quadrature','fit_ratio',
       'no1','no10','no20','field','field_psf','change','all_control','M_stable','S_stable']


def reduce_nuisance(code,x):
    z=p.centered(code,x)[0]
    h=z[:,1:]
    _,d,perm=qr(h,mode='economic',pivoting=True)
    rank=int((abs(np.diag(d))>1.e-10).sum())
    cols=np.sort(np.r_[0,1+perm[:rank]])
    reduced=z[:,cols]
    np.testing.assert_allclose(reduced@np.linalg.lstsq(reduced,z,rcond=None)[0],z,
                                rtol=1.e-9,atol=1.e-9)
    dropped=' '.join(key for j,key in enumerate(NAMES) if j not in cols)
    return x[:,cols],dropped


def variant(w,case,order):
    mask=np.ones(len(w),bool)
    if case in ['positive','both','both_close','M_stable','S_stable','all_control']:
        mask&=w.positive.values
    if case in ['invariant','both','both_close','M_stable','S_stable','all_control']:
        mask&=w.stable.values
    if case in ['close','both_close','very_close']:
        mask&=abs(w.closure.values)<(.003 if case=='very_close' else .01)
    if case in ['M_stable','S_stable']:
        mask&=w.code.values==int(case=='M_stable')
    if case in ['parallel','oblique','perpendicular']:
        u=w.mark2.values
        mask&={'parallel':u>=.5,'perpendicular':u<=-.5,'oblique':abs(u)<.5}[case]
    if case in ['no1','no10','no20']:
        mask[order[:int(case[2:])]]=False
    v=w[mask]
    if case=='quadrature':
        v=v.assign(margin=v.quad)
    if case=='fit_ratio':
        v=v.assign(margin=v.margin-v.closure)
    k,x=m.design(v,'main')
    missing=''
    if case in ['field','field_psf']:
        labels=[k,v.p_field]
        if case=='field_psf':
            labels.extend([v.p_beam1,v.p_beam2,v.psf_pa])
        k=np.unique(np.column_stack(labels),axis=0,return_inverse=True)[1]
        x,missing=reduce_nuisance(k,x)
    if case in ['closure','all_control']:
        x=np.c_[x,v.closure,abs(v.closure)]
    if case in ['regular','all_control']:
        x=np.c_[x,v.trace2,v.trace2**2,v.margin**2]
    if case in ['beam','all_control']:
        x=np.c_[x,v.mark2,v.mark2**2,abs(v.beam),v['shift']]
    if case in ['change','all_control']:
        x=np.c_[x,v.D**2,abs(v.D)*v.Am,v.D*v.Am,v.sep,v.mid_sep]
    return mask,v,k,x,missing


def estimate(w,y,case,order,meta):
    mask,v,k,x,missing=variant(w,case,order)
    value=y[mask]
    status=dict(**meta,case=case,n=len(v),events=int(value[:,1].sum()/100.),
                dropped=missing or 'none')
    try:
        fit=p.fit(k,x,value)
        trials=[]
        for _,_,_,region in m.b.r.blocks(v):
            ids,n,z,se,low,high,cond=fit.blocks(region)
            trials.append([low[0],high[0],z[:,0].min(),z[:,0].max(),se[0],cond.max()])
    except p.Unsupported as exc:
        return dict(**status,status=str(exc))
    h=np.array(trials)
    return dict(**status,status='ok',used=fit.diag['used'],effective=fit.diag['effective'],
            max_fraction=fit.diag['maximum'],condition=h[:,5].max(),
            value=fit.value[0],on=fit.value[1],off=fit.value[2],low=h[:,0].min(),high=h[:,1].max(),
            min_delete=h[:,2].min(),max_delete=h[:,3].max(),max_error=h[:,4].max())


def direct(code,x,y):
    tab=pd.DataFrame(np.c_[x,y])
    z=(tab-tab.groupby(code).transform('mean')).values
    controls=z[:,:x.shape[1]]
    values=z[:,x.shape[1]:]
    return np.linalg.lstsq(controls,values,rcond=None)[0][0]


def validate(meta,v,y,reference):
    k,x=m.design(v,'main')
    fit=p.fit(k,x,y)
    np.testing.assert_allclose(fit.value,direct(k,x,y),atol=1.e-9,rtol=0.)
    expected=reference[(reference.area==meta['area'])&(reference.band==meta['band'])&
                (reference.flag==1)&(reference['case']=='main')&(reference.term=='excess')]
    np.testing.assert_allclose(fit.value[0],expected.value.item(),atol=1.e-9,rtol=0.)
    worst=0.
    for _,_,_,labels in m.b.r.blocks(v):
        ids,n,z,*_=fit.blocks(labels)
        j=n.argmax()
        g=labels!=ids[j]
        err=abs(z[j]-direct(k[g],x[g],y[g])).max()
        if err>1.e-8:
            raise ArithmeticError('independent recentering')
        worst=max(worst,err)
    return np.argsort(-abs(fit.weight),kind='stable'),worst


def run():
    w=r.calculate(m.collect())
    base=pd.read_csv(m.ROOT/'results/racs_anisotropy_main.csv')
    rows=[]
    for area in ['act','spt','at20']:
        ok,y=m.footprint(w,area)
        for band in m.b.BANDS:
            meta=dict(area=area,band=band)
            g=ok&m.choose(w,band,1,'main')
            v=w[g]
            order,err=validate(meta,v,y[g],base)
            for case in SPECS if area=='act' else ['main','positive','invariant','both','closure','all_control']:
                row=estimate(v,y[g],case,order,meta)
                row.update(direct_error=err)
                rows.append(row)
    t=pd.DataFrame(rows)
    m.write('geometry',t)
    print(t[(t.area=='act')&t.case.isin(['main','both','closure','no20','field_psf','all_control'])][[
        'band','case','n','used','status','dropped','value','low','high']].round(4).to_string(index=False))
    print('unsupported',t[t.status!='ok'][['case','band','status']].to_dict('records'))


if __name__=='__main__':
    run()
