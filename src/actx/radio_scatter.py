"""Z72. Within-row variation of ACT source cuts and surviving radio responses."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_scatter_sample as r,scatter_regression as q,radio_parent as p

m,b,rs=r.m,r.b,r.rs
GRID=p.r.GRID
PAIRED=['pair_Y_1','pair_T_1']
PRIMARY=['gap_S0',*PAIRED]
TRIALS=['main','global','longitude','equal','more','less','shift','top','stable','six','ten',
        'all4','compact','flux',*r.SOURCES[1:]]
BANDS=[('bright',r.BRIGHT),('ref',r.REF),('between',(20.,50.)),('lower',(50.,100.)),
       ('upper',(100.,200.)),('strong',(200.,500.))]


@dataclass
class Rows:
    cell: np.ndarray
    x: np.ndarray
    y: np.ndarray
    names: list
    w: np.ndarray
    strata: np.ndarray
    n: np.ndarray


def design(s,case):
    mode=case if case in r.SOURCES else 'T'
    h=s.support(min_sky={'less':25,'more':100}.get(case,50))
    x=np.log(np.maximum(r.amplitude(s.sky,mode),1.e-12))/r.SCALE
    if np.any(x[h]<-90.):
        raise ValueError('exposure')
    row=s.cells//1000
    if case=='global':
        row=np.zeros_like(row)
    if case=='longitude':
        row=row*100+(r.longitude(s.cells,s.grid)//30).astype(int)
    return h,x,row


def mask(s,case):
    h,x,row=design(s,case)
    a,d=[s.values(True,band)[h] for band in [r.BRIGHT,r.REF]]
    n=a[:,0]
    k=d[:,0]
    w=n*k/(n+k)
    if case=='equal':
        w=np.ones_like(w)
    first=a[:,1:]/n[:,None]
    base=d[:,1:]/k[:,None]
    names=[group+'_'+name for group in ['gap','bright','ref'] for name in m.COUNT[1:]]
    return Rows(s.cells[h],x[h],np.column_stack([first-base,first,base]),names,w,row[h],n+k)


def response(s,case,band):
    h,x,row=design(s,case)
    if case=='flux':
        i,j=np.nonzero(h[:,None]&r.bins(band)[None,:]&(s.post[:,:,0]>0.))
        a=s.post[i,j]
        strata=row[i]*100+j
    else:
        a=s.values(False,band)
        i=np.flatnonzero(h&(a[:,0]>0.))
        a=a[i]
        strata=row[i]
    w=a[:,0] if case!='equal' else np.ones(len(i))
    return Rows(s.cells[i],x[i],a[:,1:]/a[:,:1],r.POST[1:],w,strata,a[:,0])


def omit(rows,cell):
    ok=rows.cell!=cell
    return Rows(rows.cell[ok],rows.x[ok],rows.y[ok],rows.names,rows.w[ok],
                rows.strata[ok],rows.n[ok])


def regression(rows,scale):
    parent=rows.cell if scale==(6,0) else p.group(rows.cell,scale)
    return q.ols(rows.x,rows.y,rows.w,rows.strata,parent)


def record(area,case,band,rows,out):
    main=case=='main' and band in ['mask','bright']
    if case=='top':
        baseline=regression(rows,GRID[0])
        rows=omit(rows,baseline.keys[baseline.leverage.argmax()])
    idx=np.array([i for i,name in enumerate(rows.names) if name in PRIMARY])
    for scale in GRID if main else GRID[:1]:
        g=regression(rows,scale)
        if not np.isfinite(g.value).all():
            raise ValueError('regression')
        ok=scale==GRID[0]
        meta=dict(area=area,case=case,band=band,width=scale[0],offset=scale[1],
            blocks=len(g.keys),strata=len(g.intercepts),n=rows.n.sum(),weight=g.weight,
            center=np.exp(g.center*r.SCALE),spread=g.spread,leverage=g.leverage.max(),
            neff=1./(g.leverage@g.leverage))
        avg=rows.w@rows.y/rows.w.sum()
        for i in range(len(rows.names)) if ok else idx:
            name=rows.names[i]
            if not ok or (main and i in idx):
                tcrit=t.isf(.05/12.,len(g.keys)-1)
                lo=g.value[i]-tcrit*g.se[i]
                hi=g.value[i]+tcrit*g.se[i]
                out['grid'].append(dict(**meta,term=name,value=g.value[i],se=g.se[i],low=lo,high=hi,
                             min_delete=g.loo[:,i].min(),max_delete=g.loo[:,i].max()))
            if not ok:
                continue
            if case!='main' and name not in PRIMARY+['flux','gap_flux','gap_S1','gap_S2','off_Y_1','off_T_1']:
                continue
            out['main'].append(dict(**meta,term=name,average=avg[i],value=g.value[i],
                    se=g.se[i],min_delete=g.loo[:,i].min(),max_delete=g.loo[:,i].max()))
        if main and ok:
            order=np.argsort(rows.cell)
            np.testing.assert_equal(g.keys,rows.cell[order])
            for j,k in enumerate(order):
                for l in idx:
                    out['block'].append(dict(area=area,band=band,term=rows.names[l],
                         cell=rows.cell[k],weight=rows.w[k],n=rows.n[k],row=rows.strata[k],
                         rms=np.exp(rows.x[k]*r.SCALE),outcome=rows.y[k,l],
                         leverage=g.leverage[j],deleted=g.loo[j,l]))


def summarize(area,s,out):
    h=s.support()
    x=r.amplitude(s.sky,'T')
    cap=s.sky[h,:,1,0]
    a,d=[r.amplitude(s.sky,k)[h] for k in ['half0','half1']]
    row=s.cells[h]//1000
    u,v=np.log(a),np.log(d)
    for key in np.unique(row):
        take=row==key
        u[take]-=u[take].mean()
        v[take]-=v[take].mean()
    kwargs={}
    for label,cut in BANDS:
        for prefix,mask_flag in [('F',True),('paired',False)]:
            kwargs[prefix+'_'+label]=s.values(mask_flag,cut)[h,0].sum()
    out['flow'].append(dict(area=area,available=len(h),cells=h.sum(),sky=cap.sum(),
            rows=len(np.unique(row)),min_sky=cap.min(),median_sky=np.median(cap),
            rms10=np.quantile(x[h],.1),median=np.median(x[h]),rms90=np.quantile(x[h],.9),
            corr=np.corrcoef(a,d)[0,1],within=np.corrcoef(u,v)[0,1],
            mean_abs_log=np.mean(abs(np.log(a/d))),**kwargs))
    exposures={k:r.amplitude(s.sky,k) for k in r.SOURCES}
    for j,key in enumerate(s.cells):
        out['exposure'].append(dict(area=area,cell=key,kept=int(h[j]),
              all_positions=s.sky[j,:,0,0].sum(),far0=s.sky[j,0,1,0],far1=s.sky[j,1,1,0],
              **{k:v[j] for k,v in exposures.items()}))


def tests(out):
    f=pd.DataFrame(out['grid'])
    for (area,name),q0 in f.groupby(['area','term']):
        if len(q0)!=len(GRID) or name not in PRIMARY:
            raise ValueError('primary grid')
        z=q0[q0.width==6].iloc[0]
        out['test'].append(dict(area=area,term=name,n=z.n,blocks=z.blocks,
            minimum_blocks=q0.blocks.min(),value=z.value,se=z.se,max_se=q0.se.max(),
            low=q0.low.min(),high=q0.high.max(),min_delete=q0.min_delete.min(),
            max_delete=q0.max_delete.max(),max_leverage=q0.leverage.max()))


def run():
    out={k:[] for k in ['flow','main','grid','block','test','exposure']}
    for area in m.u.AREAS:
        stats=m.collect(area)
        data=b.collect(area)
        s=r.collect(stats,data)
        summarize(area,s,out)
        print(out['flow'][-1],flush=True)
        for case in TRIALS:
            if case in ['stable','six','ten','all4','compact']:
                current=r.collect(stats,data,case)
            elif case=='shift':
                current=r.collect(stats,data,j=1)
            else:
                current=s
            if case not in ['six','ten','compact','all4','flux']:
                record(area,case,'mask',mask(current,case),out)
            if case=='main':
                for label,band in BANDS:
                    record(area,case,label,response(s,case,band),out)
            else:
                record(area,case,'bright',response(current,case,r.BRIGHT),out)
    tests(out)
    print(pd.DataFrame(out['test']).to_string(index=False),flush=True)
    for name,rows in out.items():
        m.write(name,rows)


if __name__=='__main__':
    run()
