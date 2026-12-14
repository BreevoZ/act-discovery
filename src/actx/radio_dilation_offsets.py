"""Z73a. Paired nearby source-mask controls for all footprint-eligible centers."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_dilation_data as d,radio_scatter as s

r,m,q=d.r,d.m,s.q
LAYERS=[f'{mask}{j}' for j in range(3) for mask in ['S','I','both']]


def flags(z):
    out=[]
    for j in range(3):
        out.extend([z&(4<<j)>0,z&(32<<j)>0,d.b.clear(z,j)])
    return np.stack(out,axis=-1).astype(float)


def offsets(v,j,minimum=2):
    """Controls are eligible by geography and footprint only."""
    z=v['flags'][:,j]
    ok=(z&2)>0
    n=ok.sum(axis=1)
    ref=(flags(z)*ok[...,None]).sum(axis=1)/np.maximum(n,1.)[:,None]
    return n>=minimum,ref


def sample(area,j=0,stable=False):
    t=m.collect(area)
    v=d.collect(area)
    a=r.collect(t,d.b.collect(area),'stable' if stable else 'main',j)
    use=a.support()
    cell=a.cells[use]
    x=np.log(r.amplitude(a.sky[use],'T'))/r.SCALE
    ok=np.isin(v['cells'][j],cell)
    if stable:
        ok&=v['stable']==1
    ii=np.searchsorted(cell,v['cells'][j,ok])
    rec={k:w[ok] for k,w in v.items() if k in ['flux','flags','center','stable']}
    np.testing.assert_equal(cell[ii],v['cells'][j,ok])
    for cut in (r.BRIGHT,r.REF):
        h=(rec['flux']>=cut[0])&(rec['flux']<cut[1])
        expected=a.values(True,cut)[use]
        count=q.grouped(np.column_stack([np.ones(h.sum()),flags(rec['center'][h])]),ii[h],len(cell))
        np.testing.assert_equal(count,expected[:,[0]+[m.COUNT.index(k) for k in LAYERS]])
    return cell,x,ii,rec


def means(eligible,field,ii,n,flux,limits):
    ok=eligible&(flux>=limits[0])&(flux<limits[1])
    count=np.bincount(ii[ok],minlength=n)
    u=q.grouped(field[ok],ii[ok],n)
    return count,u/np.maximum(count,1.)[:,None]


def rows(sample,j,minimum=2):
    cell,x,ii,v=sample
    eligible,ref=offsets(v,j,minimum)
    center=flags(v['center'])
    field=np.concatenate([center,ref,center-ref],axis=1)
    n,f=means(eligible,field,ii,len(cell),v['flux'],r.BRIGHT)
    k,g=means(eligible,field,ii,len(cell),v['flux'],r.REF)
    good=(n>0)&(k>0)
    weight=(n[good]*k[good])/(n[good]+k[good])
    y=np.concatenate([f-g,f,g],axis=1)
    names=[(group,name,kind) for group in ['gap','bright','ref']
            for name in ['on','off','difference'] for kind in LAYERS]
    return s.Rows(cell[good],x[good],y[good],names,weight,cell[good]//1000,(n+k)[good]),n[good],k[good]


def record(area,tag,radius,values,out):
    table,n,k=values
    avg=table.w@table.y/table.w.sum()
    for scale in s.GRID if tag=='main' else s.GRID[:1]:
        fit=s.regression(table,scale)
        base=dict(area=area,case=tag,radius=radius,width=scale[0],offset=scale[1],
                blocks=len(fit.keys),bright=n.sum(),ref=k.sum(),max_share=fit.leverage.max())
        for i,(group,part,layer) in enumerate(table.names):
            if part=='difference':
                a=table.names.index((group,'on',layer))
                b=table.names.index((group,'off',layer))
                np.testing.assert_allclose(fit.loo[:,i],fit.loo[:,a]-fit.loo[:,b],atol=1.e-10)
            primary=tag=='main' and group=='gap' and layer=='S0'
            if scale!=(6,0) and not primary:
                continue
            if tag!='main' and layer!='S0':
                continue
            row=dict(**base,group=group,part=part,layer=layer,average=avg[i],
                     value=fit.value[i],se=fit.se[i],min_delete=fit.loo[:,i].min(),
                     max_delete=fit.loo[:,i].max())
            if primary:
                width=t.isf(.05/8.,len(fit.keys)-1)*fit.se[i]
                out['offset_grid'].append(dict(**row,low=fit.value[i]-width,high=fit.value[i]+width))
            if scale==(6,0):
                out['offset'].append(row)


def run():
    out={k:[] for k in ['offset','offset_grid','offset_test']}
    for area in m.u.AREAS:
        v=sample(area)
        for name,h in [('main',v),('four',v),('stable',sample(area,stable=True)),('shift',sample(area,1))]:
            for j,radius in enumerate(d.DISTANCES):
                record(area,name,radius,rows(h,j,4 if name=='four' else 2),out)
    frame=pd.DataFrame(out['offset_grid'])
    for (area,radius,part),group in frame.groupby(['area','radius','part']):
        row=group[group.width==6].iloc[0]
        out['offset_test'].append(dict(area=area,radius=radius,part=part,n=row.bright+row.ref,
             value=row.value,se=row.se,max_se=group.se.max(),low=group.low.min(),high=group.high.max(),
             min_delete=group.min_delete.min(),max_delete=group.max_delete.max()))
    print(pd.DataFrame(out['offset_test']).to_string(index=False),flush=True)
    for k,v in out.items():
        d.write(k,v)


if __name__=='__main__':
    run()
