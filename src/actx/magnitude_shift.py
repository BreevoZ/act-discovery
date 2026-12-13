"""Z18b. Negative controls and paired central excess on rematched displaced samples."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import magnitude_shift_data as ms
from .cmass_moments import GEO,merge_blocks
from .shift_stream import score,max_test
from .inference import holm,group_sum
from .compact import write_csv

OUT=ms.v.d.OUT
DRAWS=65535
SEED=738457


def statistics(data):
    lines=[]
    geo=[]
    index=[]
    standardized=[]
    block=data['block']
    for m,mask in enumerate(ms.MASKS):
        for j,label in enumerate(ms.LABELS):
            den=data['den'][:,m,j]
            count=data['count'][:,m,j].sum(axis=0)
            vals=data['total'][:,m,j]
            xy=vals.transpose(0,2,3,1)
            num=np.concatenate((xy,xy[...,0:1]-xy[...,1:2]),axis=-1)
            exposure,regions,y,s,se=score(den[:,None,None,None],num)
            exposure,regions=exposure.item(),regions.item()
            np.testing.assert_allclose(s.sum(axis=0),0.,atol=1.e-12)
            if not np.all(se>0.):
                raise ValueError('zero dispersion')
            for r,radius in enumerate(ms.sp.R):
                for f,field in enumerate(ms.sp.FIELDS):
                    key=dict(mask=mask,offset=label,radius=radius,field=field)
                    info=dict(**key,regions=regions,selected=count[0],matched_n=count[1],
                              used_n=count[2],exposure=exposure,eff=exposure**2/(den@den),
                              peak=den.max()/exposure)
                    for c,name in enumerate(['center','shift','excess']):
                        a,b=y[r,f,c],se[r,f,c]
                        info.update({name:a,name+'_se':b,name+'_t':a/b,
                                     name+'_p':2.*student.sf(abs(a/b),regions-1),
                                     name+'_upper':student.sf(a/b,regions-1)})
                    if label in ('near','far'):
                        for width,offset in GEO:
                            groups=merge_blocks(block,width,offset)
                            exposure_group=group_sum(den,groups)
                            pos=exposure_group>0.
                            g=group_sum(s[:,r,f],groups)[pos]
                            error=np.linalg.norm(g,axis=0)*np.sqrt(len(g)/(len(g)-1))
                            t=y[r,f]/error
                            geo.append(dict(**key,width=width,grid_offset=offset,groups=len(g),
                                            shift_t=t[1],excess_t=t[2],excess_se=error[2],
                                            excess_upper=student.sf(t[2],len(g)-1)))
                    else:
                        index.append(len(lines))
                        standardized.append(s[:,r,f,1]/se[r,f,1])
                    lines.append(info)
    table=pd.DataFrame(lines)
    z=np.column_stack(standardized)
    t=table.loc[index,'shift_t'].values
    bundle=table.offset.isin(['near','far'])
    selected=bundle&(table['mask']=='usual')&table.field.isin(['B','T'])
    if z.shape!=(len(block),512) or selected.sum()!=8 or bundle.sum()!=32:
        raise ValueError('family size')
    adjusted,quantiles=max_test(z,t,DRAWS,SEED)
    table.loc[index,'max_p']=adjusted
    table.loc[bundle,'shift_adjusted']=holm(table.loc[bundle,'shift_p'].values)
    table.loc[selected,'local_adjusted']=holm(table.loc[selected,'excess_upper'].values)
    k=np.argmax(abs(t))
    peak=table.loc[index[k]]
    meta=pd.DataFrame([dict(draws=DRAWS,tests=len(t),regions=len(z),peak_mask=peak['mask'],
                            offset=peak.offset,field=peak.field,radius=peak.radius,t_max=abs(t[k]),
                            p=adjusted[k],q50=quantiles[0],q90=quantiles[1],q95=quantiles[2],q99=quantiles[3])])
    return table,pd.DataFrame(geo),meta


def run():
    t,g,m=statistics(ms.collect())
    print(m.to_string(index=False))
    print(t.loc[t.local_adjusted.notna(),['offset','field','radius','center','shift','shift_se',
                                           'excess','excess_se','local_adjusted']].to_string(index=False))
    print('min adjusted bundle shift p',t.shift_adjusted.min())
    for name,data in [('profiles',t),('geography',g),('max',m)]:
        write_csv(OUT/f'magnitude_shift_{name}.csv',data)


if __name__=='__main__':
    run()
