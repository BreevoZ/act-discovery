"""V2. Robustness of reciprocal pair rankings to overlap, diagnostics and nuisance choices."""
import numpy as np
import pandas as pd
from .balance import build
from .balance_analysis import evaluate,ORDER,OUT,residual_distribution,COHORTS
from .matched_maps import load
from .matched_analysis import frame,basic
from .matched_literal import direct_pairs
from .aperture_pairs import E

FIELDS=['logM','bcg','logR','S','zW1','zmag','w1mag','z','richness','cib4_core','y4_core',
        'cib_core','cib2_core','cib4_mid','cib4_outer','tsznull_core','baseline_main',
        'baseline_long_beam','curl_long_beam','diff_f150_f090_long_beam','polonly_long_beam',
        'tonly_long_beam','cib4_long_beam','cib4_small_beam','baseline_small_beam','triple_long_beam',
        'triple_small_beam','delta_y4_core']


def record(name,a,y,group,style,positions=None,extra=None,gap=None):
    f=[]
    weights=[]
    fields=[]
    for rank in ORDER:
        control='logM' if rank=='bcg' else 'bcg'
        r=a[control].values
        good=(None if gap is None else (lambda i,j: abs(r[i]-r[j])<=gap+1.e-10))
        d=build(a,rank,style=style,extra=extra,positions=None if positions is None else positions[rank],
                restriction=good)
        meta=dict(cohort=name,variant=group,ordering=rank)
        weights.append(dict(**meta,**d.meta,**residual_distribution(a,rank,d)))
        fit=d.evaluate(y)
        f.append(fit)
        fields.extend(dict(**meta,field=k,estimate=v,se=w) for k,v,w in zip(y.columns,fit.mean,fit.se))
        del d
    point,c=evaluate(f)
    return weights,fields,dict(cohort=name,variant=group,**point)


def main():
    checks=[]
    effects=[]
    hist=[]
    for name in COHORTS:
        t,g=load(name)
        k=basic(t)
        b=frame(t,g)[FIELDS]
        x=t[k].reset_index(drop=True)
        y=b[k].reset_index(drop=True)
        positions={rank:direct_pairs(x.assign(mass=x[rank].values)) for rank in ORDER}
        def add(*args,**kw):
            w,f,row=record(name,*args,**kw)
            checks.append(row)
            effects.extend(f)
            hist.extend(w)
            print(name,row['variant'],round(row['rank'],3),round(row['y_B'],5),round(row['k_M'],7),flush=True)
        for style in ['raw','z','linear','fine','spline']:
            add(x,y,style,style,positions)
        for width in [.1,.05,.02,0.]:
            # Pairings with a strict inequality in the target variable, exact ties in the control at 0.
            add(x,y,'gap'+str(width),'linear' if width>0. else 'z',positions,gap=width)
        add(x,y,'color','spline',positions,extra=['zW1'])
        add(x,y,'radius','spline',positions,extra=['logR'])
        if name=='main':
            add(x,y,'central_z','spline',positions,extra=['zmag'])
            add(x,y,'central_W1','spline',positions,extra=['w1mag'])
        del positions
        mid=1. if t.mass.max()>1. else .7
        cuts=[('clean',t.inpaint&t.sources),('strict',g['mask_60']>.99),
              ('N6_7',t.Ngal<=7),('N8plus',t.Ngal>=8),
              ('smaller_M',t.mass<mid),('larger_M',t.mass>=mid),
              ('first',t.z<=t.z.median()),('second',t.z>t.z.median()),
              ('i',t.source==1),('no_i',t.source==2),
              ('r80',t.r500.values*E(t.z.values)**(2./3.)<=.8),('CIB_k',g['cibdeproj_mask']>.99)]
        for tag,cut in cuts:
            keep=k&np.asarray(cut)
            if keep.sum()<5000:
                continue
            h=t[keep].reset_index(drop=True)
            u=b[keep].reset_index(drop=True)
            if tag=='CIB_k':
                u['cibdeproj_long']=g['cibdeproj_long_beam'][keep]
                u['delta_cibdeproj']=u['cibdeproj_long']-u['baseline_long_beam']
            try:
                add(h,u,tag,'spline')
            except (ValueError,np.linalg.LinAlgError) as exc:
                if isinstance(exc,ValueError) and not any(text in str(exc) for text in
                            ['tolerance','conditioned','solution','Tilt','constraints','Singular moment','support']):
                    raise
                checks.append(dict(cohort=name,variant=tag,error=str(exc)))
                print('unsupported',name,tag,exc,flush=True)
    for file,rows in [('checks',checks),('controls',effects),('overlap',hist)]:
        pd.DataFrame(rows).to_csv(OUT/('balance_'+file+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':
    main()

