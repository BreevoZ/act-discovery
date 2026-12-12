"""Four-way projected group comparisons at fixed WH24 mass and selection tests."""
from time import monotonic
import numpy as np
import pandas as pd
from .surroundings import wh_table
from .neighbor_measure import load,select
from .neighbor_stats import oriented,geography,forecast,evaluate
from .sky_gram import load as tiles
from .sky_jack import covariance
from .inference import holm
from .fetch import ROOT

PRIMARY=['cib4_p1_fraction','bcg']


def cases(a):
    return [('baseline',{}),('unique',dict(unique=True)),('fine',dict(fine=True)),
            ('radius',dict(radius=True)),('foreground',dict(use=a.dv>0)),
            ('background',dict(use=a.dv<0)),('higher',dict(use=a['first'])),
            ('lower',dict(use=~a['first'])),('small',dict(use=a.mass<1.)),('large',dict(use=a.mass>=1.)),
            ('low_z',dict(use=a.z<.4)),('high_z',dict(use=a.z>=.4)),('sep5',dict(use=a.sep>=5)),
            ('compact',dict(compact=(1.65,2.25))),('annulus',dict(compact=(2.25,3.))),
            ('inner_wide',dict(compact=(3.,4.))),('angle',dict(variable='sep',compact=(3.,7.),wide=(10.,16.))),
            ('physical',dict(mid=(0.,1500.))),('transition',dict(mid=(1500.,5000.))),
            ('edge',dict(mid=(11000.,18000.))),('beyond',dict(mid=(18000.,24000.))),
            ('farthest',dict(far=(36000.,48000.))),
            ('placebo',dict(mid=(24000.,36000.),far=(36000.,48000.)))]


def main():
    start=monotonic()
    w=wh_table()
    p=select(w)
    a=oriented(w,p)
    del w
    data=load(p)
    print('Targets',len(a),'max circular companion response',abs(data['comp']).max(),flush=True)
    pred,target=forecast(a,data)
    train=tiles()
    result=[]
    for width,offset,variants in [(6.,0.,cases(a)),(6.,3.,[('shifted',{})]),(12.,0.,[('wide_cells',{})])]:
        geo=geography(a,train,width,offset)
        for tag,opt in variants:
            summary,n,balance,vals=evaluate(tag,a,data,pred,target,geo,**opt)
            if tag=='baseline':
                pair=summary.quantity.isin(PRIMARY)
                summary.loc[pair,'holm_2']=holm(summary.p.values[pair])
                cov=covariance(np.stack(list(vals.values()),axis=1))
                c=pd.DataFrame(cov,columns=list(vals),index=list(vals))
                c.to_csv(ROOT/'results/neighbor_cov.csv',float_format='%.12g')
                print(n.round(6).to_string(index=False))
                print(balance.round(5).to_string(index=False))
                print(summary[summary.quantity.isin(['bcg','cib4_p1','cib4_p1_model',
                      'cib4_p1_fraction','cib4_p3_fraction','cib4_p1_denominator'])].round(7).to_string(index=False))
            result.append((summary,n,balance))
            for name,table in zip(['stats','size','means'],zip(*result)):
                pd.concat(table,ignore_index=True).to_csv(ROOT/f'results/neighbor_{name}.csv',
                                                         index=False,float_format='%.11g')
            short=summary[summary.quantity.isin(PRIMARY)]
            print(tag,len(n),len(a),round(monotonic()-start,1),short[['estimate','se','p']].values.round(6).tolist(),
                  flush=True)


if __name__=='__main__':
    main()
