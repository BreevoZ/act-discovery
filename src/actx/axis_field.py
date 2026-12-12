"""Directional part of the two-center test after also rejecting any circular midpoint profile."""
import argparse
import numpy as np
import pandas as pd
from .bridge_measure import MAPS,pairs,load
from .bridge_stats import stats,holm
from .bridge_neighbors import load_thirds,read
from .bridge_mock import plane_nodes,flat,tube,blob,contrast,SIGMA,FACTORS,ORDERS
from .surroundings import wh_table
from .third_field import field,reduce,selections
from .fetch import ROOT,DERIVED


def simulations():
    x,y,a=plane_nodes(110,320)
    rows=[]
    for fac in FACTORS:
        for p in ORDERS:
            k=flat(x,y,1/fac,p,axis=True)
            norm=(a*k.clip(0)).sum()
            for sep in [8.,12.,16.,24.,40.]:
                s=2*SIGMA/sep
                u,v=x*fac,y*fac
                row=dict(order=p,factor=fac,sep=sep,norm=norm,peak=k.max(),
                         white=np.sqrt((a*k*k).sum())/(norm*fac))
                for width in [.1,.2,.3,.4,.6]:
                    row['tube_'+str(width)]=contrast(k,a,tube(u,v,width,s))
                    row['blob_'+str(width)]=contrast(k,a,blob(u,v,width,s))
                    row['elongated_'+str(width)]=contrast(k,a,blob(u-1.,v,width,s,.2))
                    row['axial_shift_'+str(width)]=contrast(k,a,blob(u-.95,v,width,s))
                    assert abs(row['blob_'+str(width)])<1.e-10
                rows.append(row)
    pd.DataFrame(rows).to_csv(ROOT/'results/axis_transfer.csv',index=False,float_format='%.10g')


def count_field(p):
    w=wh_table()
    i,j,xy=load_thirds(p,w,'spec')
    sel=selections(p,w,i,j)
    use=sel['associated']
    u=i[use]
    v,y=field(p,w,u,j[use],axis=True)
    spec=sel['associated_spec'][use]
    X=reduce(u,v,spec,len(p))
    O=reduce(u,v,spec*y,len(p))
    all_near=reduce(u,v,np.ones(len(u)),len(p))
    np.savez(DERIVED/'axis_counts.npz',ida=p.ida.values,idb=p.idb.values,X=X,O=O,all_near=all_near)
    return X,O,all_near


def main(quick=False):
    p=pairs()
    tags=read(p)
    X,O,A=count_field(p)
    Y=load(p,'cib4',label='spec_axis')
    rows=[]
    def add(v,tracer,variant,full=False,**kwargs):
        df,s=stats(p,v,variant,full=full,**kwargs)
        rows.append(df.assign(tracer=tracer))
    for tracer,v,o in [('counts',X,O),('pressure',Y[:,:,0],Y[:,:,1])]:
        add(v,tracer,'primary',True)
        add(o,tracer,'odd')
        for nm,kw in [('equal',dict(equal=True)),('narrow',dict(upper=750.)),
                      ('velocity_1500_3000',dict(lower=1500.,upper=3000.)),
                      ('disjoint',dict(sel=tags.disjoint)),('no_ACT',dict(sel=tags.act_mid>=.25)),
                      ('block12',dict(width=12.)),('low_z',dict(sel=p.z<.35)),('high_z',dict(sel=p.z>=.35)),
                      ('dense',dict(method='dense')),('eta1_2',dict(eta=(1,2))),
                      ('eta2_3',dict(eta=(2,3))),('eta3_4',dict(eta=(3,4))),
                      ('eta4_6',dict(eta=(4,6))),('eta_all',dict(eta=(1,6)))]:
            add(v,tracer,nm,**kw)
    add(A,'counts','also_photo')
    if not quick:
        for key in MAPS[1:]:
            z=load(p,key,label='spec_axis')
            add(z[:,:,0],'pressure' if key!='tsznull' else 'temperature',key)
    tab=pd.concat(rows,ignore_index=True)
    pri=(tab.variant=='primary')&(tab.order!=2)
    tab.loc[pri,'holm_4']=holm(tab.p.values[pri])
    print(tab[tab.variant=='primary'][['tracer','order','near','far','difference','se','p','holm_4','boot_left','boot_right']].round(8).to_string(index=False),flush=True)
    if not quick:
        tab.to_csv(ROOT/'results/axis_contrasts.csv',index=False,float_format='%.11g')
        simulations()


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--quick',action='store_true')
    main(ap.parse_args().quick)
