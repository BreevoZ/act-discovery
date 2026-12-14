"""Z74. Spectral labels, selection endpoints and paired microwave contrasts."""
from dataclasses import dataclass
import numpy as np
from . import radio_spectrum_data as d,radio_dilation_offsets as h

a,b=d.r.a,d.b
EDGES=np.array([30.,45.,70.,100.,150.,220.,300.])
FINE=np.sort(np.r_[EDGES,np.sqrt(EDGES[1:]*EDGES[:-1])])
CASES=['main','match5','match10','match20','match30','no_isolation','isolated',
       'compact','resolved','no_cluster','margin','one_error','two_errors','precise',
       'alpha_shift_low','alpha_shift_high','flux50','flux_under70','flux70',
       'tight6','tight10','four','off12','finer','local','shift','dec','smooth',
       'shape','continuous','clip']
KEYS={'mask':['S_gap'],'sky':['pair_Y_1','pair_T_1']}


@dataclass
class Rows:
    index: np.ndarray
    flat: np.ndarray
    strata: np.ndarray
    ra: np.ndarray
    x: np.ndarray
    y: np.ndarray
    names: list


def region(ra,width=18,delta=0):
    if width<=0 or 360%width or np.any((ra<0.)|(ra>360.)):
        raise ValueError('RA geometry')
    return np.floor(((ra-delta)%360.)/width).astype(int)


def binning(ra,dec,f,case):
    edges=FINE if case=='finer' else EDGES
    cut=np.searchsorted(edges,f,side='right')-1
    if np.any((cut<0)|(cut>=len(edges)-1)):
        raise ValueError('flux range')
    j=region(ra,9 if case=='local' else 18,9 if case=='shift' else 0)
    code=j*len(edges)+cut
    if case=='dec':
        code=code*100+np.floor(dec+90.).astype(int)
    return code


def labels(z,case):
    if case not in CASES:
        raise ValueError('analysis')
    radius=float(case[5:]) if case.startswith('match') else 15.
    dist={'no_isolation':-1.,'isolated':180.}.get(case,90.)
    i=np.flatnonzero(d.select(z,radius,dist))
    a,e=d.slope(z,i)
    if not (np.isfinite(e)&(e>0.)).all():
        raise ValueError('invalid flux error')
    f=z['n_flux'][i]
    small=(z['n_compact'][i]>0.)&(z['s_compact'][i]>0.)
    mask={'compact':small,'resolved':~small,'no_cluster':z['cluster'][i]>10.,
          'margin':abs(a+.5)>.15,'one_error':abs(a+.5)>e,'two_errors':abs(a+.5)>2.*e,
          'precise':e<=.10,'flux50':f>=50.,'flux_under70':f<70.,'flux70':f>=70.}
    return i[mask.get(case,np.ones(len(i),bool))]


def mask(z,i,cut,case):
    j=int(case!='off12')
    good,off=h.offsets({'flags':z['flags'][i]},j,4 if case=='four' else 2)
    on=h.flags(z['center'][i[good]])
    y={}
    for layer in ['S','I','both']:
        k=h.LAYERS.index(layer+str(cut))
        y[layer+'_on']=on[:,k]
        y[layer+'_off']=off[good,k]
        y[layer+'_gap']=on[:,k]-off[good,k]
    return i[good],y


def sky(z,raw,i,cut,case):
    i=i[z['pos'][i]>=0]
    pos=z['pos'][i]
    keep,valid=a.selection({'channel':raw['channel'][pos]},cut,4 if case=='four' else 2)
    values=a.matched(raw['field'][pos[keep]],valid[keep])
    if case=='clip':
        # Cap individual differences only, with the same caps in both strips.
        cap=np.array([5.,30.,5.,5.])[None,:,None]
        values[:,2]=np.clip(values[:,2],-cap,cap)
    data={f'{slot}_{key}_{j}':values[:,s,m,j]
          for s,slot in enumerate(d.r.SLOTS) for m,key in enumerate(d.r.MAPS) for j in range(3)}
    return i[keep],data


def rows(z,raw,case,task):
    i=labels(z,case)
    cut={'tight6':1,'tight10':2}.get(case,0)
    if task=='mask':
        i,y=mask(z,i,cut,case)
    elif task=='sky':
        i,y=sky(z,raw,i,cut,case)
    else:
        raise ValueError('response')
    ra,dec=z['ra'][i],z['dec'][i]
    f=z['n_flux'][i]
    slope,err=d.slope(z,i)
    boundary={'alpha_shift_low':-.6,'alpha_shift_high':-.4}.get(case,-.5)
    flat=slope>=boundary
    strata=binning(ra,dec,f,case)
    y.update(lnF=np.log(f/50.),F=f,alpha=slope,uncertainty=err,dec=dec,abs_b=abs(z['lat'][i]),
             distance=z['sep'][i],nvss=z['n_compact'][i],sumss=z['s_compact'][i])
    if case=='continuous':
        x=np.column_stack([np.clip(slope,-1.6,.6)/.5,y['lnF']])
    elif case=='smooth':
        x=np.column_stack([flat,y['lnF']])
    elif case=='shape':
        x=np.column_stack([flat,y['lnF'],dec,y['nvss'],y['sumss'],y['distance']])
    else:
        x=flat[:,None].astype(float)
    return Rows(i,flat,strata,ra,x,np.column_stack(list(y.values())),list(y))
