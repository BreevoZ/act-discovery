"""Z48. Check the external fundamental with no catalog of ACT centers."""
from contextlib import ExitStack
import numpy as np
from . import radio_external_stats as a,radio_external_centers as ec

rp,s,p=a.rp,a.s,a.p
native=p.c.x
COMPASS=[(0,0),(0,1),(1,1),(1,0),(1,-1),(0,-1),(-1,-1),(-1,0),(-1,1)]


def prepare(tag):
    rp.files.validate(rp.files.path(tag),tag)
    cols=rp.catalog(tag)
    ra,dec=cols['ra'],cols['dec']
    side=dec>=rp.DEG[tag] if tag=='nvss' else dec<rp.DEG[tag]
    use=side&(dec>= -63.)&(dec<=23.)
    u,v=ra[use],dec[use]
    l,b,_=p.c.region(u,v)
    good=abs(b)>20.
    flux=cols['flux'][use][good]
    return u[good],v[good],flux


def raster(images,x,y,step=36,rounding='nearest',cut='all'):
    if step<=0 or step%3!=0 or rounding not in ('nearest','floor') or cut not in ('all','center','allow_I'):
        raise ValueError('phase or treatment')
    f,mask,other=images
    ny,nx=mask.shape
    if nx%3:
        raise ValueError('longitude seam')
    add=.5 if rounding=='nearest' else 0.
    u=np.floor(x+add).astype(int)
    v=np.floor(y+add).astype(int)
    good=(v>=step)&(v+step<ny)
    hits=np.zeros((len(x),9),bool)
    for j,(dx,dy) in enumerate(COMPASS):
        z=(v+step*dy).clip(0,ny-1),(u+step*dx)%nx
        if j==0 or cut!='center':
            good&=f[z]>.99
            if cut!='allow_I':
                good&=other[z]==128
        hits[:,j]=mask[z]==129
    return good,hits


def direct(out,tag,images):
    u,v,flux=prepare(tag)
    x,y=a.pixel(u,v)
    phase=a.values(a.harmonic(u,v),*a.orient(u,v))
    for label,params in [('main',{}),('step18',dict(step=18)),('step54',dict(step=54)),
               ('step72',dict(step=72)),('floor',dict(rounding='floor')),
               ('center',dict(cut='center')),('allow_I',dict(cut='allow_I'))]:
        eligible,h=raster(images,x,y,**params)
        runs=[(label,eligible,6.,0.)]
        if label=='main':
            for w,o in [(6.,3.),(12.,0.),(18.,9.)]:
                runs.append(('grid',eligible,w,o))
            runs.extend([('bright',eligible&(flux>=20.),6.,0.),('faint',eligible&(flux<20.),6.,0.)])
        hits=h[:,0].astype(float)
        off=h[:,1:].mean(axis=1)
        for case,ok,width,offset in runs:
            sky=a.sky_blocks(u[ok],v[ok],width,offset)
            num=(hits[ok]-off[ok])[:,None]*phase[ok]
            key=dict(tag=tag,method='raster',case=case,width=width,offset=offset)
            a.measure(out,key,sky,hits[ok],off[ok],num,main=case=='main')
            # External phase conditioned on availability, on-pixel and displaced failures.
            _,t=a.grouped(sky,np.column_stack([np.ones(ok.sum()),phase[ok,0],hits[ok],hits[ok]*phase[ok,0],
                                                  off[ok],off[ok]*phase[ok,0]]))
            row=dict(**key,parent=len(u),selected=ok.sum())
            for j,k in enumerate(['all','failed','control']):
                mean,se,_=a.ratio(t[:,2*j+1:2*j+2],t[:,2*j])
                row[k]=mean[0]
                row[k+'_se']=se[0]
            out['external_control'].append(row)


def run():
    out={k:[] for k in ['external','external_test','external_blocks','external_model',
                         'external_window','external_control']}
    for tag in [*rp.TAGS,'xray']:
        ec.analysis(out,tag)
    native.pr.check_inputs(native.FILES)
    with ExitStack() as stack:
        _,images=native.load(stack)
        for tag in rp.TAGS:
            print('raster',tag,flush=True)
            direct(out,tag,images)
    a.finish(out)


if __name__=='__main__':
    run()
