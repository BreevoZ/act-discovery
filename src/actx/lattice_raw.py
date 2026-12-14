"""Z46. Measure three-cell contrasts directly from the native binary image.

Use two overlapping charts. A component is counted in the chart owning its
midpoint. All accepted bounding boxes must be separated from the chart edges.
No inversion, candidate positions or assumed angular radius enter this stage.
"""
from contextlib import ExitStack
import numpy as np
import pandas as pd
from scipy.ndimage import label,find_objects
from . import exclusion_extract as x
from .compact import write_csv

OUT=x.pr.DATA.parent/'results'
HALO=512


def boxes(data,lo,hi,nx,halo=HALO):
    lab,n=label(data,np.ones((3,3),int))
    if n==0:
        return np.empty((0,10),int)
    ends=find_objects(lab)
    y0,y1,x0,x1=np.array([[a.start,a.stop-1,b.start,b.stop-1] for a,b in ends],int).T
    y,u=np.nonzero(data)
    idx=lab[y,u]-1
    count=np.bincount(idx,minlength=n)
    # Compare to the mirror image inside the same bounding box.
    mirror=lab[y,x0[idx]+x1[idx]-u]
    diff=np.bincount(idx,weights=(mirror!=idx+1).astype(int),minlength=n).astype(int)
    # Count runs in each component. Exactly one per row for a filled disk.
    start=(u==0)|(lab[y,u-1]!=idx+1)
    runs=np.bincount(idx[start],minlength=n)
    col=(x0+x1)//2+lo-halo
    row=(y0+y1)//2
    core=(col>=lo)&(col<hi)
    if np.any(core&((x0==0)|(x1==data.shape[1]-1)|(y0==0)|(y1==len(data)-1))):
        raise ValueError('clipped label')
    width=x1-x0+1
    if (width>=halo).any():
        raise ValueError('increase margin')
    return np.column_stack([row,col%nx,y1-y0+1,width,count,diff,runs,
          y0,x0+lo-halo,x1+lo-halo])[core]


def scan(image,halo=HALO):
    ny,nx=image.shape
    if nx%2 or nx<4*halo:
        raise ValueError('invalid grid')
    tabs=[]
    for k in range(2):
        a,b=k*nx//2,(k+1)*nx//2
        mask=np.take(image,np.arange(a-halo,b+halo)%nx,axis=1)==129
        tabs.append(boxes(mask,a,b,nx,halo))
    return pd.DataFrame(np.concatenate(tabs),columns=['y','x','height','width','pixels',
                                            'asymmetry','runs','bottom','left','right'])


def counts(x,y):
    return np.bincount(3*(y%3)+x%3,minlength=9).reshape(3,3)


def add(rows,name,key,x,y):
    c=counts(x,y)
    for i in range(3):
        for j in range(3):
            rows.append(dict(mask=name,selection=key,y=i,x=j,count=c[i,j]))


def write(key,t):
    write_csv(OUT/f'lattice_{key}.csv',t)


def run():
    x.pr.check_inputs(x.FILES)
    rows=[]
    sites=[]
    with ExitStack() as stack:
        geom,images=x.load(stack)
        for j,name in enumerate(x.NAMES):
            im=images[j+1]
            t=scan(im)
            y,u=np.nonzero(im==129)
            if t.pixels.sum()!=len(y):
                raise ArithmeticError('chart ownership')
            add(rows,name,'pixels',u,y)
            add(rows,name,'all_boxes',t.x.values,t.y.values)
            ok=(t.height==[11,23][j])&(t.width%2==1)
            add(rows,name,'odd',t.x.values[ok],t.y.values[ok])
            good=ok&(t.asymmetry==0)&(t.runs==t.height)
            kept=t[good].copy()
            kept['mask']=name
            kept['seam']=((kept.left<0)|(kept.right>=geom.nx)).astype(int)
            add(rows,name,'symmetric',kept.x.values,kept.y.values)
            sites.append(kept[['mask','x','y','width','pixels','seam']])
            print(name,len(t),ok.sum(),len(kept),'seams',kept.seam.sum(),
                   counts(kept.x.values,kept.y.values),flush=True)
    write('raw',pd.DataFrame(rows))
    write('boxes',pd.concat(sites,ignore_index=True))


if __name__=='__main__':
    run()
