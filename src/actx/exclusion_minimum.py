"""Z44d. Minimum cardinality of exact digital disk representations."""
from contextlib import ExitStack
import numpy as np
import pandas as pd
from . import exclusion_certificate as c,exclusion_cover as search,exclusion_decode as decoder
from .compact import staging

x,r=c.x,c.r


def residuals(z,ip,pix,count):
    mandatory=z['private']>0
    remain=c.private(ip,pix,mandatory,count)[0]==0
    ok=remain[pix]
    site=np.repeat(np.arange(len(mandatory),dtype=np.int32),np.diff(ip))[ok]
    member=pix[ok]
    region=z['component'][site]
    for j in np.unique(region):
        use=region==j
        cell,rows=np.unique(member[use],return_inverse=True)
        col,cols=np.unique(site[use],return_inverse=True)
        if len(cell)*len(col)>25_000_000 or len(cell)!=z['needed'][j]:
            raise ValueError('invalid residual size')
        a=np.zeros((len(cell),len(col)),bool)
        a[rows,cols]=True
        yield j,a,col


def select(mask,z,image,history,out):
    ids,ip,pix,_,_=c.render(c.GRID,image,z)
    mandatory=z['private']>0
    picked=mandatory.copy()
    for i,a,col in residuals(z,ip,pix,len(ids)):
        cert=history.loc[i]
        low,high=int(cert.extra_lower),int(cert.extra_upper)
        # Check even the previously resolved cases by an independent exact solver.
        best,stats=search.solve(a)
        if not low<=len(best)<=high:
            raise ArithmeticError('inconsistent bounds')
        picked[col[best]]=True
        out['search'].append(dict(mask=mask,component=i,rows=len(a),columns=a.shape[1],
             lower=low,minimum=len(best),upper=high,**stats))
    degree,_,private=c.private(ip,pix,picked,len(ids))
    if (degree==0).any() or np.any((private>0)!=picked):
        raise ArithmeticError('minimum not irredundant')
    idx=np.flatnonzero(picked)
    nominal=np.rint(z['radius'][idx]/(2*x.SCALE)).astype(int)
    code=np.searchsorted(decoder.NOMINAL,nominal)
    y,xp=z['y'][idx].astype(np.int64),z['x'][idx].astype(np.int64)
    status=(z['kind'][z['component'][idx]]==1)
    out['minimum'].append(dict(mask=mask,required=mandatory.sum(),
        supplements=np.sum(picked&~mandatory),selected=len(idx),inside=z['placed'][idx].sum(),
        ambiguous=status.sum(),small=np.sum(nominal<10),large=np.sum(nominal==10),
        checks=len(ids),minimum_private=private[idx].min()))
    return code*decoder.STRIDE+y*decoder.NX+xp


def run():
    out=dict(search=[],minimum=[])
    history=pd.read_csv(r.OUT/'exclusion_complex.csv')
    codes=[]
    x.pr.check_inputs(x.FILES)
    with ExitStack() as stack:
        grid,images=x.load(stack)
        for j,(name,z) in enumerate(zip(x.NAMES,x.collect(read_only=True))):
            comp=history[history['mask']==name].set_index('component')
            codes.append(select(name,z,images[j+1]==129,comp,out))
        values=np.sort(np.concatenate(codes)).astype('<u4')
        decoder.unpack(values)
        with staging(decoder.PATH) as f:
            np.save(f,values,allow_pickle=False)
            f.flush()
            for j,name in enumerate(x.NAMES):
                reconstructed=decoder.decode(name,f.name)
                different=np.count_nonzero(reconstructed!=(images[j+1]==129))
                del reconstructed
                if different:
                    raise ArithmeticError('round-trip difference')
                out['minimum'][j]['disagreements']=different
    print(out['minimum'])
    print(pd.DataFrame(out['search']).query('lower<upper').to_string(index=False))
    r.finish(out)


if __name__=='__main__':
    run()
