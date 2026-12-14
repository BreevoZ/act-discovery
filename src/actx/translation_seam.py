"""Z39. Audit the antecedent Z31 anchor flags at the half-open periodic boundary."""
import numpy as np
from . import periodic_caps as fixed,cap_mask as prior,mask_translation as mt

KEYS=['footprint','subtracted','inpainted']


def audit(inputs,tab):
    h=inputs[0].copy()
    nx=h['NAXIS1']
    x,_=fixed.car_xy(h,tab.ra.values,tab.dec.values)
    index=np.flatnonzero(x>nx-1.)
    rows=tab.iloc[index].copy()
    h['CRPIX2']+=.5
    h['NAXIS2']+=1
    kept=np.ones(len(rows),bool)
    original=kept.copy()
    for j,(key,im) in enumerate(zip(KEYS,inputs[3])):
        prefix=prior.prefix(im if j==0 else im==128,.99)
        radius=mt.WIDE if j==0 else mt.CENTRAL
        args=(prefix,h,rows.ra.values,rows.dec.values,radius)
        ok,old,witness=fixed.details(*args)
        np.testing.assert_array_equal(old,prior.caps(*args))
        np.testing.assert_array_equal(ok&~witness,old)
        # An independent short WCS covering both sides of the seam has no wrap here.
        pad=32
        jump=(np.arange(-pad,pad)%nx).astype(int)
        stripe=prior.prefix((prefix[:,jump+1]-prefix[:,jump])==0,.99)
        # For these positions a cyclic extension suffices to check every contributing pixel.
        ra,dec=rows.ra.values,rows.dec.values
        u,v=fixed.car_xy(h,ra,dec)
        step=mt.c.STEP
        r=radius*mt.c.ARCMIN
        ii=np.rint(v).astype(int)[:,None]+np.arange(-20,21)
        dy=(ii-v[:,None])*step
        d=np.deg2rad(dec)[:,None]
        a=np.sin(.5*r)**2-np.sin(.5*dy)**2
        half=2*np.arcsin(np.sqrt(np.maximum(0.,a/(np.cos(d)*np.cos(d+dy)))))/step
        left=np.ceil(u[:,None]-half).astype(int)-nx+pad
        right=np.floor(u[:,None]+half).astype(int)+1-nx+pad
        if (left<0).any() or (right>2*pad).any():
            raise ArithmeticError('periodic audit strip too small')
        hit=(a>=0)&(right>left)&(stripe[ii,right]>stripe[ii,left])
        np.testing.assert_array_equal(ok,~hit.any(axis=1))
        rows[key]=witness
        kept&=ok
        original&=old
        del args,prefix
    np.testing.assert_array_equal(original,rows.previous.values)
    rows['correct']=kept
    rows['recovered']=kept&~original
    return rows


def attach(inputs,tab):
    rows=audit(inputs,tab)
    tab['fixed']=tab.previous
    tab.loc[rows.index,'fixed']=rows.correct
    print('seam audit',len(rows),'recovered by list',
          np.bincount(rows.list_id.values[rows.recovered],minlength=3),flush=True)
    return rows
