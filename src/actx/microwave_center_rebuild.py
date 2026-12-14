"""Recompute each Z51–52 cache in memory using only the original maps and flags."""
from contextlib import ExitStack
import numpy as np
from . import microwave_balance as e
from .compact import signature


def equal(kind,tag,old,new):
    np.testing.assert_equal(list(old),list(new))
    for k in old:
        np.testing.assert_array_equal(old[k],new[k])
    digest=signature(*old.values())
    if digest!=signature(*new.values()):
        raise ArithmeticError(kind)
    print(kind,tag,digest,flush=True)


def run():
    a,u,m=e.a,e.u,e.m
    m.pr.check_inputs(m.x.FILES+m.MAPS)
    with ExitStack() as stack:
        _,img=m.images(stack)
        for tag in a.q.r.rp.TAGS:
            t,flag=a.sample(tag)
            equal('shift',tag,a.collect(tag),a.profiles(t,flag,img))
            k=(t.x.values%3==1)|(t.y.values%3==1)
            t,flag=t[k].reset_index(drop=True),flag[k]
            d,even=e.collect(tag)
            equal('uniform',tag,d,u.create(t,flag,img))
            equal('even',tag,dict(positive=even[:,:,10:]),e.make(t,flag,d))


if __name__=='__main__':
    run()
