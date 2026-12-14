"""Exact unweighted set cover on the few overlapping exclusions left after private pixels."""
from functools import lru_cache
import numpy as np


def bits(v):
    while v:
        d=v&-v
        yield d
        v-=d


def canonical(rows):
    # A pixel that can be covered by all sites of another constraint
    # and possibly more is redundant. Retain the inclusion-minimal rows.
    keep=[]
    for v in sorted(set(rows),key=lambda x:(x.bit_count(),x)):
        if v==0:
            raise ValueError('no cover')
        if not any((v&k)==k for k in keep):
            keep.append(v)
    return tuple(keep)


def columns(rows):
    d={}
    for k,row in enumerate(rows):
        for bit in bits(row):
            d[bit]=d.get(bit,0)|(1<<k)
    return d


def reduce_sites(cols):
    # Every site has unit cost, so a superset can replace a subset.
    sites=0
    keep=[]
    for bit in sorted(cols,key=lambda i:(-cols[i].bit_count(),i)):
        v=cols[bit]
        if any((v&k)==v for k in keep):
            continue
        sites|=bit
        keep.append(v)
    return sites


def groups(rows):
    remaining=list(rows)
    while remaining:
        current=[remaining.pop()]
        mask=current[0]
        while True:
            n=len(remaining)
            other=[]
            for p in remaining:
                if p&mask:
                    mask|=p
                    current.append(p)
                else:
                    other.append(p)
            remaining=other
            if len(remaining)==n:
                break
        yield tuple(reversed(current))


def bound(rows):
    use=0
    n=0
    for p in rows:
        if not (use&p):
            use|=p
            n+=1
    return n


def initial(cols,n):
    left=(1<<n)-1
    chosen=0
    while left:
        step=min(cols,key=lambda i:(-(cols[i]&left).bit_count(),i))
        chosen|=step
        left&=~cols[step]
    return chosen


def solve(a,limit=50000):
    """Exact optimum by dominance, disjoint decomposition and exhaustive branching."""
    if a.dtype!=bool or a.ndim!=2:
        raise ValueError('incidence matrix')
    root=canonical(int.from_bytes(row.tobytes(),'little') for row in
             np.packbits(a,axis=1,bitorder='little'))
    counters=dict(nodes=0,branches=0,pruned=0,splits=0,reduced=0,required=0,packed=0)
    @lru_cache(maxsize=8192)
    def exact(rows):
        counters['nodes']+=1
        if counters['nodes']>limit:
            raise RuntimeError('node budget exhausted')
        forced=0
        while rows:
            only=0
            for p in rows:
                if p.bit_count()==1:
                    only|=p
            if only:
                forced|=only
                counters['required']+=only.bit_count()
                rows=tuple(p for p in rows if not (p&only))
                continue
            cols=columns(rows)
            good=reduce_sites(cols)
            if good.bit_count()==len(cols):
                break
            counters['reduced']+=len(cols)-good.bit_count()
            rows=canonical(p&good for p in rows)
        if not rows:
            return forced
        parts=list(groups(rows))
        if len(parts)>1:
            counters['splits']+=1
            for sub in parts:
                forced|=exact(sub)
            return forced
        best=initial(cols,len(rows))
        lower=bound(rows)
        if best.bit_count()==lower:
            counters['packed']+=1
            return forced|best
        # Every cover includes at least one site from this pixel's row.
        pivot=rows[0]
        counters['branches']+=1
        for bit in sorted(bits(pivot),key=lambda i:(-cols[i].bit_count(),i)):
            tail=tuple(p for p in rows if not (p&bit))
            if 1+bound(tail)>=best.bit_count():
                counters['pruned']+=1
                continue
            alt=bit|exact(tail)
            if alt.bit_count()<best.bit_count():
                best=alt
            if best.bit_count()==lower:
                break
        return forced|best
    result=exact(root)
    chosen=np.asarray([v.bit_length()-1 for v in bits(result)],dtype=int)
    if not a[:,chosen].any(axis=1).all():
        raise ArithmeticError('invalid selected sites')
    return chosen,dict(**counters,initial=len(root),memo=exact.cache_info().hits)
