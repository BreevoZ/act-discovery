"""Complete Z3b from intact charts or compute only their primary sufficient statistics."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import time
import numpy as np
import pandas as pd
from . import gradients as g, gradient_stats as gs, gradient_pairs
from .compact import write_csv, write_npz, signature

CACHE = g.FOLDER/'compact'/'fine'
TAGS = list(g.PIVOT)


def expected(df):
    return df[['mask'+str(i) for i in range(g.NEAR)]].to_numpy()


def validate(z,flags,df):
    np.testing.assert_array_equal(flags,expected(df))
    if (z.shape!=(len(df),g.NEAR,len(g.LABELS)) or z.dtype!=np.complex64 or
            not np.isfinite(z).all() or z[flags==0].any()):
        raise ValueError('Invalid chart data')


def measure_chart(df,b,coef,h,sky,u,layout):
    z=np.zeros((len(df),g.NEAR,len(g.LABELS)),np.complex64)
    margin=np.inf
    seen=np.zeros(z.shape[:2],np.int16)
    for row,col,v,x,y,angle,m in g.pieces(df,b,h,sky,u,*g.LAYOUT[layout]):
        z[row,col]=g.samples(v,x,y,angle,coef)
        np.add.at(seen,(row,col),1)
        margin=min(margin,m)
    flags=expected(df)
    np.testing.assert_array_equal(seen,flags>0)
    validate(z,flags,df)
    return dict(z=z,flags=flags,tracer=df.tracer.values,north=df.north.values,
                redshift=df.z.values),margin


def reuse(df,b,layout):
    with np.load(g.path(b,layout),allow_pickle=False) as a:
        g.check(a,b,df,layout)
        data={k:a[k] for k in ['z','tracer','north','redshift','flags']}
        validate(data['z'],data['flags'],df)
        np.testing.assert_equal(data['north'],df.north.values)
        np.testing.assert_equal(data['redshift'],df.z.values)
        if a['count']!=(data['flags']>0).sum() or a['margin']<74.:
            raise ValueError('Invalid chart metadata')
        return data,float(a['margin'])


def reduce_chart(data):
    n=np.zeros(len(TAGS),np.int64)
    controls=np.zeros_like(n)
    power=np.zeros((len(n),2))
    v=np.zeros((len(n),2,len(gs.FEATURES)),complex)
    for t,tag in enumerate(TAGS):
        row=gs.summarize_block(data,tag)
        if row is not None:
            n[t],controls[t],power[t],v[t]=[row[k] for k in ('n','control','power','v')]
    return dict(n=n,control=controls,power=power,v=v)


def aggregate(rows):
    if len({r['block'] for r in rows})!=len(rows):
        raise ValueError('Duplicate block')
    packed={}
    for i,tag in enumerate(TAGS):
        good=[r for r in rows if r['n'][i]>0]
        packed[tag,gs.PRIMARY]=dict(block=np.array([r['block'] for r in good]),
               **{k:np.stack([r[k][i] for r in good]) for k in ('n','control','power','v')})
    return packed


def run(workers=4):
    start=time.monotonic()
    frame=g.select()
    groups=frame.groupby('block').indices
    blocks=np.array(sorted(groups))
    main=pd.read_csv(g.OUT/'gradients_main.csv')
    np.testing.assert_array_equal(blocks,main.block.values)
    coeff,_=g.calibration(blocks)
    g.native()
    layout='fine'
    specs=signature(g.OFFSET,g.LABELS,g.LAYOUT,gs.FEATURES,Path(__file__),Path(g.__file__),
                    Path(gs.__file__),Path(g.__file__).with_suffix('.cpp'),
                    Path('data/checksums.json'),Path('data/range_checksums.json'))
    with g.strips() as (h,sky,u,_):
        def one(j):
            b=int(blocks[j])
            df=frame.iloc[groups[b]]
            c={k:v[j] for k,v in coeff.items()}
            key=signature(specs,b,df.id.values,df.tracer.values,df.ra.values,df.dec.values,
                          expected(df),*[c[k] for k in sorted(c)])
            cache=CACHE/f'{b}.npz'
            src=g.path(b,layout)
            if cache.is_file():
                with np.load(cache,allow_pickle=False) as f:
                    if str(f['key'])!=key or int(f['block'])!=b:
                        raise ValueError('Stale compact summary '+str(b))
                    return {k:f[k] for k in ('n','v','power','control')}|dict(
                            block=b,margin=float(f['margin']),source=str(f['source']))
            if src.is_file() and src.stat().st_size:
                data,margin=reuse(df,b,layout)
                source='checkpoint'
            else:
                data,margin=measure_chart(df,b,c,h,sky,u,layout)
                source='empty' if src.exists() else 'missing'
            result=reduce_chart(data)
            write_npz(cache,block=b,margin=margin,key=key,source=source,**result)
            return dict(block=b,margin=margin,source=source,**result)
        rows=[]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for i,r in enumerate(pool.map(one,range(len(blocks))),1):
                if i%20==0 or i==len(blocks):
                    print('fine',i,len(blocks),round(time.monotonic()-start,2),flush=True)
                rows.append(r)
    table=pd.DataFrame([dict(block=r['block'],source=r['source'],margin=r['margin'],
                             **dict(zip(TAGS,r['n']))) for r in rows])
    print(table.source.value_counts())
    write_csv(g.OUT/'gradient_fine_blocks.csv',table)
    gradient_pairs.main(aggregate(rows))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--workers',type=int,default=4,choices=range(1,7))
    run(**vars(cli.parse_args()))
