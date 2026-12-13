"""Independent arithmetic checks of the low-storage recovery."""
import numpy as np
import pytest
from actx import shift_stream as s,gradient_resume as gr,gradient_stats as gs

def test_offset_paired_sums():
    rng=np.random.default_rng(240347)
    n=131
    v=rng.random((n,len(s.RA)))>.15
    v[:,0]=True
    strict=v&(rng.random(v.shape)>.27)
    a=rng.normal(size=v.shape+(2,4)).astype('f4')
    a[~v]=np.nan
    q=rng.normal(size=n)
    count,calc=s.reduce_plate(a,q,v,strict)
    for m,mask in enumerate([v,strict]):
        for j in range(len(s.OFFSETS)):
            ix,threshold=([j+1],1)
            if j==32:ix,threshold=range(1,s.NEAR),4
            if j==33:ix,threshold=range(s.NEAR,len(s.RA)),6
            expected=np.zeros((2,2,4))
            k=0
            for i in np.where(mask[:,0])[0]:
                chosen=[l for l in ix if mask[i,l]]
                if len(chosen)>=threshold:
                    expected[0]+=q[i]*a[i,0].astype(float)
                    expected[1]+=q[i]*np.mean(a[i,chosen],axis=0,dtype=float)
                    k+=1
            assert count[m,j]==k
            np.testing.assert_allclose(calc[m,j],expected,atol=3e-13)
    a[0,0,0,1]=np.nan
    with pytest.raises(ValueError):s.reduce_plate(a,q,v,strict)


def test_unequal_offset_counts():
    q=np.array([[10],[0],[3],[50]])
    a=np.array([[3.,4.],[0,0],[4.,7.],[-3.,5.]])
    n,b,m,S,se=s.score(q,a)
    assert n.item()==63 and b.item()==3
    np.testing.assert_allclose(m,[4/63,16/63])
    np.testing.assert_allclose(S.sum(axis=0),0,atol=1e-16)
    np.testing.assert_allclose(se,np.sqrt(1.5*((a-m*q)**2).sum(axis=0))/63)


def test_max_p_sharing():
    x=np.array([1.,2.,-3.])/np.sqrt(14.)
    p,_=s.max_test(np.column_stack([x,-x]),np.array([.8,2.]),1024,237)
    rng=np.random.default_rng(237)
    z=np.concatenate([(2*rng.integers(0,2,(512,3),dtype=np.int8)-1)@x for _ in range(2)])
    assert p[0]==(1+(abs(z)>=.8).sum())/1025 and p[1]==1/1025


def test_gradient_compaction():
    rng=np.random.default_rng(2044)
    n=1800
    z=rng.normal(size=(n,len(gs.OFFSET),len(gs.LABELS),2)).view('c16')[...,0]
    data=dict(z=z,flags=np.full((n,len(gs.OFFSET)),2),tracer=np.arange(n)%3)
    v=gr.reduce_chart(data)
    rows=[dict(v,block=i) for i in (37,39)]
    a=gr.aggregate(rows)
    for i,tag in enumerate(gr.TAGS):
        controls=gs.summarize_block(data,tag)
        for k in ('v','n','power','control'):
            np.testing.assert_equal(controls[k],a[tag,'primary'][k][1])


def test_write_interruption(tmp_path):
    from actx.compact import staging
    out=tmp_path/'safe.csv'
    out.write_bytes(b'earlier')
    with pytest.raises(RuntimeError):
        with staging(out) as f:
            f.write(b'interrupted')
            raise RuntimeError('dummy interruption')
    assert out.read_bytes()==b'earlier'


def test_joint_displacement_summary(monkeypatch):
    # One shared sky with all fields, displacement signs, masks and redshift surveys.
    rng=np.random.default_rng(719)
    blocks=np.arange(35)+15000
    counts=rng.integers(100,2000,size=(len(blocks),2,s.NCASE))
    measures={tag:(blocks,counts,rng.normal(size=(*counts.shape,2,2,4)),[]) for tag in s.PIVOT}
    def check(z,t):
        assert z.shape==(len(blocks),1536)
        assert t.shape==(1536,)
        np.testing.assert_allclose(np.sum(z**2,axis=0),34/35)
        return np.ones(len(t)),[1.,2.,3.,4.]
    monkeypatch.setattr(s,'max_test',check)
    table,geo,summary=s.summarize(measures)
    assert summary.loc[0,'comparisons']==1536 and len(table)==1632
    assert set(geo.offset)=={'near','far'} and len(geo)==864
    assert (geo.width==6.).sum()==96 and (geo.grid_offset==18.).sum()==96
    assert table.max_p.isna().sum()==96
