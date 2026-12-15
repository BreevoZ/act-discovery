import numpy as np
import pytest

from actx import lrg_boss as b


def test_denominators_and_pairing():
    x = np.array([[4., 5., 2., 2., 20., 15., 12., 2.],
                  [8., 3., 1., 1., 0., 1., -7., 5.]])
    vals = np.vstack([x, x.sum(axis=0)])
    out = b.deltas(vals)
    np.testing.assert_allclose(out[:, 2] + out[:, 3], [7., -2., 4.])
    np.testing.assert_allclose(out[2], [20./12, 2., 5./3, 7./3])
    assert out[2, 0] != out[:2, 0].mean()
    x[0, 3] = 0.
    with pytest.raises(ValueError):
        b.deltas(x)


def test_primary_against_paired_simultaneous_draws():
    rng = np.random.default_rng(393)
    n = rng.integers(1, 7, size=(32, 4))
    n[:, 3] = n[:, 2]
    v = rng.normal(size=(32, 4)) + [2., 1., 0., 1.]
    x = np.column_stack([n, v])
    blocks = [x[:15], x[15:]]
    meta, rows, cov = b.joint(blocks, (6, 0), draws=399)
    assert meta["missing"] == 0 and len(rows) == 4 and len(cov) == 16
    # All 399 draws fit in a single batch. Enumerate the common indices directly.
    g = np.random.default_rng(b.SEED)
    w = np.column_stack([g.multinomial(m, np.full(m, 1./m), size=399) for m in (15, 17)])
    trial = (w @ v)/(w @ n)
    mu = v.sum(axis=0)/n.sum(axis=0)
    err = trial.std(axis=0, ddof=1)
    q = np.sort((abs(trial - mu)/err).max(axis=1))[379]
    np.testing.assert_allclose([r["lo"] for r in rows], mu-q*err)
    np.testing.assert_allclose([r["cov"] for r in cov], np.cov(trial.T).ravel())
    x[1:, 0] = 0.
    meta, records, _ = b.joint(blocks, (24, 12), draws=199)
    assert not meta["usable"] and not records


def test_total_increment():
    x = np.zeros((1, len(b.a.MODES), len(b.a.COLUMNS)))
    x[:, :, 0] = 2.
    x[:, :, 1:5] = np.arange(len(b.a.MODES))[:, None] + 3.
    np.testing.assert_allclose(b.ratios(x.reshape(1, -1))[0, :, 0],
                               [1.5, .5, 1., 1.5, 2., 2.5, -.5])
