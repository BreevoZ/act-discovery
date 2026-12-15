import numpy as np
import pytest

from actx import lrg_parent as p


def test_groups_combined_before_dividing_and_reference_is_paired():
    raw = np.zeros((2, 2, 1, len(p.a.MODES), 2))
    den = np.array([[1, 3], [4, 1]])[:, :, None, None]
    raw[:, :, :, :6, 0] = den
    raw[0, :, 0, :6, 1] = np.array([[5.], [2.]])
    raw[1, :, 0, :6, 1] = np.array([[3.], [1.]])
    raw[1, 0, 0, 1, 1] += 4.
    raw[0, 1, 0, 1, 1] += 2.
    raw[1, 0, 0, 3, 0] = 5.
    raw[1, 0, 0, 6, 1] = 1.
    val = p.estimate(raw.sum(axis=0, keepdims=True))[0, :, 0, :, 0]
    np.testing.assert_allclose(val[2], val[0]-val[1])
    assert val[2, 0] == 8./5.-3./4.
    assert np.isclose(val[2, p.STATS.index("change_local_c")], 4./5.-2./4.)
    assert np.isclose(val[0, -1], 3./5.)
    assert np.isclose(val[2, p.STATS.index("change_catalogue")], 8./6.-8./5.)
    raw[0, 1, :, :6, 0] = 0.
    with pytest.raises(ArithmeticError, match="missing"):
        p.estimate(raw)


def synthetic(seed=25):
    rng = np.random.default_rng(seed)
    arrays = []
    for n in [8, 10]:
        x = rng.normal(size=(n, 2, len(p.a.SAMPLES), 8, 2))
        x[..., 0] = rng.uniform(1., 15., size=x.shape[:-1])
        x[..., 1:3, 0] = x[..., 0:1, 0]
        arrays.append(x)
    return arrays


def test_paired_wide_resampling_and_covariance():
    data = synthetic()
    out = p.joint(data, (6,0), reps=319)
    assert len(out["test"]) == 6 and len(out["coverage"]) == 1
    assert len(out["sensitivity"]) == 8 and len(out["ratios"]) == 24
    cov = np.array([v["covariance"] for v in out["cov"]]).reshape(6, 6)
    np.testing.assert_allclose(np.diag(cov), [r["se"]**2 for r in out["test"]])
    x = p.estimate(np.concatenate(data).sum(axis=0, keepdims=True))
    np.testing.assert_allclose(p.selected(x)[0], [q["value"] for q in out["test"]])
    assert all(q["lo"] <= q["value"] <= q["hi"] for q in out["test"])
    assert len(set(r["critical"] for r in out["test"])) == 1


def test_rare_secondary_population_cannot_modify_primary():
    data = synthetic()
    before = p.joint(data, (6,0), reps=100)
    data[0][:, :, 3] = 0.
    data[1][1:, :, 3] = 0.
    after = p.joint(data, (6,0), reps=100)
    np.testing.assert_array_equal([r["value"] for r in before["test"]],
                                  [r["value"] for r in after["test"]])
    assert len(after["test"]) == 6 and not after["sensitivity"]
    assert after["coverage"][0]["secondary_missing"] > 1
