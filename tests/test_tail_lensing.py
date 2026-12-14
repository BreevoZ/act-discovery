import numpy as np
from actx import tail_lensing as t


def test_common_scores_and_unequal_support():
    q = np.array([0., 4., 2., 3., 8., 0.])
    x = np.arange(len(q))
    rows, scores = t.geographic(15000+x, np.column_stack([q, q*x, -q*x]), ['a', 'b'], {})
    assert len(rows) == 2
    mean = np.average(x, weights=q)
    np.testing.assert_allclose(rows[0]['value'], mean)
    np.testing.assert_allclose(rows[0]['se'], np.linalg.norm((x-mean)*q/q.sum()) * np.sqrt(4./3.))
    np.testing.assert_allclose(scores[:, 0], -scores[:, 1])
    np.testing.assert_array_equal(scores[q == 0.], 0.)
    v = t.geographic(x, np.column_stack([q*0., x]), ['a'], {})
    assert v == ([], None)


def test_one_sided_maximum_exact_for_paired_signs():
    a = np.array([[1., -1.]])
    raw, adj, crit = t.positive_test(a, np.array([.5, .5]), draws=4000)
    np.testing.assert_allclose(raw, .5, atol=.04)
    np.testing.assert_allclose(adj, 1.)
    assert crit == 1.
    x, prob, _ = t.positive_test(a, np.array([2., -1.5]), draws=199)
    np.testing.assert_allclose(x, [1./200., 1.])
    np.testing.assert_allclose(prob, x)
