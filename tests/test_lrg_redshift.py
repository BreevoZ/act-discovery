from fractions import Fraction
from itertools import combinations, product

import numpy as np
import pytest

from actx import lrg_redshift as s


def brute(z, initial, weights, rate):
    """Independent scalar enumeration by strict membership, including ties."""
    initial = Fraction(initial)
    candidates = {Fraction(0), initial, Fraction(4)}
    for x in map(Fraction, z):
        candidates.update([(x-Fraction(1, 10))/Fraction(11, 10),
                           (x+Fraction(1, 10))/Fraction(9, 10)])
    if rate is not None:
        delta = (1+initial)*Fraction(rate, 100)
        candidates.update([initial-delta, initial+delta])
        candidates = {t for t in candidates if abs(initial-t) <= delta}
    edges = sorted(t for t in candidates if t >= 0)
    choices = edges + [(a+b)/2 for a, b in zip(edges[:-1], edges[1:], strict=True)]
    return np.stack([np.sum([w*(abs(Fraction(x)-t)/(1+t) > Fraction(1, 10))
                             for w, x in zip(weights, z, strict=True)], axis=0)
                     for t in choices])


def test_closed_singleton_and_narrow_range():
    # Exactly at t=7/8 both events are non-separated. On either side at least
    # one is separated. Omitting the endpoints gives the wrong minimum.
    sample = [11/16, 17/16]
    weight = np.array([[2., -1.], [1., -3.]])
    observed, loss, flag, *_ = s.centre(sample, .5, weight)
    np.testing.assert_array_equal(flag, [True, True])
    np.testing.assert_allclose(observed, [3., -4.])
    np.testing.assert_allclose(loss[0], [3., 0.])
    np.testing.assert_allclose(loss[1], [3., 0.])
    np.testing.assert_allclose(loss[2], [0., 0.])


def test_one_redshift_per_centre_including_unselected_events():
    # At t=.5 the higher redshift alone contributes. Either event can
    # contribute but no admissible shift removes both positive terms.
    observed, loss, *_ = s.centre([.5, 1.05], .5, np.array([[1., -3.], [2., 2.]]))
    np.testing.assert_allclose(observed, [2., 2.])
    np.testing.assert_allclose(loss[1], [1., 5.])
    np.testing.assert_allclose(loss[0], [2., 2.])


def test_membership_and_all_restrictions_against_scalar_enumeration():
    rng = np.random.default_rng(8361)
    for size in (1, 2, 7, 18):
        sample = rng.integers(1, 36, size=size)/32.
        weight = rng.normal(size=(size, 2))
        initial = float(rng.uniform(.01, 1.4))
        obs, loss, *_ = s.centre(sample, initial, weight)
        for j, rate in enumerate([None, 1, 3, 5, 10], 1):
            direct = brute(sample, initial, weight, rate).min(axis=0)
            np.testing.assert_allclose(obs-loss[j], direct, atol=2.e-15)
        assert np.all(np.diff(loss[2:], axis=0) >= 0.)
        assert np.all(loss[-1] <= loss[1])


def test_budgeted_minimum_with_mixed_signs():
    sets = [
        ([.5, .75], .6, [[1., 1.5], [-.25, 2.]]),
        ([.125, .375], .8, [[2., 3.], [-1., -1.]]),
        ([.97, .5], .4, [[2., .5], [1., 4.]]),
    ]
    base = np.zeros(2)
    losses, individual = [], []
    for z, start, changes in sets:
        obs, loss, *_ = s.centre(z, start, np.asarray(changes))
        base += obs
        losses.append(loss[1])
        individual.append(brute(z, start, np.asarray(changes), None)-obs)
    for field in range(2):
        info = s.envelope(base[field], np.array(losses)[:, field])
        worst = []
        for n in range(4):
            delta = min(sum(x[field] for x in draws)
                        for subset in combinations(individual, n) for draws in product(*subset))
            worst.append(base[field]+delta)
        np.testing.assert_allclose([info["k0"], info["k1"], info["lower"]],
                                   [worst[0], worst[1], worst[3]])
        expected = next((i for i, x in enumerate(worst) if x <= 0), -1)
        assert info["crossing"] == expected


def test_insufficient_budget_and_invalid_input():
    assert s.envelope(4., [1., .25, 1.])["crossing"] == -1
    assert s.envelope(4., [1., 3., 1.])["crossing"] == 2
    assert s.envelope(-1., [3.])["crossing"] == 0
    with pytest.raises(ValueError):
        s.envelope(1., [-1.])
    with pytest.raises(ValueError):
        s.centre([0., -.1], 0., np.ones((2, 1)))


def test_photometric_first_then_costly_spectra():
    # Compare all assignments to a free subset and each spectroscopic budget.
    value = 3.
    change = np.array([.1, 1., .5, 1.7, .4])
    phot = np.array([True, False, True, False, False])
    table, curves = s.budgets(value, change, phot)
    assert table[2]["crossing"] == 2
    for row in curves:
        if row["population"] != "spec_after_phot":
            continue
        allowed = [np.array(bits, bool) for bits in product([0, 1], repeat=5)
                   if (np.array(bits) & ~phot).sum() <= row["k"]]
        worst = min(value - change[b].sum() for b in allowed)
        np.testing.assert_allclose(row["lower"], worst, atol=1.e-15)
    with pytest.raises(ValueError):
        s.budgets(value, change, phot[:-1])
