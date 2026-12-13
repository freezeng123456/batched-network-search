"""Synthetic-only comparison against SciPy BPoly and all PPoly stationary points."""

import numpy as np
from scipy.interpolate import BPoly, PPoly
from net_quintic import evaluate, peak


def compare(paths, rate, atol_curvature):
    rng = np.random.default_rng(5118)
    m = len(paths[0])
    v, e, x, c = peak(paths, rate)
    loc = np.stack((e, x), axis=1)[:, None, :]
    np.testing.assert_allclose(evaluate(paths, rate, loc)[:, 0], v, atol=1e-12, rtol=1e-12)
    shared = np.array([[k, u * (a.shape[1]-1) / rate] for k, a in enumerate(paths)
                       for u in [0., *rng.random(5), 1.]])
    r = evaluate(paths, rate, shared)
    np.testing.assert_array_equal(evaluate(paths, rate, np.tile(shared, (m, 1, 1))), r)
    ref = []
    for i in range(m):
        best = (-np.inf, 0, 0., 0.)
        for k, a in enumerate(paths):
            grid = np.arange(a.shape[1]) / rate
            p = BPoly.from_derivatives(grid, a[i])
            mask = shared[:, 0] == k
            np.testing.assert_allclose(r[i, mask], p(shared[mask, 1]), atol=1e-12, rtol=1e-12)
            roots = PPoly.from_bernstein_basis(p).derivative().roots(extrapolate=False)
            coords = np.r_[grid, roots[np.isfinite(roots)]]
            values = p(coords)
            j = values.argmax()
            if values[j] > best[0]:
                best = values[j], k, coords[j], -p(coords[j], nu=2)
        ref.append(best)
    z = np.array(ref)
    diff = np.max(abs(np.column_stack([v, e, x, c]) - z), axis=0)
    print('rate', rate, 'count', m, 'max error by channel', diff)
    assert np.all(diff < [1e-12, .1, 1e-10, atol_curvature])


def test_random():
    rng = np.random.default_rng(29)
    # Arbitrary rough data tests the branch for multiple stationary points.
    paths = [rng.normal(size=(256, n+1, 3)) for n in (3, 5)]
    compare(paths, 1, 1e-8)


def test_smooth():
    rng = np.random.default_rng(299)
    for rate in [128, 512]:
        paths = []
        for n in (5, 7):
            x = np.arange(n*rate//8 + 1) / rate
            f = rng.uniform(2., 8., (24, 1))
            p = f * x + rng.uniform(0., 5., (24, 1))
            jets = .003 * np.stack([np.cos(p), -f*np.sin(p), -f*f*np.cos(p)], axis=2)
            jets *= rng.uniform(.7, 1.3, (24, 1, 1))
            paths.append(jets)
        compare(paths, rate, 1e-7)


def test_leaf_atoms():
    for rate in (8, 128, 512):
        t = np.arange(rate + 1) / rate
        x = t - np.array([0., 1., .5, .23])[:, None]
        a = np.stack([-x*x, -2*x, -2*np.ones_like(x)], axis=2)
        v, e, y, c = peak([a], rate)
        np.testing.assert_array_equal(y[:3], [0., 1., .5])
        np.testing.assert_allclose(y[-1], .23, atol=1e-11)
        np.testing.assert_allclose(c, 2., atol=1e-9)
        np.testing.assert_allclose(v, 0., atol=1e-14)


if __name__ == "__main__":
    test_leaf_atoms()
    test_random()
    test_smooth()
    print("passed")
