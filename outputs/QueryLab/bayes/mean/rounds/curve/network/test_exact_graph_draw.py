"""Deterministic covariance, vertex and nested-grid checks for exact_graph_draw."""

import numpy as np
from exact_graph_draw import make


class Basis:
    """Send each basis vector through the draw code to avoid Monte Carlo error."""

    def __init__(self, n):
        self.n = n
        self.offset = 0

    def standard_normal(self, shape):
        m, k = shape
        blocks = m // self.n
        assert blocks * self.n == m
        a = np.zeros((blocks, self.n, k))
        j, c = np.indices((blocks, k))
        a[j, self.offset + j * k + c, c] = 1.
        self.offset += blocks * k
        return a.reshape(shape)


def factor(sampler, picks=None):
    n = sampler._factor.shape[0] + sum(3 * len(p[0]) for p in sampler._plan)
    rng = Basis(n)
    jets = sampler.draw(rng, n)
    assert rng.offset == n
    if picks is not None:
        jets = [x[:, picks, :] for x in jets]
    return (np.hstack(jets) * sampler.kappa**np.array([2.5, 1.5, .5])).reshape(n, -1)


def image_cov(x, length, dirichlet_left=False):
    """Dimensionless mixed derivatives of the image sum. Right end Neumann."""
    x = np.asarray(x)
    cov = np.zeros((len(x), 3, len(x), 3))
    pad = int(np.ceil(30. / length)) + 1
    for j in range(-pad, pad + 1):
        for sign in (-1, 1):
            d = x[:, None] + sign * x + 2. * length * j
            r = abs(d)
            expr = np.exp(-r) / 16.
            if dirichlet_left:
                expr *= (-1 if j % 2 else 1) * (-sign)
            poly = np.polynomial.Polynomial([3., 3., 1.])
            for p in range(5):
                term = expr * poly(r)
                if p % 2:
                    term *= np.sign(d)
                for a in range(max(0, p - 2), min(2, p) + 1):
                    b = p - a
                    cov[:, a, :, b] += (sign ** b) * term
                poly = poly.deriv() - poly
    return cov.reshape(3 * len(x), -1)


def test_interval():
    for n, rate in [(1, 8), (3, 24), (8, 64), (40, 16), (1, 1024)]:
        s = make([(0, 1, n)], 7., rate)
        f = factor(s)
        ref = image_cov(7. * np.arange(n * rate // 8 + 1) / rate, n * 7. / 8)
        err = np.max(abs(f.T @ f - ref))
        print("interval", n, rate, err)
        assert err < 1e-8


def test_star():
    for rate in (8, 64):
        s = make([(0, v, 8) for v in range(1, 6)], 7., rate)
        f = factor(s)
        x = 7. * np.arange(rate + 1) / rate
        nn = image_cov(x, 7.)
        dn = image_cov(x, 7., True)
        ref = np.kron(np.ones((5, 5)) / 5, nn - dn) + np.kron(np.eye(5), dn)
        err = np.max(abs(f.T @ f - ref))
        print("star", rate, err)
        assert err < 1e-10


def test_subdivision():
    # Three degree-two joins and two reversed edges should give one interval.
    edges = [(0, 1, 1), (2, 1, 7), (2, 3, 3), (4, 3, 5)]
    rate = 40
    f = factor(make(edges, 7, rate))
    locs, signs = [], []
    offset = 0
    for i, (v, w, n) in enumerate(edges):
        x = offset + np.arange(rate * n // 8 + 1) / rate
        locs.extend(x[::1 if v < w else -1])
        signs.extend([1, 1 if v < w else -1, 1] * len(x))
        offset += n / 8
    ref = image_cov(7. * np.asarray(locs), offset * 7) * np.outer(signs, signs)
    err = np.max(abs(f.T @ f - ref))
    print("subdivision", rate, err)
    assert err < 1e-10


def test_nested():
    edges = [(0, 1, 7), (2, 1, 3), (1, 3, 5), (3, 3, 4), (3, 2, 1)]
    fine = make(edges, 7, 1024).draw(np.random.default_rng(17), 11)
    for rate in (8, 16, 64, 512):
        coarse = make(edges, 7, rate).draw(np.random.default_rng(17), 11)
        for a, b in zip(fine, coarse):
            np.testing.assert_array_equal(a[:, ::1024 // rate], b)
    for vertex in range(4):
        jets = [(a[:, -end, :], (-1) ** end) for a, e in zip(fine, edges)
                for end in range(2) if e[end] == vertex]
        for a, _ in jets:
            np.testing.assert_array_equal(a[:, ::2], jets[0][0][:, ::2])
        assert np.max(abs(sum(s * a[:, 1] for a, s in jets))) < 1e-14


if __name__ == "__main__":
    test_interval()
    test_star()
    test_subdivision()
    test_nested()
    print("passed")
