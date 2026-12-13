"""Finite-grid draws from the centered metric-graph GP with covariance (k²+Δ)^−3.

Δ is the nonnegative Kirchhoff Laplacian in arclength measure. See
exact_graph_draw.md for the endpoint form, bridge recursion and validation.
"""

from collections import defaultdict
from operator import index

import numpy as np
from scipy.special import gammainc


# Dimensionless jets (u, u', u'') of u(t) = k^(5/2) f(t/k).
_I = np.eye(3)
_N = np.array([[1., 1., 0.], [0., 1., 1.], [-1., -3., -2.]])
_N2 = _N @ _N
_B = np.array([[3., 3., 1.], [3., 8., 3.], [1., 3., 3.]])
_POLY = np.array([[0., 0., .5], [0., 1., -.5], [1., -2., .5]])
_DEG = np.add.outer(np.arange(3), np.arange(3))
_MOM = np.array([.5, .25, .25, .375, .75])


def _transition(t):
    # Integrated impulse covariance, avoiding subtraction at small steps.
    a = np.exp(-t) * (_I + t * _N + (.5 * t * t) * _N2)
    moments = _MOM * gammainc(np.arange(1, 6), 2. * t)
    q = _POLY @ moments[_DEG] @ _POLY.T
    return a, (q + q.T) * .5


def _edge_precision(t):
    a, q = _transition(t)
    residual = np.linalg.solve(np.linalg.cholesky(q), np.hstack((-a, _I)))
    p = residual.T @ residual
    p[:3, :3] += _B
    p[3:, 3:] -= _B
    return p


def _endpoint_factor(edges, kappa):
    # A vertex shares u and u''. Its d outward slopes sum to zero.
    incidences = defaultdict(list)
    for e, (v, w, _) in enumerate(edges):
        incidences[v].append((6 * e, 1.))
        incidences[w].append((6 * e + 3, -1.))
    dim = len(incidences) + 2 * len(edges)
    basis = np.zeros((6 * len(edges), dim))
    j = 0
    for ports in incidences.values():
        for i, _ in ports:
            basis[i, j] = basis[i + 2, j + 1] = 1.
        j += 2
        last, last_sign = ports[-1]
        for i, sign in ports[:-1]:
            basis[i + 1, j] = sign
            basis[last + 1, j] = -last_sign
            j += 1

    p = np.zeros((dim, dim))
    edge_p = {n: _edge_precision(kappa * n / 8.) for n in {e[2] for e in edges}}
    for e, (_, _, n) in enumerate(edges):
        b = basis[6 * e:6 * e + 6]
        p += b.T @ edge_p[n] @ b
    chol = np.linalg.cholesky(.5 * (p + p.T))
    return np.linalg.solve(chol, basis.T)


def _bridge(left, right):
    """Row-vector maps for conditional jet given jets at both endpoints."""
    # Whiten both residuals and solve the scaled least-squares problem by QR.
    # A length h substep adds noise of order h^(5/2), h^(3/2), h^(1/2).
    a, q = _transition(left)
    b, s = _transition(right)
    d = min(1., max(left, right)) ** np.array([2.5, 1.5, .5])
    u = np.linalg.solve(np.linalg.cholesky(q), _I)
    v = np.linalg.solve(np.linalg.cholesky(s), _I)
    orth, tri = np.linalg.qr(np.vstack((u, v @ b)) * d)
    noise = d[:, None] * np.linalg.solve(tri, _I)
    lmap = noise @ (orth[:3].T @ (u @ a))
    rmap = noise @ (orth[3:].T @ v)
    return lmap.T, rmap.T, noise.T


def _splits(starts, sizes, base):
    """Batch balanced splits by interval size, reaching each 1/8 mark first."""
    pending = defaultdict(list)
    for start, size in zip(starts, sizes):
        pending[size].append(start)
    stride = base
    while True:
        while pending:
            width = max(pending)
            x = np.array(pending.pop(width), dtype=np.intp)
            if width == stride:
                # Every coarser interval in this round has now been split.
                if stride == 1:
                    return
                stride = stride // 2 if stride % 2 == 0 else 1
            left = (width // stride // 2) * stride
            right = width - left
            yield x, left, right
            pending[left].extend(x)
            pending[right].extend(x + left)
        return


class _Sampler:
    def __init__(self, edges, kappa, rate):
        self.edges = edges
        self.kappa = kappa
        self.rate = rate
        self._scale = kappa ** np.array([-2.5, -1.5, -.5])
        self._factor = _endpoint_factor(edges, kappa)
        sizes = [n * (rate // 8) for _, _, n in edges]
        self._count = sum(sizes) + len(edges)
        starts = np.cumsum([0] + [size + 1 for size in sizes[:-1]])
        self._slices = [slice(x, x + s + 1) for x, s in zip(starts, sizes)]
        self._ends = np.column_stack((starts, starts + sizes)).ravel()
        self._plan = []
        for x, l, r in _splits(starts, sizes, rate // 8):
            maps = _bridge(kappa * l / rate, kappa * r / rate)
            self._plan.append((x, x + l, x + (l + r), *maps))

    def draw(self, rng, m):
        """Return per-edge arrays [trajectory, grid point, (f, f', f'')].

        Derivatives are in arclength increasing from the first to second
        vertex in each edge triple. Both endpoints are included.
        """
        m = index(m)
        paths = np.empty((m, self._count, 3))
        z = paths.swapaxes(0, 1)
        jets = rng.standard_normal((m, self._factor.shape[0])) @ self._factor
        z[self._ends] = jets.reshape(m, len(self._ends), 3).swapaxes(0, 1)
        for i, j, k, left, right, noise in self._plan:
            shape = (len(j) * m, 3)
            mids = z[i].reshape(shape) @ left
            mids += z[k].reshape(shape) @ right
            mids += rng.standard_normal(shape) @ noise
            z[j] = mids.reshape(len(j), m, 3)
        paths *= self._scale
        return [paths[:, s, :] for s in self._slices]


def make(edges, kappa, rate):
    """Build an exact Gaussian sampler for (vertex, vertex, length_in_eighths).

    rate is the number of steps per unit arclength, a positive multiple of
    eight. Reuse the sampler with numpy.random.Generator and any batch size.
    """
    edges = tuple((index(v), index(w), index(n)) for v, w, n in edges)
    rate = index(rate)
    kappa = float(kappa)
    if not edges or any(n <= 0 for _, _, n in edges):
        raise ValueError("at least one edge and all lengths positive required")
    if rate <= 0 or rate % 8:
        raise ValueError("rate must be a positive multiple of eight")
    if not np.isfinite(kappa) or kappa <= 0:
        raise ValueError("kappa must be finite and positive")
    return _Sampler(edges, kappa, rate)
