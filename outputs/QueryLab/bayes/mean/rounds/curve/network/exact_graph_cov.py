"""Continuum covariance (kappa**2 + Delta_Kirchhoff)**(-3), arclength measure.

make([(v, w, n), ...], kappa) uses edge lengths n/8. Locations are rows
(edge_index, distance_from_v). matrix(x[, y]) returns raw covariance. Divide
a field by scale(), or covariance by scale()**2, for unit mean variance.
"""
import numpy as np


def _mul(a, b):
    """Multiply two order-two matrix Taylor series."""
    return (a[0] @ b[0], a[0] @ b[1] + a[1] @ b[0],
            a[0] @ b[2] + a[1] @ b[1] + a[2] @ b[0])


def _times(a, b):
    """Scalar series times a matrix series."""
    return (a[0]*b[0], a[0]*b[1] + a[1]*b[0],
            a[0]*b[2] + a[1]*b[1] + a[2]*b[0])


def _inv(a):
    u = np.linalg.inv(a[0])
    v = -u @ a[1] @ u
    return u, v, -u @ (a[1] @ v + a[2] @ u)


def _correction(r, length, k):
    # Delta spectral parameter k**2 * (1 + h). Truncate all series at h**2.
    q = k*length
    t = np.exp(-q)
    m = len(r)
    b = [np.eye(m), np.zeros((m, m)), np.zeros((m, m))]
    i = np.arange(0, m, 2)
    for bj, tj in zip(b, (t, -0.5*q*t, 0.125*q*(q+1)*t)):
        bj[i, i+1] = bj[i+1, i] = tj
    u = _inv(b)
    # Vertex Dirichlet-to-Neumann matrix. r lifts vertices to edge ends.
    flux = _times((k, k/2, -k/8), (2*u[0] - np.eye(m), 2*u[1], 2*u[2]))
    green = _inv([r.T @ f @ r for f in flux])
    p = [uj @ r for uj in u]
    vertex = _mul(_mul(p, green), [pj.T for pj in p])
    subtract = _times((0.5/k, -0.25/k, 0.1875/k), u)
    a0, a1, a2 = [(v - d)/k**4 for v, d in zip(vertex, subtract)]
    zero = np.zeros_like(a0)
    a = np.block([[a2, a1, a0], [a1, a0, zero], [a0, zero, zero]])
    return (a + a.T)*0.5


class _Graph:
    def __init__(self, edges, kappa):
        edges = list(edges)
        self.kappa = float(kappa)
        if not np.isfinite(self.kappa) or self.kappa <= 0:
            raise ValueError("kappa must be positive and finite")
        self.length = np.array([float(n)/8 for v, w, n in edges])
        if not len(edges) or not np.all(np.isfinite(self.length) & (self.length > 0)):
            raise ValueError("graph needs positive finite edge lengths")
        # Canonicalize vertex coordinates so duplicate encodings give identical rows.
        ends = [v for a, b, _ in edges for v in (a, b)]
        vertices, first = {}, {}
        r = np.zeros((len(ends), len(set(ends))))
        self._first = np.empty(len(ends), dtype=np.intp)
        for i, v in enumerate(ends):
            r[i, vertices.setdefault(v, len(vertices))] = 1.
            self._first[i] = first.setdefault(v, i)
        self._a = _correction(r, self.length, self.kappa)
        self._scale = None

    def _features(self, x):
        x = np.asarray(x, dtype=float)
        if x.ndim != 2 or x.shape[1] != 2 or not np.isfinite(x).all():
            raise ValueError("locations must be a finite (N, 2) array")
        e = x[:, 0].astype(np.intp)
        if np.any((e != x[:, 0]) | (e < 0) | (e >= len(self.length))):
            raise ValueError("invalid edge index")
        s, length = x[:, 1], self.length[e]
        if np.any((s < -1e-14) | (s > length + 1e-14)):
            raise ValueError("location outside edge")
        at_vertex = (s <= 0) | (s >= length)
        if at_vertex.any():
            idx = self._first[2*e[at_vertex] + (s[at_vertex] > 0)]
            s = s.copy()
            e[at_vertex] = idx // 2
            length = self.length[e]
            s[at_vertex] = (idx % 2)*length[at_vertex]
        q = self.kappa * np.column_stack((s, length-s))
        t = np.exp(-q)
        m = 2*len(self.length)
        h = np.zeros((len(e), 3*m))
        rows = np.arange(len(e))[:, None]
        cols = 2*e[:, None] + np.array([0, 1])
        h[rows, cols] = t
        h[rows, cols+m] = -0.5*q*t
        h[rows, cols+2*m] = 0.125*q*(q+1)*t
        return e, s, h

    def matrix(self, x, y=None):
        """Raw covariance. x and optional y are (N,2) arrays of locations."""
        e, s, h = self._features(x)
        f, t, g = (e, s, h) if y is None else self._features(y)
        out = (h @ self._a) @ g.T if len(e) <= len(f) else h @ (g @ self._a).T
        i, j = np.nonzero(e[:, None] == f[None, :])
        q = self.kappa * np.abs(s[i] - t[j])
        out[i, j] += np.exp(-q) * (q*(q+3) + 3) / (16*self.kappa**5)
        if y is None:
            return (out + out.T)*0.5
        return out

    def scale(self):
        """Square root of arclength average of the raw diagonal variance."""
        if self._scale is None:
            # Integrate in pieces with kappa*length <= 12 for uniform accuracy.
            u, w = np.polynomial.legendre.leggauss(24)
            n = np.maximum(1, np.ceil(self.kappa*self.length/12).astype(int))
            side = self.length/n
            e = np.repeat(np.arange(len(n)), n)
            begin = side[e]*(np.arange(len(e)) - (np.cumsum(n)-n)[e])
            s = begin[:, None] + side[e, None]*(u+1)*0.5
            x = np.column_stack((np.repeat(e, len(u)), s.ravel()))
            h = self._features(x)[2]
            diagonal = np.einsum("ij,ij->i", h @ self._a, h)
            diagonal += 3/(16*self.kappa**5)
            integral = side[e] @ (diagonal.reshape(s.shape) @ w) * 0.5
            self._scale = float(np.sqrt(integral/self.length.sum()))
        return self._scale


def make(edges, kappa=7.0):
    """Build a reusable continuum covariance evaluator. Edge lengths are n/8."""
    return _Graph(edges, kappa)
