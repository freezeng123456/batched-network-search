"""Quintic Hermite scores from exact_graph_draw jets, in arclength units."""

import numpy as np


def _coeff(a, b, h):
    f0, d0, q0 = np.moveaxis(a, -1, 0)
    f1, d1, q1 = np.moveaxis(b, -1, 0)
    p, r = d0 * h, d1 * h
    q, s = q0 * (h * h * .5), q1 * (h * h * .5)
    df = f1 - f0
    return (f0, p, q, 10*df - 6*p - 4*r - 3*q + s,
            -15*df + 8*p + 7*r + 3*q - 2*s,
            6*df - 3*(p + r) - q + s)


def _value(c, t):
    y, p, q, a, b, d = c
    return y + t * (p + t * (q + t * (a + t * (b + t * d))))


def evaluate(paths, rate, loc):
    """Evaluate [edge, distance] locations shared (count,2) or per draw (m,count,2)."""
    m = paths[0].shape[0]
    loc = np.asarray(loc, dtype=float)
    if (loc.ndim not in (2, 3) or loc.shape[-1] != 2 or
            (loc.ndim == 3 and loc.shape[0] != m)):
        raise ValueError("expected (count, 2) or (m, count, 2) locations")
    edge = loc[..., 0]
    grid = loc[..., 1] * rate
    if not (np.isfinite(loc).all() and np.all(edge == np.floor(edge))
            and np.all((0 <= edge) & (edge < len(paths)))):
        raise ValueError("expected finite locations with valid zero-based edge indices")
    result = np.empty((m, loc.shape[-2]), dtype=float)
    h = 1. / rate
    for k, jet in enumerate(paths):
        hit = np.nonzero(edge == k)
        x = grid[hit]
        if not x.size:
            continue
        n = jet.shape[1] - 1
        if x.min() < -1e-9 or x.max() > n + 1e-9:
            raise ValueError("distance outside edge")
        x = np.clip(x, 0., n)
        i = np.minimum(x.astype(np.intp), n - 1)
        t = x - i
        rows = slice(None) if loc.ndim == 2 else hit[0]
        a, b = jet[rows, i], jet[rows, i + 1]
        y = _value(_coeff(a, b, h), t)
        result[rows, hit[-1]] = np.where(t == 1., b[..., 0], y)
    return result


def _interior(a, b, h):
    """Return candidate row, normalized in-cell coordinate, value and -curvature."""
    coef = _coeff(a, b, h)
    _, p, q, c, d, e = coef
    # Quartic derivative in Bernstein form. One + to - sign variation
    # implies exactly one interior root by Descartes with x=t/(1-t).
    r = b[:, 1] * h
    s = b[:, 2] * (.5 * h * h)
    w = np.stack([p, p + .5*q, 5*(b[:, 0] - a[:, 0]) - 2*(p+r) + .5*(s-q),
                  r - .5*s, r], axis=1)
    positive = w > 0.
    negative = w < 0.
    mixed = positive.any(axis=1) & negative.any(axis=1)
    one = mixed & (4 - positive[:, ::-1].argmax(1) < negative.argmax(1))
    idx = np.flatnonzero(one)
    if len(idx):
        u, v, w2, x, y = w[idx].T
        lo, hi = np.zeros(len(idx)), np.ones(len(idx))
        for _ in range(38):
            t = .5 * (lo + hi)
            z = 1. - t
            g = ((u*z + 4*v*t)*z + 6*w2*t*t)*z*z + (4*x*z + y*t)*t*t*t
            lo = np.where(g > 0., t, lo)
            hi = np.where(g > 0., hi, t)
        t = .5 * (lo + hi)
    else:
        t = np.empty(0)

    # Multiple sign changes are uncommon on fine grids. Include all real
    # interior roots, with a small imaginary tolerance for repeated roots.
    extra_i, extra_t = [], []
    for j in np.flatnonzero(mixed & ~one):
        roots = np.roots([5*e[j], 4*d[j], 3*c[j], 2*q[j], p[j]])
        for root in roots:
            if abs(root.imag) < 1e-6 and 0. < root.real < 1.:
                extra_i.append(j)
                extra_t.append(root.real)
    if extra_i:
        idx = np.concatenate([idx, extra_i])
        t = np.concatenate([t, extra_t])
    y = _value([v[idx] for v in coef], t)
    curv = -(2*q[idx] + t*(6*c[idx] + t*(12*d[idx] + 20*e[idx]*t))) / (h*h)
    return idx, t, y, curv


def peak(paths, rate):
    """Return per-path arrays (maximum, edge, distance, negative second derivative).

    Grid knots, including exact leaf endpoints, win ties against interior roots.
    At shared vertices the first edge in input order wins.
    """
    h = 1. / rate
    m = paths[0].shape[0]
    rows = np.arange(m)
    best = np.full(m, -np.inf)
    edge = np.empty(m, dtype=np.intp)
    distance = np.empty(m)
    curvature = np.empty(m)
    for k, jet in enumerate(paths):
        i = jet[..., 0].argmax(axis=1)
        y = jet[rows, i, 0]
        win = y > best
        best[win] = y[win]
        edge[win] = k
        distance[win] = i[win] / rate
        curvature[win] = -jet[rows[win], i[win], 2]

    # The maximum is no larger than the greatest of six Bernstein controls.
    # Only the four inner controls can exceed the best knot.
    batches = []
    for k, jet in enumerate(paths):
        y, d, q = np.moveaxis(jet, -1, 0)
        u, v = d * (.2*h), q * (.05*h*h)
        valid = y[:, :-1] + u[:, :-1] > best[:, None]
        valid |= y[:, 1:] - u[:, 1:] > best[:, None]
        valid |= y[:, :-1] + (2*u[:, :-1] + v[:, :-1]) > best[:, None]
        valid |= y[:, 1:] + (v[:, 1:] - 2*u[:, 1:]) > best[:, None]
        j, i = np.nonzero(valid)
        if len(j):
            batches.append((j, np.full_like(j, k), i, jet[j, i], jet[j, i + 1]))
    if batches:
        j, k, i, a, b = (np.concatenate(x) for x in zip(*batches))
        idx, t, value, curv = _interior(a, b, h)
        j = j[idx]
        candidates = np.full(m, -np.inf)
        np.maximum.at(candidates, j, value)
        hit = (value == candidates[j]) & (value > best[j])
        choice = np.full(m, len(idx), dtype=np.intp)
        np.minimum.at(choice, j[hit], np.flatnonzero(hit))
        win = choice < len(idx)
        pos = choice[win]
        cell = idx[pos]
        best[win] = value[pos]
        edge[win] = k[cell]
        distance[win] = (i[cell] + t[pos]) / rate
        curvature[win] = curv[pos]
    return best, edge, distance, curvature


