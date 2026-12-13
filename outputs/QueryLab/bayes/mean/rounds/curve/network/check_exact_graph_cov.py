"""Independent eigenfunction checks and rough timings. No trial inputs or draws."""
from time import perf_counter
import numpy as np
from exact_graph_cov import make


def reference(arm, coord, m, L, k, n_modes=2048):
    # Orthogonal arm decomposition. One Neumann-Neumann channel, m-1
    # Dirichlet-Neumann channels. Traces include multiplicity.
    n = np.arange(n_modes)
    p, q = np.pi*n/L, np.pi*(n+0.5)/L
    wn, wd = (k*k+p*p)**-3, (k*k+q*q)**-3
    cn = np.cos(coord[:, None] * p) * np.sqrt(2*wn/L)
    cn[:, 0] /= np.sqrt(2)
    sd = np.sin(coord[:, None] * q) * np.sqrt(2*wd/L)
    km = (cn @ cn.T)/m + ((arm[:, None] == arm) - 1/m) * (sd @ sd.T)
    scale = np.sqrt((wn.sum() + (m-1)*wd.sum())/(m*L))
    return km, scale


def check(m, n, k=7., split=False, reverse=False):
    L = n/8
    if split:
        assert m == 1 and n == 8
        edges = [(0, 1, 1), (1, 2, 4), (3, 2, 3)]
    else:
        edges = [(i, 0, n) if reverse and i % 2 else (0, i, n) for i in range(1, m+1)]
    model = make(edges, k)
    locations, coords, arms = [], [], []
    for e, (v, w, l) in enumerate(edges):
        s = (l/8)*np.r_[np.linspace(0, 1, 34), 1e-11, 1-1e-10]
        locations.extend((e, z) for z in s)
        if split:
            coords.extend([s, 1/8+s, 1-s][e])
            arms.extend([0]*len(s))
        else:
            coords.extend(s if v == 0 else L-s)
            arms.extend([e]*len(s))
    x = np.array(locations)
    expected, scale = reference(np.array(arms), np.array(coords), m, L, k)
    actual = model.matrix(x)
    cross = model.matrix(x[::2], x[1::3])
    err = np.max(np.abs(actual-expected))/scale**2
    cross_err = np.max(np.abs(cross-expected[::2, 1::3]))/scale**2
    scale_err = abs(model.scale()/scale-1)
    trace = actual.diagonal().mean()
    min_eig = np.linalg.eigvalsh(actual)[0]/trace
    print(f'{m=} {L=} {split=} {reverse=} scale={model.scale():.16g} '
          f'err={err:.3g} cross={cross_err:.3g} scale_err={scale_err:.3g} min_eig/avg={min_eig:.3g}')
    assert max(err, cross_err, scale_err) < 1e-12 and min_eig > -1e-12
    assert np.array_equal(actual, actual.T)


def bench():
    model = make([(0, i+1, 8) for i in range(5)])
    for n in [100, 200, 350]:
        x = np.column_stack((np.arange(n) % 5, np.arange(n)/n))
        model.matrix(x)
        times = []
        for _ in range(5):
            start = perf_counter()
            for _ in range(30):
                model.matrix(x)
            times.append((perf_counter()-start)*1e3/30)
        print(f'{n=} median_ms={np.median(times):.3f}')


if __name__ == '__main__':
    check(1, 8)
    check(1, 8, split=True)
    check(5, 8)
    check(5, 8, reverse=True)
    check(5, 1)
    check(5, 16)
    bench()
