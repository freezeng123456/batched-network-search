"""Read-only replay of the finite five-site experiment, separate from trial code.
From the workspace root, run work/venv/bin/python -I -B work/visit_replay.py
"""
from pathlib import Path
from hashlib import sha256
from decimal import Decimal
from statistics import NormalDist
from math import sqrt, fsum
from time import process_time
import sys
import json

import numpy as np
import scipy
from scipy.special import ndtri, ndtr

WORK = Path(__file__).resolve().parent
ROOT = WORK.parent / 'outputs/QueryLab/bayes/mean/pilot/spatial/search/finite'
RECORD = ROOT / 'records'
MANIFESTS = {
    'lock': '56ae3cdb05d234212ae1a7b793a4e479a8cee719e0a2d9e5f9e31ef3a6e0375d',
    'results': '2e445c329243cd19d8754db0f970f48ca0f733cd137714e7f300881d696d5f60',
}
POLICIES = ('One', 'Two', 'Three', 'Hidden', 'Exceed')
KS = (256, 4096)
N = 16384
BATCH = 64  # archived action digests span this many replicates
Z = NormalDist().inv_cdf(0.995)


def verify():
    checked = {}
    for key, expected in MANIFESTS.items():
        data = (RECORD / (key + '.sha256')).read_bytes()
        assert sha256(data).hexdigest() == expected
        for line in data.decode().splitlines():
            h, name = line.split()
            assert name not in checked and sha256((ROOT / name).read_bytes()).hexdigest() == h
            checked[name] = h
    assert len(checked) == 8
    return checked


def replay(seed, panel, k):
    st = process_time()
    with np.load(RECORD / f'k{k}.npz', allow_pickle=False) as archive:
        scores, hashes = archive['scores'], archive['hashes']
    assert scores.shape == (N, 6) and hashes.shape == (N // BATCH, 5)
    streams = [np.random.Generator(np.random.PCG64(
        np.random.SeedSequence(seed, spawn_key=(panel, i)))) for i in range(2)]
    h = 2 * round(Decimal('0.736277783923') * k / 2)
    g = round(Decimal('0.667237391394') * k)
    m = round(Decimal('0.213565185073') * g)
    last = k - g - 2 * m
    assert 0 < last <= 2*m and 0 < m <= g <= h < k and (k-h)%2 == 0
    b = float(ndtri(1 - 1 / k))  # reproduce exact AR parameter
    assert abs(b - NormalDist().inv_cdf(1 - 1/k)) < 1e-14
    rho = sqrt(2) / b
    scale = sqrt(1 - rho**2)
    centers = np.arange(2, 5*k, 5, dtype=np.int32)
    rr = np.arange(BATCH)[:, None]
    all_center = np.tile(centers, (BATCH, 1))
    # Even on the last branch of a policy, expose a reading by querying its site ID.
    paths = np.arange(BATCH)[:, None] * k
    achieved = np.empty_like(scores)
    digest = {name: 0 for name in POLICIES}
    hits = {name: 0 for name in POLICIES}
    exceed_outcomes = {'near': 0, 'far': 0, 'fresh': 0}
    for block in range(N // BATCH):
        ii = slice(block*BATCH, (block+1)*BATCH)
        x = streams[0].standard_normal(BATCH*k*5).reshape(-1,5).T.copy()
        x[1:] *= scale
        for prev, following in zip(x, x[1:]):
            following += rho * prev
        errors = streams[1].standard_normal(BATCH*k*3).reshape(-1,3)
        field = x.T.copy().reshape(BATCH, 5*k)
        winner = field.argmax(axis=1)
        achieved[ii, 0] = field[rr[:, 0], winner]

        def read(sites):
            groups, pos = np.divmod(sites, 5)
            assert 1 <= pos.min() <= pos.max() <= 3
            return field[rr, sites] + errors[paths+groups, pos-1]

        def check(name, actions):
            j = POLICIES.index(name)
            assert actions.shape == (BATCH, k)
            catalog = np.sort(actions, axis=1).astype('<i4')
            assert catalog.min() >= 0 and catalog.max() < 5*k
            assert np.all(catalog[:, 1:] > catalog[:, :-1]), (k, block, name, 'duplicates')
            hsh = sha256(catalog.tobytes(order='C')).hexdigest()
            assert hsh == hashes[block, j], (k, block, name, hsh, hashes[block, j])
            digest[name] += 1
            found = np.any(catalog == winner[:, None], axis=1)
            hits[name] += int(found.sum())
            achieved[ii, j+1] = np.max(field[rr, catalog], axis=1)
            assert np.array_equal(found, achieved[ii, j+1] == achieved[ii, 0])

        check('One', all_center)
        first = all_center[:, :h]
        center_reading = read(first)
        ordered = np.argsort(-center_reading, axis=1, kind='stable')
        top = centers[ordered[:, :(k-h)//2]]
        check('Two', np.column_stack((first, top-1, top+1)))

        # Rank all g measured centers. Keep exposed sides in center-score order.
        starter = all_center[:, :g]
        finalists = centers[np.argsort(-read(starter), axis=1, kind='stable')[:, :m]]
        middle = np.repeat(finalists, 2, axis=1)
        steps = np.tile(np.array([-1,1], dtype=np.int32), m)
        inner = middle + steps
        prefix = np.column_stack((starter, inner))
        outer = inner + steps
        # Construct Hidden before revealing any neighbor.
        check('Hidden', np.column_stack((prefix, outer[:, :last])))
        order = np.argsort(-read(inner), axis=1, kind='stable')
        check('Three', np.column_stack((prefix, outer[rr, order[:, :last]])))

        # Rank individual sites directly, including *all* fresh groups. Compute
        # posterior probabilities, using catalog order for all probability ties.
        p = np.full((BATCH, k, 5), 1 / k)
        p[:, :h, 2] = -1
        for d in [1, 2]:
            cov = rho ** d
            tail = ndtr((cov*center_reading - 2*b) / sqrt(4 - 2*cov**2))
            p[:, :h, 2-d] = tail
            p[:, :h, 2+d] = tail
        ranking = np.argsort(-p.reshape(BATCH, 5*k), axis=1, kind='stable')
        extras = ranking[:, :k-h]
        old = extras < 5*h
        exceed_outcomes['fresh'] += int((~old).sum())
        for d, key in [(1, 'near'), (2, 'far')]:
            exceed_outcomes[key] += int((old & (abs((extras%5)-2) == d)).sum())
        check('Exceed', np.column_stack((first, extras)))
        assert np.array_equal(achieved[ii].view('u8'), scores[ii].view('u8')), (k, block, 'score')
    assert sum(exceed_outcomes.values()) == (k-h)*N
    return achieved, hits, dict(h=h, g=g, m=m, last=last, b=b, rho=rho,
        hashes_verified=digest, exact_scores=achieved.size, winner_hits=hits,
        exceed_extras=exceed_outcomes, process_seconds=process_time()-st)


def mean(a):
    return fsum(a)/len(a)


def contrast(panels):
    means = [mean(v) for v in panels]
    center = mean(means)
    se2 = fsum(fsum((v-m)**2) / (len(v)-1)/len(v)
               for v, m in zip(panels, means)) / len(panels)**2
    half = Z * sqrt(se2)
    return [center, center-half, center+half]


def summarize(panels, hits):
    report = {}
    ds = {name: [] for name in POLICIES}
    for k, a in panels.items():
        row = report[str(k)] = {}
        for j, name in enumerate(POLICIES, start=1):
            gap = a[:, 0] - a[:, j]
            assert min(gap) >= 0
            # The shared global benchmark cancels in paired comparisons.
            d = a[:, j] - a[:, 3]
            ds[name].append(d)
            row[name] = dict(mean=mean(gap), rms=sqrt(mean(gap**2)),
                hit=hits[k][name]/N, paired=contrast([d]),
                scaled=NormalDist().inv_cdf(1 - 1/k)*mean(d))
    both = report['paired'] = {n: contrast(v) for n, v in ds.items()}
    report['primary_pass'] = both['Two'][-1] < 0
    report['secondary_pass'] = report['primary_pass'] and both['Hidden'][-1] < 0
    return report


def compare(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            yield from compare(a[k], b[k])
    elif isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            yield from compare(x, y)
    elif isinstance(a, bool):
        assert a is b
    else:
        assert abs(a-b) < 1e-13
        yield abs(a-b)


def main():
    verified = verify()
    seed = int((RECORD/'seed.txt').read_text().strip(), 16)
    panels, hits, details = {}, {}, {}
    for i, k in enumerate(KS):
        panels[k], hits[k], details[k] = replay(seed, i, k)
        print(k, details[k], flush=True)
    summary = summarize(panels, hits)
    eps = list(compare(summary, json.loads((RECORD / 'summary.json').read_text())))
    assert verify() == verified
    result = dict(manifests_sha256=MANIFESTS, before_and_after=verified, replay=details,
        total_action_digests=sum(sum(v['hashes_verified'].values()) for v in details.values()),
        total_scores=sum(v['exact_scores'] for v in details.values()),
        numeric_fields=len(eps), max_abs_discrepancy=max(eps), summary=summary,
        versions=dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__))
    (WORK/'visit_replay.json').write_text(json.dumps(result, indent=2)+'\n')
    print('All checks passed', len(eps), max(eps))


if __name__ == '__main__':
    main()
