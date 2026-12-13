"""Post hoc geometry audit using only the frozen network files. No simulation."""
import os, time
cpu, wall = time.process_time(), time.perf_counter()
for variable in ('VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
                 'BLIS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[variable] = '1'

from pathlib import Path
import json
import numpy as np

HERE = Path(__file__).resolve().parent
NET = HERE
REC = NET / 'records'
TOL = 2e-14  # length units, more than roundoff from concatenation
BUDGETS = [100, 200]


def edge_lists(first, lengths):
    for edge, length in enumerate(lengths):
        interior = first[first[:, 0] == edge, 1]
        assert np.all((interior > 0) & (interior < length))
        yield np.sort(np.r_[0., interior, length])


def describe(pathmask, gap, tail):
    mask = pathmask & tail
    return dict(paths=int(pathmask.sum()), mean_contribution=float(gap[pathmask].sum()/len(gap)),
                gap_share=float(gap[pathmask].sum()/gap.sum()), tail_paths=int(mask.sum()),
                tail_gap_share=float(gap[mask].sum()/gap[tail].sum()))


def assess(name):
    edges = ([[0,i,8] for i in range(1,6)] if name == 'star'
             else json.loads((NET / 'held_graph.json').read_text())['edges'])
    lengths = np.array([length/8. for a,b,length in edges])
    start = np.r_[0., lengths.cumsum()]
    degree = np.bincount([u for a,b,_ in edges for u in [a,b]])
    plans = json.loads((REC / f'{name}_designs.json').read_text())
    vertices = {}
    for j,(a,b,n) in enumerate(edges):
        vertices.setdefault(a, (j,0.))
        vertices.setdefault(b, (j,n/8.))
    vertex_array = np.array([vertices[v] for v in sorted(vertices)])
    with np.load(REC / f'eval_{name}.npz') as results:
        gaps, initial = results['gap'], results['first']
        edge, x = results['location'].T
        edge = edge.astype(int)
        interior = ~results['leaf']
    assert np.array_equal(interior, (x > 0) & (x < lengths[edge]))
    assert len(x) == 8192 and np.all(gaps[:,:,~interior] == 0)
    assert np.all(gaps >= 0) and np.all(gaps <= initial + 1e-12)
    pendant = np.array([min(degree[u],degree[v]) == 1 for u,v,l in edges])[edge]
    n_tail = int(np.ceil(.01 * len(edge)))
    rows = []
    details = dict(endpoint_winners=int((~interior).sum()), open_winners=int(interior.sum()),
                   pendant_open_winners=int((pendant & interior).sum()), rows=rows)
    with np.load(REC / f'lists_{name}.npz') as saved:
        for t,T in enumerate(BUDGETS):
            baseline = np.array(plans['no_feedback'][t])
            assert len(baseline) == T - T//5
            radius = np.array([np.diff(z).max()*.5 for z in edge_lists(baseline, lengths)])
            for i,policy in enumerate('DLC'):
                key = str((t,*plans['plans'][t][i]))
                first = np.array(plans['first'][key])
                assert np.array_equal(first[:len(vertices)], vertex_array)
                second = saved[key]
                assert second.shape == (len(edge), T-len(first))
                assert np.all(np.diff(second,axis=1) >= 0)
                assert np.all((second > 0) & (second < start[-1]))
                for s in start[1:-1]:
                    assert not np.any(second == s), 'shared endpoint in second list'
                # Endpoints are already visited regardless of stored incident edge.
                d1 = np.empty(len(x))
                for j,z in enumerate(edge_lists(first[len(vertices):], lengths)):
                    ix = edge == j
                    d1[ix] = abs(x[ix,None]-z).min(axis=1)
                rel = second - start[edge,None]
                on_edge = (rel > 0) & (rel < lengths[edge,None])
                k2 = on_edge.sum(axis=1)
                d2 = np.where(on_edge, abs(rel - x[:,None]), np.inf).min(axis=1)
                nearest = np.minimum(d1,d2)
                assert np.all(nearest[~interior] == 0)
                gap = gaps[t,i]
                order = np.argsort(-gap, kind='stable')
                tail = np.zeros_like(interior)
                tail[order[:n_tail]] = True
                assert np.all(interior[tail]) and gap[tail].min() > gap[~tail].max()
                zero = interior & (k2 == 0)
                no_closer = interior & (d2 >= d1 - TOL)
                assert np.all(no_closer[zero])
                missed = interior & (nearest > radius[edge] + TOL)
                masks = dict(worse_1pct=tail, skipped=zero, no_closer=no_closer,
                             revisited_no_closer=no_closer & ~zero, closer=interior & ~no_closer,
                             outside_radius=missed, outside_radius_despite_closer=missed & ~no_closer,
                             inside_radius=interior & ~missed, open_pendant=interior & pendant,
                             open_core=interior & ~pendant, no_value_gain=interior & (gap == initial[t,i]))
                info = {k:describe(m,gap,tail) for k,m in masks.items()}
                for group in ('open_core','open_pendant'):
                    info[group]['skipped'] = describe(masks[group] & zero,gap,tail)
                    info[group]['no_closer'] = describe(masks[group] & no_closer,gap,tail)
                    info[group]['outside_radius'] = describe(masks[group] & missed,gap,tail)
                worst = [dict(path=int(j), edge=int(edge[j]), gap=float(gap[j]),
                              count_second=int(k2[j]), initial_distance=float(d1[j]),
                              final_distance=float(nearest[j]), skipped=bool(zero[j]),
                              no_closer=bool(no_closer[j]), outside_radius=bool(missed[j]))
                         for j in order[:n_tail]]
                entry = dict(T=T,policy=policy,key=key,radii=radius.tolist(),
                             gap=float(gap.mean()),stats=info,worst=worst)
                rows.append(entry)
                cols = ['worse_1pct','skipped','no_closer','outside_radius',
                        'outside_radius_despite_closer','open_pendant','no_value_gain']
                print(name,T,policy,*(f"{info[k]['paths']}/{info[k]['tail_paths']}/{100*info[k]['gap_share']:.1f}%" for k in cols))
            if T == 200:
                assert rows[-1]['key'] == rows[-2]['key']
                assert np.array_equal(gaps[t,1], gaps[t,2])
    return details


if __name__ == '__main__':
    data = {label:assess(label) for label in ('star','held')}
    data.update(timing={'cpu_s':time.process_time()-cpu,'wall_s':time.perf_counter()-wall})
    print(data['timing'])
    (REC/'network_tail.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')


def render(data):
    lines = [
        "# Rare misses on the connected graphs",
        "",
        "This post hoc check uses only saved test decisions, maxima and best-visited gaps. D and L are density and equal arclength at a one-fifth first batch. C is the star-tuned comparator, equal arclength at one-half for T = 100 and identical to L for T = 200. Each row uses the same 8,192 paths per graph. No changes to the registered analysis.",
        "",
        "On the held graph, D and L skip the winning edge on at most five interior winners per row. Those omissions carry under 6% of all loss. But 11 to 29 paths per row exceed the distance guaranteed by the fixed no-feedback list, carrying 36% to 44% of all loss. C at T = 100 exceeds it four times and these paths carry 3.6%. Whole-edge omissions can matter on the star, especially D at T = 200.",
        "",
        "## Which paths carry the losses?",
        "",
        "Each cell gives the count among all paths, the count among the 82 largest losses in that row, and the share of **all** loss. The top column gives those 82 paths' share. There are no ties at the cutoff. The categories overlap.",
        "",
        "| Graph | T | Design | Top share | Skipped edge | No closer | Outside radius | Outside despite closer |",
        "|---|---:|:---:|---:|---:|---:|---:|---:|"
    ]
    for name in ('star', 'held'):
        for row in data[name]['rows']:
            z = row['stats']
            cells = []
            for k in ('skipped','no_closer','outside_radius','outside_radius_despite_closer'):
                v = z[k]
                cells.append(f"{v['paths']} / {v['tail_paths']} / {100*v['gap_share']:.1f}%")
            lines.append(f"| {name} | {row['T']} | {row['policy']} | {100*z['worse_1pct']['gap_share']:.1f}% | " + ' | '.join(cells) + ' |')
    lines.extend([
        "",
        "Count only open-edge winners for miss events. All first lists visit every vertex. Endpoint winners (2,746 star, 1,848 held) have exactly zero best-visited gap and stay in the overall means. Distances use the true maximum's edge and include both its endpoints, even if a vertex is stored under another edge. A skip means no second point on that edge. No closer includes skips and means the second batch did not reduce the initial nearest distance. A closer visit need not improve the best value. Comparisons allow 2 × 10⁻¹⁴ length units for roundoff.",
        "",
        "For a common coverage test, take half the largest spacing on each edge in the frozen equal-arclength no-feedback list plus vertices. This bounds the distance from any location on that edge to the nearest such visit. Outside means even the nearest of all T visits exceeds that radius. The radius depends only on graph, edge and T. It ranges from 0.0268 to 0.0300 on the held graph at 100 and 0.0144 to 0.0153 at 200. This common benchmark uses 4T/5 interior points for every row, including C, whose actual second batch is smaller at T = 100.",
        "",
        "The held graph has 2,988 interior winners on the triangular core and 3,356 on pendant edges. At T = 200 D exceeds the radius on nine core and three pendant paths, carrying 32.8% and 5.8% of all D loss. L exceeds it on four core and seven pendant paths, carrying 29.1% and 14.8%. A test confined to leaves would miss large core losses.",
        "",
        "These are observed loss contributions, without causal interpretation or uncertainty estimates. Different designs flag different paths. Nothing here identifies why a location was missed, or estimates the net gain from reallocating visits. The distance bound alone does not bound the loss without regularity information. The final recommendation loss is a separate outcome.",
        "",
        "The JSON stores zero-based path and edge IDs for each row's worst 82, event counts, gap shares, contributions to means and timing. Run `work/venv/bin/python -B work/network_tail.py` from the workspace root. Single-threaded analysis through aggregation took %.2f CPU s and %.2f wall s, excluding report writes." % (data['timing']['cpu_s'],data['timing']['wall_s'])
    ])
    (HERE/'network_tail.md').write_text('\n'.join(lines)+'\n')


if __name__ == '__main__':
    render(data)
