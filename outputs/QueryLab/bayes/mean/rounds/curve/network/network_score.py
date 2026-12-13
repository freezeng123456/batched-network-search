"""Block-paired inference for the frozen connected-network trial.

Run from the network directory.  Use --self-test for synthetic tests only.
"""
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np


BUDGETS = (100, 200)
POLICIES = ("density", "length", "tuned", "density_common", "length_common")
METRICS = ("gap", "rec", "first", "openloop")
N, BLOCK, REPS, SEED = 8192, 64, 20000, 371752


def weights(seed):
    """Row zero uses the original sample. Other rows are block multiplicities."""
    b = N // BLOCK
    draws = np.random.default_rng(seed).integers(b, size=(REPS, b))
    draws += b * np.arange(REPS)[:, None]
    out = np.ones((REPS + 1, b))
    out[1:] = np.bincount(draws.ravel(), minlength=b * REPS).reshape(REPS, b)
    return out


def divide(x, y):
    return np.divide(x, y, out=np.full_like(x, np.nan), where=y != 0)


def interval(x):
    """Do not silently drop replicates with undefined conditional means/ratios."""
    bad = int(np.count_nonzero(~np.isfinite(x[1:])))
    result = {"estimate": float(x[0]) if np.isfinite(x[0]) else None,
              "ci95": None if bad else np.quantile(x[1:], [.025, .975]).tolist()}
    if bad:
        result["undefined_replicates"] = bad
    return result


def contrast(means):
    rows = {str(t): {} for t in BUDGETS}
    averages = {}
    series = {m: means[:, i] for i, m in enumerate(METRICS)}
    series["first_minus_gap"] = series["first"] - series["gap"]
    series["openloop_minus_gap"] = series["openloop"] - series["gap"]
    for metric, arr in series.items():
        names = POLICIES[:2] if metric.startswith("openloop") else POLICIES
        is_loss = metric in METRICS
        if is_loss:
            averages[metric] = {}
        for j, t in enumerate(BUDGETS):
            rows[str(t)][metric] = {
                "means": {p: interval(arr[:, j, i]) for i, p in enumerate(names)},
                "pairs": {},
            }
        for (i, a), (k, b) in combinations(enumerate(names), 2):
            key = f"{a}/{b}"
            delta = arr[:, :, i] - arr[:, :, k]
            if is_loss:
                ratios = divide(arr[:, :, i], arr[:, :, k])
                averages[metric][key] = interval(ratios.mean(axis=1))
            for j, t in enumerate(BUDGETS):
                pair = {"difference": interval(delta[:, j])}
                if is_loss:
                    pair["ratio"] = interval(ratios[:, j])
                rows[str(t)][metric]["pairs"][key] = pair
    return {"by_budget": rows, "equal_budget_mean_ratios": averages}


def score(data, seed):
    losses = np.stack([data[m] for m in METRICS]).astype(float)
    leaf, maximum = data["leaf"], data["maximum"].astype(float)
    if (losses.shape != (4, 2, 5, N) or leaf.shape != (N,) or leaf.dtype != bool
            or maximum.shape != (N,) or not np.isfinite(maximum).all()
            or not np.isfinite(losses[:3]).all()
            or not np.isfinite(losses[3, :, :2]).all()
            or not np.isnan(losses[3, :, 2:]).all()):
        raise ValueError("Unexpected evaluation shape, outcome, leaf flag or missing value")
    # Unmeasured open-loop columns are excluded by contrast().
    losses[3, :, 2:] = 0.
    w = weights(seed)
    result = {"seed": seed, "n": N, "leaf_count": int(leaf.sum()),
              "leaf_frequency": interval(w @ leaf.reshape(-1, BLOCK).sum(axis=1) / N),
              "maximum_mean": interval(w @ maximum.reshape(-1, BLOCK).sum(axis=1) / N)}
    for label, mask in (("all", np.ones(N, bool)), ("open_edge", ~leaf)):
        # Recompute conditional denominators after each block resampling.
        sizes = w @ mask.reshape(-1, BLOCK).sum(axis=1)
        blocks = (losses * mask).reshape(-1, N // BLOCK, BLOCK).sum(axis=2)
        means = divide(w @ blocks.T, sizes[:, None]).reshape(-1, *losses.shape[:-1])
        result[label] = {"n": int(sizes[0]), **contrast(means)}
    return result


def primary(graph):
    stat = graph["all"]["equal_budget_mean_ratios"]["gap"]["density/length"]
    return {**stat, "transfer_gain": bool(stat["ci95"] and stat["ci95"][1] < 1.)}


def main():
    root = Path("records")
    graphs = {}
    for i, name in enumerate(("star", "held")):
        with np.load(root / f"eval_{name}.npz", allow_pickle=False) as data:
            graphs[name] = score(data, SEED + i)
    report = {
        "primary_held_density_over_length": primary(graphs["held"]),
        "inference": {
            "block_size": BLOCK, "replicates": REPS,
            "interval": "Paired percentile 95%, conditional on learned designs and tuning",
            "pair_order": "a/b gives mean(a)-mean(b) and mean(a)/mean(b)",
            "average": "Arithmetic mean of the two budget-specific ratios of means",
            "open_edge": "Paths with leaf flag false",
            "gains": "Positive first_minus_gap or openloop_minus_gap favors feedback",
        },
        **graphs,
    }
    (root / "contrasts.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    short = {"primary_held_density_over_length": report["primary_held_density_over_length"]}
    for name, graph in graphs.items():
        short[name] = {"leaf_frequency": graph["leaf_frequency"]["estimate"],
                       "gap": graph["all"]["equal_budget_mean_ratios"]["gap"]["density/length"],
                       "rec": graph["all"]["equal_budget_mean_ratios"]["rec"]["density/length"]}
    print(json.dumps(short, allow_nan=False))


def self_test():
    # Unequal budget scales and variable within-block leaf frequencies. The two
    # ratios move oppositely and cancel only when the budgets are resampled jointly.
    i = np.arange(N)
    x = (i // BLOCK) % 8
    leaf = i % BLOCK < 4 * x
    gap = np.ones((2, 5, N))
    gap[0, 0] = .5 + x / 16
    gap[1, 0] = 4 * (1.25 - x / 16)
    gap[1, 1] = 4.
    op = gap + .75
    op[:, 2:] = np.nan
    data = dict(gap=gap, first=gap + 1., rec=gap * 2., openloop=op,
                leaf=leaf, maximum=10. + x)
    g = score(data, SEED)
    assert primary(g) == {"estimate": .875, "ci95": [.875, .875], "transfer_gain": True}
    assert g["leaf_frequency"]["estimate"] == 14 / 64
    # Independent check via explicit indexing of whole blocks.
    indices = np.random.default_rng(SEED).integers(N // BLOCK, size=(REPS, N // BLOCK))
    for label, mask in (("all", np.ones(N, bool)), ("open_edge", ~leaf)):
        row = g[label]["by_budget"]["100"]
        den = mask.reshape(-1, BLOCK).sum(axis=1)[indices].sum(axis=1)
        num = (gap[0, 0] * mask).reshape(-1, BLOCK).sum(axis=1)[indices].sum(axis=1)
        pair = row["gap"]["pairs"]["density/length"]
        np.testing.assert_allclose(pair["ratio"]["ci95"], np.percentile(num / den, [2.5, 97.5]))
        np.testing.assert_allclose(pair["difference"]["estimate"], gap[0, 0, mask].mean() - 1.)
        for key, expected in (("first_minus_gap", 1.), ("openloop_minus_gap", .75)):
            np.testing.assert_allclose(row[key]["means"]["density"]["ci95"], [expected] * 2)
    assert interval(divide(np.ones(3), np.array([0., 1., 0.]))) == {
        "estimate": None, "ci95": None, "undefined_replicates": 1}
    json.dumps(g, allow_nan=False)
    print('{"synthetic_tests":"passed"}')


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        self_test()
    elif sys.argv[1:]:
        raise SystemExit("usage: network_score.py [--self-test]")
    else:
        main()
