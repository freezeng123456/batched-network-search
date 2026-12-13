# Rare misses on the connected graphs

This post hoc check uses only saved test decisions, maxima and best-visited gaps. D and L are density and equal arclength at a one-fifth first batch. C is the star-tuned comparator, equal arclength at one-half for T = 100 and identical to L for T = 200. Each row uses the same 8,192 paths per graph. No changes to the registered analysis.

On the held graph, D and L skip the winning edge on at most five interior winners per row. Those omissions carry under 6% of all loss. But 11 to 29 paths per row exceed the distance guaranteed by the fixed no-feedback list, carrying 36% to 44% of all loss. C at T = 100 exceeds it four times and these paths carry 3.6%. Whole-edge omissions can matter on the star, especially D at T = 200.

## Which paths carry the losses?

Each cell gives the count among all paths, the count among the 82 largest losses in that row, and the share of **all** loss. The top column gives those 82 paths' share. There are no ties at the cutoff. The categories overlap.

| Graph | T | Design | Top share | Skipped edge | No closer | Outside radius | Outside despite closer |
|---|---:|:---:|---:|---:|---:|---:|---:|
| star | 100 | D | 52.5% | 7 / 7 / 10.1% | 185 / 22 / 34.2% | 30 / 28 / 41.5% | 11 / 9 / 9.7% |
| star | 100 | L | 53.9% | 3 / 3 / 6.1% | 157 / 19 / 31.2% | 23 / 22 / 39.7% | 6 / 6 / 10.5% |
| star | 100 | C | 35.8% | 5 / 3 / 3.4% | 293 / 15 / 15.3% | 4 / 4 / 7.1% | 1 / 1 / 2.4% |
| star | 200 | D | 64.0% | 7 / 6 / 35.5% | 123 / 9 / 39.8% | 10 / 10 / 47.0% | 4 / 4 / 9.7% |
| star | 200 | L | 73.4% | 3 / 3 / 12.9% | 100 / 15 / 40.8% | 18 / 18 / 62.4% | 7 / 7 / 22.4% |
| star | 200 | C | 73.4% | 3 / 3 / 12.9% | 100 / 15 / 40.8% | 18 / 18 / 62.4% | 7 / 7 / 22.4% |
| held | 100 | D | 50.5% | 5 / 4 / 5.9% | 180 / 16 / 21.5% | 29 / 27 / 38.2% | 18 / 17 / 19.4% |
| held | 100 | L | 52.5% | 3 / 2 / 0.9% | 155 / 19 / 27.3% | 20 / 19 / 36.4% | 8 / 8 / 12.7% |
| held | 100 | C | 26.4% | 2 / 2 / 2.2% | 410 / 15 / 13.5% | 4 / 4 / 3.6% | 0 / 0 / 0.0% |
| held | 200 | D | 55.8% | 3 / 1 / 0.9% | 129 / 12 / 33.1% | 12 / 12 / 38.7% | 3 / 3 / 6.8% |
| held | 200 | L | 59.6% | 3 / 2 / 5.8% | 128 / 9 / 23.5% | 11 / 10 / 43.9% | 6 / 6 / 23.9% |
| held | 200 | C | 59.6% | 3 / 2 / 5.8% | 128 / 9 / 23.5% | 11 / 10 / 43.9% | 6 / 6 / 23.9% |

Count only open-edge winners for miss events. All first lists visit every vertex. Endpoint winners (2,746 star, 1,848 held) have exactly zero best-visited gap and stay in the overall means. Distances use the true maximum's edge and include both its endpoints, even if a vertex is stored under another edge. A skip means no second point on that edge. No closer includes skips and means the second batch did not reduce the initial nearest distance. A closer visit need not improve the best value. Comparisons allow 2 × 10⁻¹⁴ length units for roundoff.

For a common coverage test, take half the largest spacing on each edge in the frozen equal-arclength no-feedback list plus vertices. This bounds the distance from any location on that edge to the nearest such visit. Outside means even the nearest of all T visits exceeds that radius. The radius depends only on graph, edge and T. It ranges from 0.0268 to 0.0300 on the held graph at 100 and 0.0144 to 0.0153 at 200. This common benchmark uses 4T/5 interior points for every row, including C, whose actual second batch is smaller at T = 100.

The held graph has 2,988 interior winners on the triangular core and 3,356 on pendant edges. At T = 200 D exceeds the radius on nine core and three pendant paths, carrying 32.8% and 5.8% of all D loss. L exceeds it on four core and seven pendant paths, carrying 29.1% and 14.8%. A test confined to leaves would miss large core losses.

These are observed loss contributions, without causal interpretation or uncertainty estimates. Different designs flag different paths. Nothing here identifies why a location was missed, or estimates the net gain from reallocating visits. The distance bound alone does not bound the loss without regularity information. The final recommendation loss is a separate outcome.

The JSON stores zero-based path and edge IDs for each row's worst 82, event counts, gap shares, contributions to means and timing. Run `python -B network_tail.py` from the trial directory. Single-threaded analysis through aggregation took 2.03 CPU s and 9.40 wall s, excluding report writes.
