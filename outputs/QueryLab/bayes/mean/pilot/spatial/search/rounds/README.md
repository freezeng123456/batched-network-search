# Matched study 12 · Can three batches beat two?

**Both systems solved the problem.** A fresh assessor gave each 4/4 for correctness and 4/4 for further consequences. Both authors independently reduced the stationary field to a five-vertex decision problem and obtained a strict gap for every positive correlation parameter. Each also showed that five batches attain the first-order value of unlimited feedback in this particular family.

[Question](question.md) · [Frozen rules](rules.md) · [Blind assessment](assessment.md) · [A](A.md) · [B](B.md)

The question was new to both systems. The coordinator supplied the layout and the scale of interest without a proposed solution. Neither received a proof from the other. The same default model, word limits and tool-call ceilings applied to both. Drafts were locked before review. The order in this table reveals the assignment after assessment.

| System | Draft words | Inserted or replaced | Final words | Draft + review calls | Result |
|---|---:|---:|---:|---:|---|
| A · solo and self-review | 1,322 | 610 | 1,882 | 2 + 3 | Pass |
| B · proposer and fresh critic | 1,141 | 815 | 1,789 | 4 + 3 | Pass |

Both drafts started around 03:56 Shanghai time on 13 December. The files were last written at 03:58:21 and 03:58:36 and locked at 03:59:00. Final files were last written at 03:59:46 and 04:00:37. The assessment started after both final files were hashed at 04:01. These are scheduling observations. Tool counts are self-reported and hidden inference costs are unavailable. The systems have matched ceilings and different realized costs. This comparison yields no workflow ranking. The binary success criterion and point totals have reached their ceiling again.

A used a conditional mean credit argument with a convexity bound. B used continuation values to bound the random total credit. The latter approach also supports comparison of gap distributions. The [separate derivation](../BLOCKS.md) uses the conditional law of unvisited scores, and a [path exchange argument](../line_gap.md) extends strictness to every fixed round count on sufficiently long groups. The [threshold policy](../THRESHOLDS.md) gives an explicit percentage improvement. These extensions were not credited to the submissions.

Assignment commitment (archived path `records/assignment.sha256`) · Revealed key (archived path `records/key.txt`) · Original lock (archived path `records/lock.sha256`) · Draft hashes (archived path `records/drafts.sha256`) · Final hashes (archived path `records/submissions.sha256`) · Cost calculation (archived path `records/cost.py`)

From this directory check the four manifests with `shasum -a 256 -c records/{lock,assignment,drafts,submissions}.sha256` and use `python3 records/cost.py` for word counts. The four manifests list the frozen design, assignment, drafts and submissions.
