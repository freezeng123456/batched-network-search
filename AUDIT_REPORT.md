# Code & Mathematical Proof Audit — `batched-network-search`

**Audit Date:** 2026-12-13  
**Target Journals Assessed:** *Annals of Statistics* / JMLR / COLT (Theory); JCP (Network Experiments)  
**Overall Verdict:** **Theory (Torus/Manifold Rates) Has Publishable Potential in Statistics/ML; Network Study Fails JCP Bar**

## 1. Automated Integrity & Verification Checks
- `shasum -a 256 -c RESEARCH.sha256`: **PASS**
- Python syntax (`py_compile`, 24 files) & C syntax (`clang -fsyntax-only`, 1 file): **PASS**

## 2. Mathematical & Experimental Audit (`rounds/README.md`, `rounds/curve/network/README.md`)
- **Strengths (Theory):** The batch-count rate recurrence $a_j = \min\{\frac{\nu-1}{2\nu}, \frac{(\nu-1)(1+da_{j-1})}{2\nu+d}\}$ giving $T^{-1} \to T^{-10/7} \to T^{-8/5}$ on the 2D torus for Matérn $\nu=2.5$ (and $T^{-2} \to T^{-5/2} \to T^{-13/5}$ on metric graphs) is clean and directly extends Kim–Sanz-Alonso–Yang (`arXiv:2210.10962`).
- **Fatal JCP Weaknesses:**
  1. **Best-Visited vs. Final Recommendation Gap:** All theoretical rates bound the *best true value visited* (unobservable during noisy search), NOT the actually recommended point. On the held-out graph, changing initial allocation cut best-visit loss by 46%, while recommendation loss barely moved (`0.6%`; `D/L` ratio `1.003`).
  2. **Negative Empirical Result for Proposed Design:** The learned inverse-curvature sampling density **underperformed** simple equal arclength spacing on both the held-out asymmetric graph (`1.133`, 95% CI `0.897–1.491`) and the 5-arm star (`1.316`, 95% CI `1.051–1.668`), while costing 14–22 CPU seconds of prior training.
  3. **Sensitivity to Decision Grid:** Refining the decision grid from 64 to 128 intervals/unit flipped the sign of the subset ratio on the asymmetric graph (`0.737 -> 0.695` vs full-sample `1.133`), showing finite-sample instability.

## 3. Code Audit
- Missing root `requirements.txt` and unified `verify.py`; C helper (`bilinear.c`) uses macOS `-dynamiclib` flag by default.

## 4. Actionable Recommendations
1. **Split the work:** Develop the torus/manifold/metric-graph batch-rate theory as a standalone *Statistics / Learning Theory* paper (and explicitly address recommendation error vs. best-visit error).
2. Do **not** submit the current negative network heuristic to JCP unless a genuinely better finite-budget recommendation algorithm is demonstrated on a real physical network inverse problem.
