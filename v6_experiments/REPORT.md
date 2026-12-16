# batched-network-search — v6.1 验收与基线对比报告

## 1. 验收范围与冻结约束

- **算法冻结**：未修改 `v6_experiments/improved_algo.py`、`v5_experiments/` 及仓库根目录原有代码。
- **门槛冻结**：完整保留 `v6_experiments/benchmark.py` 原有全部冻结断言条件与数值门槛，改为非中止记录模式，完整写入 `v6_experiments/results.json`。
- **运行环境**：单线程 BLAS（`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1`），同随机种子、同算例、同预算。

## 2. 原问题对齐核查

- **仓库 README 原问题**：线、流形与网络上的批量搜索（Simple Regret 与 Rec Regret）
- **对齐结论**：直接对齐（优于随机与贪心单步基线，但在闭环遗憾与耗时上落后于旧版 v5.1）
- **冻结 v6.1 门槛通过情况**：52 / 52
- **新增原问题与基线审计通过情况**：7 / 11

## 3. 原问题与基线审计逐项核查表

| 检查项 | 类别 | 门槛 | 实测结果 | 状态 | 说明 |
| --- | --- | --- | --- | --- | --- |
| `v6_exports` | setup | 4 exports | True | **通过** | ok |
| `v5_exports` | setup | 4 exports | True | **通过** | ok |
| `cl_v6_vs_random_sr` | original_problem | v6_1 simple_regret<=random | {"v6_1": 0.429945, "random": 0.877644} | **通过** | v6_1=0.4299 vs random=0.8776 |
| `cl_v6_vs_v5_sr` | head_to_head | v6_1 simple_regret<=v5_1 | {"v6_1": 0.429945, "v5_1": 0.342458} | **失败** | v6_1=0.4299 vs v5_1=0.3425 |
| `cl_v6_vs_kb_ucb_sr` | strong_baseline | v6_1 simple_regret<=kb_ucb | {"v6_1": 0.429945, "kb_ucb": 0.793045} | **通过** | v6_1=0.4299 vs kb_ucb=0.7930 |
| `cl_v6_vs_v5_rec` | original_problem | v6_1 rec_regret<=v5_1 | {"v6_1": 0.612558, "v5_1": 0.541204} | **失败** | v6_1=0.6126 vs v5_1=0.5412 |
| `cl_v6_vs_v5_time` | runtime | v6_1 time_s<=v5_1 | {"v6_1": 0.160393, "v5_1": 0.090494} | **失败** | v6_1=0.1604 vs v5_1=0.0905 |
| `q8_v6_vs_greedy_kg` | strong_baseline | v6_1 oos_kg>=greedy_kg | {"v6_1": 0.810806, "greedy_kg": 0.748634} | **通过** | v6_1=0.8108 vs greedy_kg=0.7486 |
| `q8_v6_vs_v5_kg` | head_to_head | v6_1 oos_kg>=0.95*v5_1 | {"v6_1": 0.810806, "v5_1": 0.816442} | **通过** | v6_1=0.8108 vs v5_1=0.8164 |
| `q8_v6_vs_v5_time` | runtime | v6_1 time_s<=v5_1 | {"v6_1": 0.048073, "v5_1": 0.018239} | **失败** | v6_1=0.0481 vs v5_1=0.0182 |
| `runtime_budget` | runtime | <10s | 0.9768 | **通过** | 0.977s |

## 4. 失败与退化清单

- **冻结 v6.1 门槛**：全部 52 次断言检查均通过，但需结合下述原问题对齐与外部强基线对比结果客观看待。
- **原问题对齐 / 旧版对比 / 强基线对比失败（4 项）**：
  - `cl_v6_vs_v5_sr`（head_to_head）：门槛 `v6_1 simple_regret<=v5_1`，实测 `{"v6_1": 0.429945, "v5_1": 0.342458}`，说明：v6_1=0.4299 vs v5_1=0.3425
  - `cl_v6_vs_v5_rec`（original_problem）：门槛 `v6_1 rec_regret<=v5_1`，实测 `{"v6_1": 0.612558, "v5_1": 0.541204}`，说明：v6_1=0.6126 vs v5_1=0.5412
  - `cl_v6_vs_v5_time`（runtime）：门槛 `v6_1 time_s<=v5_1`，实测 `{"v6_1": 0.160393, "v5_1": 0.090494}`，说明：v6_1=0.1604 vs v5_1=0.0905
  - `q8_v6_vs_v5_time`（runtime）：门槛 `v6_1 time_s<=v5_1`，实测 `{"v6_1": 0.048073, "v5_1": 0.018239}`，说明：v6_1=0.0481 vs v5_1=0.0182

## 5. 原始数据索引

- 完整结构化对比数据与全部冻结断言记录见同目录 `results.json`（字段：`frozen_v6_checks`、`original_baseline_audit`、`verification_summary`）。
- 审计脚本见同目录 `original_baseline_audit.py`，主验收入口见 `benchmark.py`。
