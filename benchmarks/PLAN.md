# baltic stress-test plan (approved 2026-12-02)

**Goal:** quantify how parse, query, manipulation, export, and plotting cost in baltic
scales with tree size and tree shape, find where it fails, and identify bottlenecks.

## Decisions
- Directory `benchmarks/`; generated trees/results go to `benchmarks/out/` (gitignored).
- Self-written seeded generator (no new dependencies). Shapes: balanced, Yule,
  Kingman coalescent, caterpillar. Kingman trees are *not* strongly skewed; a
  ladder-like influenza shape is not included.
- Sizes: 10^2 ... 10^6 on a half-decade grid. 10^6 is attempted in a separate stage
  because it is slow and may fail; failures are recorded as results.
- Results are labelled by git commit so before/after comparisons are possible (assumed
  yes; the question was not answered).

## Design
- One worker subprocess per (shape, n): parses once (timed), then runs each operation
  with a per-op SIGALRM timeout; results stream to JSON lines.
- Metrics: wall time (`perf_counter_ns`), process max RSS after each op, outcome
  (ok / RecursionError / MemoryError / timeout / other). `tracemalloc` only for n <= 1e5
  in a separate pass (it distorts timing).
- Repeats: n <= 1e4: 1 warm-up + 5; n <= 1e5: 1 warm-up + 3; larger: single run.
- Ops with intrinsic O(n^2) output (`get_all_tip_TMRCAs`) are capped at small n.
- Restructuring ops (`midpoint_root`, `reroot`) run last because they mutate the tree.
- Not covered: `load_nexus` (needs translate-block files), JSON loaders.

## Analysis
Log-log OLS slope (empirical scaling exponent) with 95% CI per op x shape, bottleneck
ranking at the largest common n, failure frontier per shape, cProfile of the worst
operations, recursion-limit sensitivity on caterpillar trees. Descriptive only: few
size points, one machine (Apple M4 Max, 36 GB).

## Amendment (2026-12-02, approved)
After the first run, caps were lowered: `collapse_branches` 31,623; circular and unrooted
plots 10^4. Timeouts already observed (circular plot at 31,623; `collapse_branches` at
10^5, balanced trees) remain the evidence for the failure frontier. Balanced cells at
31,623 and 100,000 were rerun so all cells follow the same rules.
