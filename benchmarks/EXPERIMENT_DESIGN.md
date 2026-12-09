# Replicated before/after experiment (run 2026-12-04 to 2026-12-05; results in "Results")

Status: designed, built, piloted and run (all 1,920 scheduled rows completed; analysis notebook executed 2026-12-05; see "Results" and "What differed from the plan"). The sections up to "Harness" are the design as written before the run, except where marked. Cost estimate and operation list revised 2026-12-03 after the full fixed-code re-run (the first version said about 10 h and omitted `plot_tree` unrooted). Written after the single-run comparison
(`e357bd55` vs `fixed`), whose limitations motivate it: one run per cell above 10,000 tips, no
replicate spread for rooting, uncontrolled concurrent load during parts of the original run, and
fixes only ever tested together or in one fixed order.

## Question

How much does each of the three code changes (`patches/`) reduce the cost of the operations it
touches, alone and combined, and does it change any result?

| Factor | Patch | Code | Expected to affect |
|---|---|---|---|
| A | `01_make_tree_no_slice` | `make_tree` matches at position `i` instead of slicing `data[i:]` | `load_newick` |
| B | `02_coordinates_suffix_sum` | `_assign_tree_coordinates` computes tip y-coordinates from precomputed suffix sums | `load_newick`; `sort_branches`; `plot_tree` rectangular and unrooted (both call it; the unrooted case was confirmed by stage-by-stage timing, 29% faster at 10,000 tips on coalescent). Circular layout was unchanged in the single-run comparison |
| C | `03_midpoint_two_pass` | `midpoint_root` finds the longest path with two walks instead of one reroot per tip | `midpoint_root`, `reroot()` (same code path) |

Each factor has two levels (original, patched). Conditions are the 2^3 = 8 patch subsets, coded
`ABC` (`000` = original, `111` = all fixes). Patch application order does not matter for A and C;
B is applied before C as in `patches/`.

## Pre-specified hypotheses (primary; everything else is exploratory)

The identifiers H1 to H4 and the condition codes (`000` to `111`, one digit each for A, B, C) are kept here because they appear in the schedule, result files and notebook. `README.md`, `METHODS.md` and the slides use plain names instead: H1 = parse test, H2 = rooting test, H3 = unchanged-operations control, H4 = identical-output check; A = slice fix, B = suffix-sum fix, C = two-pass rooting fix; a condition is a combination of fixes (`110` = slice + suffix-sum).

- **H1.** `load_newick` on coalescent trees of 100,000 tips: median time under `110` is lower than under `000`.
- **H2.** `midpoint_root` on coalescent trees of 3,162 tips: median time under `001` is lower than under `000`.
- **H3 (negative control).** Operations whose code is untouched (`traverse_tree`, `get_external`,
  `find_MRCA_x100`) show no difference between `000` and `111`; the 95% interval of the time ratio
  lies within 0.90-1.10. The margin is proposed from the 0.1-7% spread seen between the two
  identical rooting rows in the single-run data; revisit it after the pilot (below).
- **H4 (equivalence of results).** For every tree and operation, the output fingerprint is identical
  under all conditions.

## Units, replication and randomisation

- **Trees:** the 36 existing seeded trees (4 shapes x 9 sizes). Replicates re-run the same tree, so they
  measure timing noise, not sampling variation between trees. Optional extension (not in the core
  design): 3 independent tree seeds per (shape, n) for n <= 31,623 to separate the two.
- **Replicate:** one fresh worker process per (tree, condition, replicate), doing parse, then the
  operations in a fixed order; 10 replicates per (tree, operation, condition). Fresh processes avoid
  warm caches and allocator state carrying over between replicates. One warm-up is not used: the
  first call in a fresh process is the quantity being measured.
- **Randomisation:** the schedule (a CSV written before the run, with the seed recorded) is blocked by
  tree and shuffled within each block over condition x replicate, so conditions are interleaved in
  time and slow drift (thermal state, background services) cannot align with a condition. Block order
  is also shuffled.
- **Operation order within a worker:** read-only operations first, rooting last (it mutates the tree),
  as in the existing harness.
- **Pilot:** run 3 replicates of 4 small trees under `000` and `111` first, to check the harness,
  measure noise, and confirm the 10% margin in H3 is not tighter than the noise floor.

## Conditions run for each operation

Running every condition for every operation at every size is wasteful and, for the original
rooting, infeasible. The design is:

| Operation | Conditions | Sizes (non-caterpillar) | Caterpillar |
|---|---|---|---|
| `load_newick` | `000`, `100`, `010`, `110` (C cannot matter: untouched code) | 100 to 100,000 all four; `110` also 316,228 and 1,000,000 | 100 to 3,162 |
| `midpoint_root` (`reroot()` without a branch is the same call, so it is not run separately) | `000`, `010`, `001`, `011` up to 10,000 tips; `101`, `111` from 31,623 tips (see note below) | `000`, `010`: 100 to 1,000 all shapes, 3,162 for coalescent only; `001`, `011`: 100 to 10,000; `101`, `111`: 31,623 to 1,000,000 | `000`, `010` to 1,000; `001`, `011` to 3,162 |
| `sort_branches` (direct call), `plot_tree` rectangular | `000`, `010` | 100 to 100,000 | to 3,162 |
| `plot_tree` unrooted | `000`, `010` | 100 to 10,000 (original harness cap) | to 1,000 (about 724 s at 3,162 tips, near the 900 s limit; 18 s at 1,000) |
| Controls: `traverse_tree`, `get_external`, `find_MRCA_x100` | `000`, `111` | 100 to 100,000 | to 3,162 |
| Null-effect check | all 8 conditions, every operation above | coalescent, 1,000 and 3,162 tips only | none |

The null-effect check tests the assumption behind the table above, that a factor with no code path to
an operation has no effect on it.

## Measurements recorded per replicate

`time_s` (`perf_counter_ns`), `max_rss_mb` (high-water mark, so only compared at the first operation of
a worker or via the parse), outcome (ok, timeout at 900 s, exception type), output fingerprint
(hash of every branch's name, length and height, order-independent for rooting; plus the root's two
tip sets), schedule position, wall-clock timestamp, condition code, hash of each applied patch,
Python/numpy/matplotlib versions, whether the machine was on AC power, thermal-pressure reading
before and after each block, and a canary: `traverse_tree` on a 1,000-tip tree timed at the start and
end of every worker. `tracemalloc` stays a separate pass (it distorts time).

## Controls on the machine

Dedicated run: no other heavy jobs, `caffeinate -i`, AC power, no concurrent analysis scripts. Record
the canary and flag any block whose canary differs from the run median by more than 15%; re-run
flagged blocks rather than dropping replicates silently. macOS cannot pin cores, so residual noise
is estimated from the replicates, not removed.

## Analysis

- **Per (operation, shape, n, condition):** median and range of 10 replicates; log10 time.
- **Effect size:** ratio of medians, patched / original, with a 95% percentile bootstrap interval
  over replicates (10,000 resamples, seed recorded).
- **Factorial model (affected operations, per shape and n):** OLS on log10 time with A, B, C and the
  A:B interaction; report coefficients as time ratios with 95% intervals. Interactions are expected
  to be small; a large one is reported, not averaged away.
- **Scaling:** log-log slope per condition with a Student-t interval, as in the single-run analysis,
  now with replicate-level variance. Descriptive: points are few.
- **H1-H4** are tested as stated; all other comparisons are labelled exploratory in the notebook.
  No multiplicity correction for the four primary hypotheses (they address different questions);
  everything else gets intervals only, no p-values.
- **Correctness gate:** any fingerprint mismatch between conditions stops the analysis and is reported
  first. Known exception to check, not assume: balanced trees have tied distances, so a rooting that
  differs only by tie-breaking would be flagged and examined.
- Seeds, versions and the schedule are stored with the results; every figure regenerates from the
  results file by a notebook run top to bottom.

## Cost estimate (serial, one worker at a time; revised from the fixed-code timings)

| Block | Estimate |
|---|---|
| `load_newick`, `000` (about 200 s per tree set up to 100,000 tips, x10, 3 shapes) | about 1.7 h |
| `load_newick`, `010` (slice cost dominates, so close to the original) | about 1.5 h |
| `load_newick`, `100` and `110`, including 316,228 and 1,000,000 for `110` | about 1 h |
| Rooting, `000` and `010` (to 1,000 all shapes; 3,162 coalescent: 308 s x10 each) | about 2.2 h |
| Rooting, `001` and `011` to 1,000,000: each run also pays for two parses (about 60 s each at 1,000,000 tips); the stage-3 run of the fixed code took 22 min for one condition and one replicate | about 4 h |
| Plots (including `plot_tree` unrooted), `sort_branches`, controls | about 0.5 h |
| Null-effect check (8 conditions, coalescent 1,000 and 3,162 tips; rooting at 3,162 under the four conditions without patch 03 is about 3.4 h, half already counted above) | about 2 h |
| Pilot | about 0.5 h |
| Total | about 13 h (plausible range 10 to 18 h), dominated by the original code at large n and by the 1,000,000-tip rooting runs |

If this is too long, drop 3,162-tip original rooting to 5 replicates (saves about 1.5 h) or cap the 1,000,000-tip rooting at 5 replicates (saves about 1.5 h), and say so. The estimates rest on single runs per cell and could be off by a factor of two; the pilot refines them. The 4 h rooting figure assumes rooting-only workers skip the other operations and the repeated time-calibrated parses (see harness changes).

## Parallel execution (as planned before the run; outcome in "What differed from the plan")

Machine: Apple M4 Max, 10 performance and 4 efficiency cores, 36 GB, macOS (no core pinning). `baltic` is single-threaded, so the only parallelism available is several worker processes at once. Parallel runs are not free for a timing experiment: workers share memory bandwidth, caches and the power/thermal budget, and the scheduler may place a worker on an efficiency core. The slice copies that patch 01 removes are memory-bandwidth-bound, so contention could slow the original code more than the fixed code and bias time ratios upward. The design therefore uses two tiers:

1. **Serial tier (concurrency 1):** the cells behind the primary hypotheses, H1 (`load_newick`, 100,000 tips, `000` vs `110`) and H2 (`midpoint_root`, 3,162 tips, `000` vs `001`), 10 replicates each, plus their canaries. About 1.5 h. These are the numbers a methods reviewer will read first, so they get no contention.
2. **Parallel tier (concurrency up to 4):** everything else, about 11 h of serial work. Workers are dispatched from the randomised schedule in order, so conditions stay interleaved. Each row records the number of workers running when it started.

Limits and checks:

- **Concurrency level:** at most 4 workers, fewer than the 10 performance cores, to keep each on a performance core where the scheduler allows. This is a starting value, to be set by the calibration below, not a result.
- **Memory:** the fixed-code run reached about 10 GB maximum resident size at 1,000,000 tips and about 4.3 GB at 316,228. Run 1,000,000-tip jobs at most 2 at a time (about 21 of 36 GB) and never alongside other large jobs; 316,228-tip jobs at most 4 at a time.
- **Calibration (part of the pilot, about 15 min):** time the canary alone, then while 2, 4 and 6 copies of the heaviest original-code job (`load_newick`, 100,000 tips, `000`) run. Pre-specified rule: use the largest concurrency whose canary slowdown is at most 5%, and at most 4.
- **Bias check:** run `load_newick` at 31,623 tips under `000` and `110`, 10 replicates each, at concurrency 1 and at the chosen concurrency. If the time ratio differs between the two by more than 10%, fall back to concurrency 2 for the parallel tier, or run it serially, and report this.
- **Analysis:** report the ratio for the serial-tier cells separately from the parallel tier; include concurrency level as a covariate in a sensitivity analysis. Flag blocks whose canary differs by more than 15% as before.

Expected effect, assuming 85 to 90% per-worker speed at concurrency 4 and a 1,000,000-tip lane at concurrency 2: serial tier 1.5 h, parallel tier about 3.5 h, calibration and pilot 0.75 h, so about 5.5 to 6 h in total against about 13 h serial. If calibration limits concurrency to 2, expect about 8 h. Both are estimates.

## Harness (as built before the run)

Files in `benchmarks/`; the order to run them is in `RUNBOOK_replicated.md`.

| File | Role |
|---|---|
| `build_conditions.sh` (`make conditions`) | `out/pkg_<ABC>/` for the 8 patch subsets from `git archive HEAD` plus the selected patches; patch hashes in each `PATCHES.txt`; imports checked |
| `make_schedule.py` (`make schedules`) | schedule CSV and JSON (seed, SHA-256): serial and pool tiers, blocked and shuffled; `--pilot`, `--bias-check`, `--membound-tier`, `--estimate` |
| `run_replicated.py` | one worker per schedule row; pool with a memory budget; hard-kill watchdog with resume of the row's remaining operations; resume across runs; per-row concurrency, machine state, canary and output fingerprints; `--dry-run`, `--redo-file` |
| `calibrate_concurrency.py` (`make calibrate`) | canary and memory-bandwidth probe alone vs with W-1 copies of the heaviest original-code job; applies the 5% rule |
| `analyze_replicated.ipynb` | correctness gate first, canary check, medians, ratio of medians with bootstrap CI, H1 to H4, factorial model, scaling slopes, concurrency sensitivity, figures |

Deviations from the design found while building (the design text above is already updated where it matters):

1. **Rooting conditions beyond 10,000 tips are `101` and `111`, not `001` and `011`.** The untimed setup parse before rooting still
   runs in the condition's package, so without patch A it is the slow original parser (over 900 s at 316,228 tips).
   A has no code path into rooting, so `101` vs `111` toggles B only. The H2 cell (3,162 tips, `000` vs `001`) is unaffected.
2. **Caterpillar `plot_tree` unrooted is capped at 1,000 tips** (about 724 s at 3,162 in the original run).
3. **`reroot` is not run** (same call as `midpoint_root`); **`sort_branches` and `plot_tree` unrooted are added** as patch-B operations.
4. **Optional `parallel_mem` tier** (`--membound-tier`): original-parser rows on 31,623+ tips get their own pool size (`--tier-workers parallel_mem=2`).
5. **Rows are one worker each, with the operations of a cell in a fixed order:** parse (timed if requested), read-only operations,
   layouts, then rooting last on a divergence-type parse. Fingerprints are hashes of every branch's tip set, name, length (and height); for
   rooting, the root's two tip-set hashes as well. Seeds for the MRCA queries are fixed per tree so the pairs match across conditions.

Cost from the schedule (crude: single-run medians, includes untimed setup parses): about 13.6 h serial work, of which the serial tier is
about 1.4 h; at 4 workers the pool tier is about 3.5 h (about 5 h if 2 workers), so roughly 5.5 to 7 h with calibration and pilot, against 13.6 h serial.

A short test of the calibration script (6 s per level, two competing copies at most; not the real calibration) saw the memory-bandwidth probe run
about 10% slower with one competing original-parser job and about 26% slower with two, while the cache-resident canary did not move. That is
the contention the two-tier design guards against; it also means the 5% rule may well recommend fewer than 4 workers, so the pool-tier time above
is optimistic until calibration is run.

Not done at the time of writing: a real pilot, real calibration, any run on the full trees (all since done, below); `ruff` formatting was not applied (not installed here, and nothing may be installed without consent).

## Results (main run: `out/replicated/main.jsonl`, notebook `analyze_replicated.ipynb`)

Run 2026-12-04 23:47 to 2026-12-05 21:40 (21.9 h wall) on the Apple M4 Max, Python 3.14.7 (numpy 2.5.3, matplotlib 3.11.2), AC power on every row,
2 workers in the pool tier (serial tier first, alone). Schedule seed 20261203, SHA-256 `8cdc7b4a...c004d`. 1,920 rows, all with status `ok`; 5,650
operations `ok` and 30 `timeout`; 0 watchdog kills. Ratios are ratios of medians (patched / original) of 10 replicates with 95% percentile bootstrap
intervals (10,000 resamples, seed 20261203). Replicates re-run the same tree, so the intervals measure timing noise, not variation between trees.

**Checks before any timing result**

- **H4, equivalence of results: passed.** 205 (tree, operation) groups compared across conditions, 0 with differing fingerprints.
- **Canary:** `traverse_tree` on the 1,000-tip tree, run median 2.70 ms; 0 of 1,920 rows had a start or end canary more than 15% from the median; start canary 2.698 ms at concurrency 1 and 2.699 ms at 2.
- **Concurrency comparison inside the main file:** only 3 cells have 3 or more replicates both alone and in the pool (`traverse_tree`, `get_external`, `find_MRCA_x100`, balanced 3,162 tips, `111`/`000`): alone 0.995 to 1.008, pooled 0.998 to 1.026; median relative difference 1.0%, largest 3.1%. The separate bias check (below) covers `load_newick`.

**Pre-specified hypotheses**

| | Cell | Original | Patched | Ratio [95% CI] | Verdict |
|---|---|---|---|---|---|
| H1 | `load_newick`, coalescent, 100,000 tips, `110` vs `000` | 177.9 s | 4.86 s | 0.027 [0.025, 0.028] | supported |
| H2 | `midpoint_root`, coalescent, 3,162 tips, `001` vs `000` | 304 s | 0.176 s | 0.0006 [0.0006, 0.0006] | supported |
| H3 | controls (median time at least 1 ms), `111` vs `000` | | | 51 of 52 intervals inside 0.90 to 1.10 | supported with one exception |
| H4 | output fingerprints | | | 0 mismatches in 205 groups | passed |

The one H3 exception is `traverse_tree` on the 316-tip caterpillar (ratio 1.000, interval 0.982 to 1.102, a run time under a millisecond); it is consistent with timer noise but
the raw replicates were not examined. H1 and H2 ran in the serial tier (alone).

**Exploratory results** (not pre-specified; intervals only)

- **`load_newick`, coalescent, ratio vs `000` at 100,000 tips:** `100` (A) 0.131 [0.118, 0.135]; `010` (B) 0.846 [0.762, 0.860]; `110` 0.027. Balanced and Yule agree (A 0.144 and 0.137; `110` 0.027 and 0.029).
  At 31,623 tips: A 0.215, B 0.870, `110` 0.091.
- **A and B interact in the log-linear model.** B alone is small (about 0.87 at 31,623 and 100,000 tips) but B given A is large: `110` vs `100` is 0.42 at 31,623 tips. The factorial model gives A:B interaction coefficients of
  0.456 [0.450, 0.463] (balanced, 31,623) and 0.207 [0.203, 0.211] (balanced, 100,000), that is, the effect of B depends strongly on whether A is applied. Once the slice copies are removed, the per-tip `sum` is the larger remaining cost.
  This corrects the earlier single-run reading, which treated the two parse fixes as roughly independent.
- **Scaling (log-log slope of time on n):** `load_newick` 1.53 (`000`), 1.50 (`010`), 1.24 (`100`), 1.02 to 1.04 (`110`, to 1,000,000 tips). `midpoint_root` 2.13 (`000`, coalescent to 3,162 tips), 1.18 (`001`, to 10,000), 1.06 to 1.08 (`011`, `111`).
  Slopes are descriptive (4 to 9 points each).
- **Rooting, factor C:** at 1,000 tips 0.002 [0.002, 0.002] for every shape; B alone changes rooting by about 0.80 to 0.92 at 1,000 to 3,162 tips. C has no meaningful interaction with B at these sizes (BC 0.97 to 1.01).
- **Rooting at scale needs B as well:** coalescent `101` vs `111` is 0.301 at 31,623 tips, 0.132 at 100,000 and 0.050 at 316,228 tips (401 s vs 20.1 s). At 1,000,000 tips every `101` `midpoint_root` hit the 900 s limit (30 of 30 across balanced, Yule and
  coalescent), so those cells are censored at 900 s or more and have no ratio; `111` took 72 s (coalescent), 76 s (Yule) and 53 s (balanced). The `101` cells exist because rooting conditions above 10,000 tips run the setup parse with patch A (see deviation 1).
- **Other operations, `010` vs `000`, coalescent:** `plot_tree` rectangular 0.496 [0.491, 0.500] at 10,000 tips and 0.112 [0.107, 0.115] at 100,000 (41.6 s to 4.66 s); `sort_branches` 0.407 at 10,000 and 0.071 at 100,000 tips (19.9 s to 1.41 s);
  `plot_tree` unrooted 0.712 [0.705, 0.715] at 10,000 tips (2.03 s to 1.45 s). The unrooted plot was not run beyond 10,000 tips.

Figures and tables: `out/figures/replicated/` (`cell_summary.csv`, `ratios.csv`, `fig_load_newick_coalescent`, `fig_midpoint_root_coalescent`). Not in the notebook output: the `load_newick` bias check was analysed from `bias.jsonl` separately (below).

## What differed from the plan

1. **Concurrency: 2 workers, against the pre-specified rule.** Calibration (`out/replicated/calibration.json`) found the canary unaffected at 2, 4 and 6 workers
   (slowdown 0.987, 1.005, 1.015) but the 64 MB memory-copy probe slower by 1.098 (2 workers), 1.379 (4) and 1.854 (6); baseline drift 0.5%. The rule (largest W with slowdown at most 1.05) recommended 1. The
   user chose 2. The probe is a worst case (the competing jobs are the memory-hungriest original-parser jobs), and it is not a measurement of the experiment's own bias. The bias check below is.
2. **Bias check at 2 workers passed.** `load_newick`, coalescent, 31,623 tips, `110`/`000`, 10 replicates per cell: ratio 0.0874 alone and 0.0899 at concurrency 2 (2.8% apart; the fall-back threshold was 10%). Original-parser rows were not slower in the pool (16.4 s alone, 16.0 s pooled).
   This tests one cell, so it supports but does not establish that no other cell is biased.
3. **Pilot** (24 rows: 3 replicates, 4 small trees, `000` and `111`) was clean: 32 fingerprint groups matched, no watchdog kills, and all 7 control comparisons fell inside 0.90 to 1.10. The pilot analysis also exposed a notebook defect (the correctness gate could pass while checking no groups); it now stops if it checks nothing.
4. **Duration was 21.9 h, not the 6 to 8 h planned for the pool (13 h serial).** Two contributors are visible; neither is quantified per row: (i) the `est_s` estimates for `101` rooting rows at 1,000,000 tips were about 2 minutes per row and the rows took about 25 to 50 minutes (why the estimate was so low was not investigated; the `101` rows lack patch B and are far slower at scale than `111`); (ii) 30 operations ran to the 900 s limit. The pool also ran 2 workers instead of the 4 assumed.
5. **Schedule order and tiers worked as designed:** the 40 serial rows ran first and alone; the pool tier followed; 0 rows needed re-running (no canary flags, no failures).

## Known limits of the design

One machine and one Python build; synthetic trees; timing noise from the OS is estimated, not
removed; replicates of one tree do not capture between-tree variation unless the optional seed
extension is added; peak memory is a high-water mark and so only informative at the start of a worker;
the 10% equivalence margin is a judgement, not derived. Added after the run: the 2-worker concurrency was a user decision against the calibration rule and was checked only by the one-cell bias check; the 1,000,000-tip `101` rooting cells are censored at 900 s; the notebook's own Python is 3.12.9 while the benchmark ran on 3.14.7; no timing from a second machine.
