# baltic benchmarks

Stress test of baltic against synthetic trees of increasing size. See `PLAN.md`.

```bash
conda activate baltic
make -C benchmarks all        # generate trees, time everything, memory pass
```

- `gen_trees.py` writes seeded Newick files to `out/trees/` plus `manifest.json`
  (seed, size, SHA-256). Existing files are never overwritten without `--force`.
- `run_benchmarks.py` appends JSON lines to `out/results/<git-commit>.jsonl` with an
  `.env.json` (Python/numpy/matplotlib versions, commit, machine). Tree-size and operation combinations already in the
  results file are skipped; use `--force` to redo.
- `analyze.ipynb` fits scaling exponents and draws the figures.
- `out/` is gitignored (regenerable from code and seeds).

Operations capped by size (see `OPERATIONS` in `run_benchmarks.py`): `get_all_tip_TMRCAs`
(n x n output), `midpoint_root`/`reroot` (about O(n^2)), `collapse_branches` (deep copy, cap 31,623; timed out at 1e5),
circular/unrooted plotting (cap 1e4; circular timed out at 31,623), and rectangular
plotting (cap 1e5).

## Replicated experiment (run 2026-12-04 to 2026-12-05)

Three code changes (the files in `patches/`) were each tested alone and in combination, 10 times per tree, to measure how much
each one speeds up the operations it touches and to check that none changes any result. `EXPERIMENT_DESIGN.md` is the
design written before the run (including the results and what differed from the plan), `RUNBOOK_replicated.md` the order
to run it, `METHODS.md` the methods text. All numbers below are from `out/replicated/main.jsonl` (1,920 runs, one tree timed in
one fresh process each; Apple M4 Max, Python 3.14.7, 2 worker processes at a time).

**Names used in the prose, and where they appear in files**

| Name in prose | What it is | Name in files and code |
|---|---|---|
| slice fix | `make_tree` no longer copies the rest of the Newick string at each step | `patches/01_make_tree_no_slice.patch`; letter A in the design document |
| suffix-sum fix | tip positions in `_assign_tree_coordinates` computed once from running totals | `patches/02_coordinates_suffix_sum.patch`; letter B |
| two-pass rooting fix | `midpoint_root` finds the longest path with two walks instead of one re-rooting per tip | `patches/03_midpoint_two_pass.patch`; letter C |
| fix combination | which of the three fixes a copy of the package contains | three-digit code in the order slice, suffix-sum, rooting, 1 = applied: `000` original, `100` slice only, `010` suffix-sum only, `110` slice + suffix-sum, `001` rooting only, `101` slice + rooting, `011` suffix-sum + rooting, `111` all three. Package copies are `out/pkg_<code>/`; the code also appears in schedule row ids and result files |
| parse test | primary test 1: `load_newick`, 100,000-tip coalescent tree, slice + suffix-sum vs original | hypothesis H1 in `EXPERIMENT_DESIGN.md` |
| rooting test | primary test 2: `midpoint_root`, 3,162-tip coalescent tree, rooting fix vs original | H2 |
| unchanged-operations control | operations whose code no fix touches (`traverse_tree`, `get_external`, `find_MRCA`) should not change: 95% interval of relative time inside 0.90 to 1.10 | H3 |
| identical-output check | every operation gives the same output (a hash of the result) under every fix combination | H4 |
| relative time | patched time divided by original time, median of 10 runs; below 1 is faster; the interval is a 95% percentile bootstrap over the 10 runs | "ratio" in the notebook |
| reference timing | a small fixed job (`traverse_tree` on a 1,000-tip tree) timed at the start and end of every run to show whether the machine slowed down | "canary" |
| run-alone group, pooled group | the 40 runs behind the two primary tests, executed one at a time first; all other runs, executed 2 at a time | "serial tier", "parallel tier" |
| concurrency check | `load_newick` on 31,623-tip trees timed alone and 2 at a time, to see whether running 2 at once distorts the comparison | "bias check" |

**Results** (exploratory unless marked as one of the four pre-specified tests; details and intervals in `EXPERIMENT_DESIGN.md`)

- **Parse test: supported.** 177.9 s to 4.86 s, relative time 0.027 (95% interval 0.025 to 0.028).
- **Rooting test: supported.** 304 s to 0.176 s, relative time 0.0006.
- **Unchanged-operations control: 51 of 52 comparisons inside 0.90 to 1.10.** The exception is `traverse_tree` on the 316-tip caterpillar tree (under 1 ms; interval 0.982 to 1.102), probably timer noise but not examined.
- **Identical-output check: passed** for all 205 (tree, operation) groups.
- **The slice fix and suffix-sum fix interact in `load_newick`.** At 100,000 tips the slice fix alone gives relative time 0.131 and the suffix-sum fix alone 0.846, but both together 0.027; with the slice fix in place, adding the suffix-sum fix gives 0.42 at 31,623 tips.
- **Rooting at scale needs the suffix-sum fix too.** With the slice and rooting fixes only, rooting a 316,228-tip tree took 401 s against 20 s with all three; at 1,000,000 tips all 30 such runs hit the 900 s limit (no ratio can be given), against 53 to 76 s with all three.
- **Other operations** changed by the suffix-sum fix alone (coalescent trees): rectangular `plot_tree` 41.6 s to 4.66 s and `sort_branches` 19.9 s to 1.41 s at 100,000 tips; unrooted `plot_tree` 2.03 s to 1.45 s at 10,000 tips.
- **Run record.** 1,920 runs finished in 21.9 h (planned 6 to 8 h); 30 operations hit the 900 s limit; no run failed; the reference timing stayed within 15% of its median on every run.

**Caveats.** The calibration step recommended 1 worker process at a time (a memory-copy probe ran 10% slower with 2); the run used 2 at the user's choice, and the
concurrency check on one case (relative time 0.0874 alone, 0.0899 at 2 at a time) did not show a difference of more than 3%. One machine, one Python
build, synthetic trees, one tree per shape and size (the intervals measure timing noise, not variation between trees).

**Tools.** `build_conditions.sh` (`make conditions`) builds the eight package copies; `make_schedule.py` (`make schedules`) writes the seeded run
schedule; `run_replicated.py` runs it (one process per run, bounded pool, watchdog that kills an operation overrunning its limit, resume after
interruption); `calibrate_concurrency.py` (`make calibrate`) measures how much running several processes at once slows a memory-bound job;
`analyze_replicated.ipynb` produces the tables and figures in `out/figures/replicated/`. The three fixes are now applied to `baltic/` itself; `patches/` keeps them as separate files so each can be switched on or off, and the scripts build the "original" from commit `e357bd55` (the last commit before the fixes), not from the current library; `make bench-fixed`
re-runs the single-run benchmark against all three, and `profile_ops.py` is the cProfile helper (see `PROFILING.md`).
