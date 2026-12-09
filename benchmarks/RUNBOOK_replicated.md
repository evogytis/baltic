# Runbook: replicated experiment

Written before the run so it survives a lost conversation. Design and hypotheses: `EXPERIMENT_DESIGN.md`.
Harness status: built and smoke-tested on tiny trees only (no real data exist). Run everything from
`benchmarks/` inside the `baltic` conda environment, on AC power, with nothing else running.

## 0. Before anything

- Plug in. The runner warns if `pmset` reports no AC power; timings on battery are not comparable.
- Close other heavy jobs. `caffeinate -i` keeps the machine awake.
- Trees exist (`make trees`) and `out/trees/manifest.json` is unchanged.

## 1. Build and check

```bash
make conditions                      # out/pkg_000 ... out/pkg_111 (committed code + patch subsets)
make schedules                       # schedule_main / _pilot / _bias .csv + .json in out/replicated/ (seeds in the Makefile)
python make_schedule.py --seed 20261203 --membound-tier --estimate   # cost by tier, nothing written
python run_replicated.py --schedule out/replicated/schedule_main.csv --workers 4 --tier-workers parallel_mem=2 --dry-run
```

A schedule is never overwritten (choose a new `--label`). The CSV's SHA-256 is checked at every start.

## 2. Calibrate concurrency (about 6 min, machine otherwise idle)

```bash
caffeinate -i make calibrate         # writes out/replicated/calibration.json
```

Read `recommended_workers` (largest pool whose probe slowdown is at most 5%, capped at 4). Use it as `W` below.
If it recommends 1 or the baseline drift warning appears, do not run the pool tier in parallel without
discussing it: the design's two-tier plan assumes the pool does not distort timings.

## 3. Pilot (about 15 min)

```bash
make pilot                           # 3 replicates, 4 small trees, conditions 000 and 111; results in out/replicated/pilot.jsonl
REPL_RESULTS=out/replicated/pilot.jsonl REPL_SCHEDULE=out/replicated/schedule_pilot.csv \
  jupyter nbconvert --to notebook --execute analyze_replicated.ipynb --output-dir out/replicated/exec --output pilot.ipynb
```

Check: no fingerprint mismatch, canary within 15%, replicate noise. If the pilot's replicate spread on the
unchanged operations exceeds the 10% equivalence margin of H3, revisit the margin before the main run.

## 4. Bias check (concurrency 1 vs W)

```bash
caffeinate -i python run_replicated.py --schedule out/replicated/schedule_bias.csv --workers W --label bias
```

The notebook compares the `110`/`000` ratio at 31,623 tips run alone and in a pool of `W`. If they differ by more than
10%, lower `W` (or run the pool tier serially) and say so in the write-up. To analyse it with the main data,
copy nothing: point a second notebook run at `out/replicated/bias.jsonl`.

## 5. Main run (about 6 h at W = 4 if calibration allows; about 13 h serial)

```bash
nohup caffeinate -i python run_replicated.py --schedule out/replicated/schedule_main.csv \
    --workers W --tier-workers parallel_mem=2 > out/replicated/main.log 2>&1 &
echo $! > out/replicated/main.nohup.pid
```

Order: serial tier first (alone), then the pool. Rows are complete when a `__ROW_DONE__` record is in
`out/replicated/main.jsonl`.

Monitoring (by PID, not by process name):

```bash
kill -0 "$(cat out/replicated/main.pid)" && echo running        # the runner removes main.pid when it exits cleanly
cat out/replicated/main.heartbeat.json                            # time, rows done / total, rows running
grep -c '"__ROW_DONE__"' out/replicated/main.jsonl
tail -n 5 out/replicated/main.log
```

If the runner is gone and `main.pid` still exists, it crashed or was killed: read the end of `main.log`.
Compute the ETA from the timestamps of the last few `__ROW_DONE__` records, not from the schedule's estimate.

Stop: `kill -INT "$(cat out/replicated/main.pid)"`. Rows in flight are discarded and redone on resume.
Resume: run the same command again; complete rows are skipped. A worker killed by the 930 s watchdog is
recorded as `timeout` / `hard_kill_by_watchdog`; the rest of its row continues in a fresh worker.
Failed rows (`status: failed`) are skipped on resume; add `--retry-failed` to redo them.

## 6. After the run

```bash
jupyter nbconvert --to notebook --execute analyze_replicated.ipynb --output-dir out/replicated/exec --output main.ipynb
```

1. The correctness gate (H4) is the first check; the notebook stops if any fingerprint differs. A tie-breaking
   difference on balanced trees must be examined, not waved through.
2. `out/figures/replicated/flagged_rows.txt` lists rows whose canary differed from the run median by more than 15% (expect some under
   concurrency; look at the by-concurrency medians). Re-run flagged rows rather than dropping them:
   `python run_replicated.py --schedule ... --redo-file out/figures/replicated/flagged_rows.txt` (the analysis keeps each row's
   latest attempt).
3. Report the serial-tier cells (H1, H2) separately from the pool tier; use the concurrency section as the sensitivity analysis.

## Housekeeping

`out/` is gitignored. Before committing anything from this work, apply the repo-hygiene rules: do not commit `out/`,
the scratch smoke-test results, or any file whose name carries a version or draft marker.
