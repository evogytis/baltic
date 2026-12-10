# Run from the repo root inside the baltic conda env:  make -C benchmarks bench
PY ?= python

.PHONY: trees bench bench-1e6 bench-mem all
all: trees bench bench-1e6 bench-mem

trees:
	$(PY) gen_trees.py

# Timing + max RSS, n <= 1e5
bench: trees
	$(PY) run_benchmarks.py --max-n 100000

# Separate stage: may take hours / fail by design; failures are recorded
bench-1e6: trees
	$(PY) run_benchmarks.py --min-n 100001

# tracemalloc peak (distorts timing, so written to its own results file)
bench-mem: trees
	$(PY) run_benchmarks.py --tracemalloc --label mem --max-n 10000

# The three tested fixes (patches/*.patch) applied to a copy of ../baltic as it was before the fixes entered the library (BASELINE_REV),
# so neither the current library nor uncommitted edits in the working tree leak in; the repo itself is untouched.
# Re-extracting overwrites any patched files with the originals, so the target is repeatable.
FIXED_PKG = out/fixed_pkg
BASELINE_REV ?= e357bd55
.PHONY: fixed-pkg bench-fixed
fixed-pkg:
	mkdir -p out/fixed_pkg
	git -C .. archive $(BASELINE_REV) baltic | tar -x -C out/fixed_pkg
	cd out/fixed_pkg && for p in $$(ls ../../patches/*.patch); do patch -p1 < $$p || exit 1; done

# Same grid and caps as `bench` + `bench-1e6`, against the fixed copy, then rooting beyond its old cap.
bench-fixed: trees fixed-pkg
	$(PY) run_benchmarks.py --baltic-path $(FIXED_PKG) --label fixed --max-n 100000
	$(PY) run_benchmarks.py --baltic-path $(FIXED_PKG) --label fixed --min-n 100001
	$(PY) run_benchmarks.py --baltic-path $(FIXED_PKG) --label fixed-rooting --only-ops midpoint_root reroot --uncap midpoint_root reroot --min-n 10000

# ---- Replicated experiment (EXPERIMENT_DESIGN.md; RUNBOOK_replicated.md has the order to run these) ----
# Nothing below runs automatically from `all`. Schedule seeds are fixed here and recorded in each schedule's JSON.
MAIN_SEED = 20261203
PILOT_SEED = 20261204
BIAS_SEED = 20261205
.PHONY: conditions schedules calibrate pilot
conditions:
	PY=$(PY) sh build_conditions.sh

schedules: trees
	$(PY) make_schedule.py --label main --seed $(MAIN_SEED) --membound-tier
	$(PY) make_schedule.py --label pilot --seed $(PILOT_SEED) --pilot
	$(PY) make_schedule.py --label bias --seed $(BIAS_SEED) --bias-check

calibrate: conditions
	$(PY) calibrate_concurrency.py

pilot: conditions
	$(PY) run_replicated.py --schedule out/replicated/schedule_pilot.csv --workers 1
