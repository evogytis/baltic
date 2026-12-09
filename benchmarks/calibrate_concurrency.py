"""
Calibrate how many workers can run at once without distorting timings (design: "Parallel execution").

A probe process measures two things repeatedly: the canary (``traverse_tree`` on the 1,000-tip tree,
a cache-resident CPU workload) and a memory-bandwidth probe (copy of a 64 MB buffer, the kind of
work the original ``make_tree`` string slicing does). It does so alone, then while ``W - 1`` copies of
the heaviest original-code job (parsing the 100,000-tip tree with ``pkg_000``) run, so the probe
plus the copies make ``W`` concurrent workers. The levels are bracketed by two baselines to expose drift.

Rule, set before the run: recommend the largest W (at most ``--cap``) whose median probe slowdown,
for both probes, is at most ``--threshold`` (default 1.05) relative to the baselines.

Run alone on an otherwise idle, AC-powered machine, from ``benchmarks/``:

    caffeinate -i python calibrate_concurrency.py          # about 6 min with the defaults
    python calibrate_concurrency.py --dry-run

Writes ``out/replicated/calibration.json`` (refuses to overwrite without ``--force``).
"""

from __future__ import annotations

import argparse
import json
import logging
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path

import run_benchmarks as rb

logger = logging.getLogger("benchmarks.calibrate")

HERE = Path(__file__).resolve().parent
OUT_FILE = HERE / "out" / "replicated" / "calibration.json"
AGGRESSOR = """
import sys
sys.path.insert(0, sys.argv[1])
import baltic as bt
while True:  # parse repeatedly until the parent kills this process
    bt.io.load_newick(sys.argv[2], "time", absoluteTime=True)
"""


def probe_once(tree, buffer: bytearray) -> tuple[float, float]:
    """Return (canary seconds, bandwidth-probe seconds), each a median of a few calls."""
    canary = []
    for _ in range(20):
        start = time.perf_counter_ns()
        tree.traverse_tree()
        canary.append((time.perf_counter_ns() - start) / 1e9)
    bandwidth = []
    for _ in range(5):
        start = time.perf_counter_ns()
        copy = bytes(buffer)  # allocates and copies 64 MB
        bandwidth.append((time.perf_counter_ns() - start) / 1e9)
        del copy
    return statistics.median(canary), statistics.median(bandwidth)


def measure_level(workers: int, duration_s: float, tree, buffer, pkg: Path, big_tree: Path) -> dict:
    """Run ``workers - 1`` aggressors for ``duration_s`` and collect probe samples."""
    procs = [subprocess.Popen([sys.executable, "-c", AGGRESSOR, str(pkg), str(big_tree)]) for _ in range(workers - 1)]
    try:
        if procs:
            time.sleep(5.0)  # let the copies get into the slice-copy phase
        samples = []
        end = time.time() + duration_s
        while time.time() < end:
            samples.append(probe_once(tree, buffer))
            time.sleep(0.2)
    finally:
        for p in procs:
            p.kill()
        for p in procs:
            p.wait()
    return {
        "workers": workers,
        "n_samples": len(samples),
        "canary_s": statistics.median(s[0] for s in samples),
        "bandwidth_s": statistics.median(s[1] for s in samples),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--levels", type=int, nargs="+", default=[2, 4, 6], help="total concurrent workers to test")
    parser.add_argument("--duration", type=float, default=60.0, help="seconds per level")
    parser.add_argument("--threshold", type=float, default=1.05)
    parser.add_argument("--cap", type=int, default=4, help="never recommend more than this")
    parser.add_argument("--pkg-root", default=str(HERE / "out"))
    parser.add_argument("--tree-dir", default=str(HERE / "out" / "trees"))
    parser.add_argument("--out", default=str(OUT_FILE))
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    logging.getLogger("baltic").setLevel(logging.WARNING)  # library INFO logging would sit inside the timed probes

    pkg = Path(args.pkg_root).resolve() / "pkg_000"
    big_tree = Path(args.tree_dir).resolve() / "coalescent_100000.nwk"
    canary_tree = Path(args.tree_dir).resolve() / "coalescent_1000.nwk"
    out = Path(args.out).resolve()
    problems = [str(p) for p in (pkg / "baltic" / "__init__.py", big_tree, canary_tree) if not p.exists()]
    if problems:
        raise SystemExit("missing inputs (run build_conditions.sh and gen_trees.py):\n  " + "\n  ".join(problems))
    if out.exists() and not args.force and not args.dry_run:
        raise SystemExit(f"{out} exists; use --force to overwrite")
    order = [1, *args.levels, 1]
    total = sum(args.duration + (5 if w > 1 else 0) for w in order)
    logger.info("levels %s, %.0f s each: about %.1f min", order, args.duration, total / 60)
    if args.dry_run:
        print("dry run: nothing started")
        return

    rb.use_baltic_path(str(pkg))
    import baltic as bt

    tree = bt.io.load_newick(str(canary_tree), "time", absoluteTime=True)
    buffer = bytearray(64 * 1024 * 1024)
    results = [measure_level(w, args.duration, tree, buffer, pkg, big_tree) for w in order]
    base_canary = statistics.mean([results[0]["canary_s"], results[-1]["canary_s"]])
    base_bw = statistics.mean([results[0]["bandwidth_s"], results[-1]["bandwidth_s"]])
    drift = max(abs(results[0]["canary_s"] / results[-1]["canary_s"] - 1), abs(results[0]["bandwidth_s"] / results[-1]["bandwidth_s"] - 1))
    for r in results:
        r["canary_slowdown"] = r["canary_s"] / base_canary
        r["bandwidth_slowdown"] = r["bandwidth_s"] / base_bw
    ok = [r["workers"] for r in results[1:-1] if max(r["canary_slowdown"], r["bandwidth_slowdown"]) <= args.threshold]
    # the largest W such that it and every smaller tested level pass
    recommended = 1
    for r in results[1:-1]:
        if max(r["canary_slowdown"], r["bandwidth_slowdown"]) <= args.threshold:
            recommended = r["workers"]
        else:
            break
    recommended = min(recommended, args.cap)
    record = {
        "threshold": args.threshold, "cap": args.cap, "duration_s": args.duration, "baseline_drift": drift,
        "levels": results, "passing_levels": ok, "recommended_workers": recommended,
        "python": platform.python_version(), "machine": platform.platform(), "time": time.time(),
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(record, indent=1))
    print(f"{'workers':>8} {'canary slowdown':>16} {'bandwidth slowdown':>19}")
    for r in results:
        print(f"{r['workers']:8d} {r['canary_slowdown']:16.3f} {r['bandwidth_slowdown']:19.3f}")
    print(f"baseline drift {drift:.3f}; recommended workers: {recommended} (threshold {args.threshold}, cap {args.cap})")
    if drift > 0.05:
        print("WARNING: the two baselines differ by more than 5%; the machine was not steady. Repeat before trusting this.")


if __name__ == "__main__":
    main()
