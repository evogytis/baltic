"""
Time baltic operations on the trees written by ``gen_trees.py``.

Parent mode (default) spawns one fresh worker subprocess per (shape, n) and appends
JSON-lines records to ``out/results/<label>.jsonl``. Worker mode (``--worker``) parses
the tree once, then times each operation with a per-operation SIGALRM timeout, so a
RecursionError, MemoryError or timeout is recorded as a result rather than a crash.

Timing and memory: wall time is ``perf_counter_ns``; memory is the process max RSS
after the operation (a high-water mark, so it is monotone within a worker).
``tracemalloc`` is optional (``--tracemalloc``) because it distorts timing.

Run with the ``baltic`` conda environment active:
    python benchmarks/run_benchmarks.py --max-n 100000
"""

from __future__ import annotations

import argparse
import gc
import hashlib
import json
import logging
import platform
import resource
import signal
import statistics
import subprocess
import sys
import time
import tracemalloc
from pathlib import Path
from typing import Any, Callable

import numpy as np

logger = logging.getLogger("benchmarks.run")

HERE = Path(__file__).resolve().parent
TREE_DIR = HERE / "out" / "trees"
RESULT_DIR = HERE / "out" / "results"
SHAPES = ("balanced", "yule", "coalescent", "caterpillar")
DEFAULT_SIZES = (100, 316, 1000, 3162, 10000, 31623, 100000, 316228, 1000000)
SEED = 20261202
OP_TIMEOUT_S = 900


class OpTimeout(Exception):
    """Raised by the SIGALRM handler when an operation exceeds its time budget."""


def _on_alarm(signum: int, frame: Any) -> None:
    raise OpTimeout()


# Hard timeout. SIGALRM is only delivered between Python bytecodes, so an operation stuck
# inside one long C call (e.g. the sum() of list concatenations in Tree.to_string) overruns
# the budget silently, and a watchdog *thread* cannot run either (the call holds the GIL).
# So the worker records which operation is running in a small state file, and the parent
# process kills the worker if one operation exceeds budget + grace, records a timeout, and
# restarts the worker after that operation (--resume-after).
WATCHDOG_GRACE_S = 30
_watch: dict = {"op": None, "rep": 0, "state": None}


def _set_state(running: bool) -> None:
    """Tell the parent which operation is running (or that none is)."""
    if _watch["state"] is None:
        return
    payload = {"op": _watch["op"], "rep": _watch["rep"], "wall_start": time.time()} if running else {"op": None}
    Path(_watch["state"]).write_text(json.dumps(payload))


def max_rss_mb() -> float:
    """Process peak RSS in MB (ru_maxrss is bytes on macOS, kilobytes on Linux)."""
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / 1e6 if sys.platform == "darwin" else rss / 1e3


def repeats_for(n: int) -> tuple[int, int]:
    """Return (warm-ups, timed repeats) for a tree size."""
    if n <= 10_000:
        return 1, 5
    if n <= 100_000:
        return 1, 3
    return 0, 1


# ----------------------------------------------------------------------------------
# Operations. Each takes a context dict (tree, rng, n, names, ...) and returns nothing
# (or a small object that is discarded). `max_n` caps operations whose cost or output
# is intrinsically too large to be informative (e.g. an n x n matrix).
# ----------------------------------------------------------------------------------


def op_traverse(ctx: dict) -> None:
    ctx["tree"].traverse_tree()


def op_get_external(ctx: dict) -> None:
    ctx["tree"].get_external()


def op_set_absolute_time(ctx: dict) -> None:
    ctx["tree"].set_absolute_time(2020.0)


def op_count_lineages(ctx: dict) -> None:
    ctx["tree"].count_lineages_at_time(2019.0)


def op_tip_tmrcas(ctx: dict) -> None:
    ctx["tree"].get_all_tip_TMRCAs()


def op_find_mrca(ctx: dict) -> None:
    names, rng = ctx["names"], ctx["rng"]
    pairs = rng.integers(0, len(names), (100, 2))
    for a, b in pairs:
        if a != b:
            ctx["tree"].find_MRCA(names[a], names[b])


def op_reduce_tree(ctx: dict) -> None:
    leaves = ctx["leaves"]  # reduce_tree takes branch objects, not names
    keep = ctx["rng"].choice(len(leaves), max(2, len(leaves) // 10), replace=False)
    ctx["tree"].reduce_tree([leaves[i] for i in keep])


def op_collapse(ctx: dict) -> None:
    ctx["tree"].collapse_branches(
        collapseIfFxn=lambda b: b.is_node() and b.traits.get("posterior", 1.0) <= 0.5
    )


def op_rename_tips(ctx: dict) -> None:
    mapping = {leaf.name: leaf.name + "_r" for leaf in ctx["tree"].get_external()}
    ctx["tree"].rename_tips(mapping)


def op_to_string_plain(ctx: dict) -> None:
    ctx["tree"].to_string(traits=[])


def op_to_string_traits(ctx: dict) -> None:
    ctx["tree"].to_string()


def _plot(ctx: dict, layout: str) -> None:
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6, 6))
    ctx["tree"].plot_tree(ax, treeType=layout)
    ctx["fig"] = fig


def op_plot_rect(ctx: dict) -> None:
    _plot(ctx, "rectangular")


def op_plot_circ(ctx: dict) -> None:
    _plot(ctx, "circular")


def op_plot_unrooted(ctx: dict) -> None:
    _plot(ctx, "unrooted")


def op_render(ctx: dict) -> None:
    """Rasterise the figure produced by the preceding plot op (artist drawing cost)."""
    import matplotlib.pyplot as plt

    fig = ctx.pop("fig")
    fig.canvas.draw()
    plt.close(fig)


def op_midpoint_root(ctx: dict) -> None:
    ctx["tree"].midpoint_root()


def op_reroot(ctx: dict) -> None:
    ctx["tree"].reroot()


# name -> (function, max_n, setup op that must run first or None)
# Ordering matters: restructuring ops are last because they mutate the tree.
OPERATIONS: list[tuple[str, Callable[[dict], None], int]] = [
    ("traverse_tree", op_traverse, 10**9),
    ("get_external", op_get_external, 10**9),
    ("set_absolute_time", op_set_absolute_time, 10**9),
    ("count_lineages_at_time", op_count_lineages, 10**9),
    ("get_all_tip_TMRCAs", op_tip_tmrcas, 3_162),  # n x n output
    ("find_MRCA_x100", op_find_mrca, 10**9),
    ("reduce_tree_10pct", op_reduce_tree, 10**9),
    ("collapse_branches", op_collapse, 31_623),  # deep-copies the tree; timed out at 1e5
    ("rename_tips", op_rename_tips, 10**9),
    ("to_string_plain", op_to_string_plain, 10**9),
    ("to_string_traits", op_to_string_traits, 10**9),
    ("plot_tree_rectangular", op_plot_rect, 100_000),
    ("render_rectangular", op_render, 100_000),
    ("plot_tree_circular", op_plot_circ, 10_000),
    ("render_circular", op_render, 10_000),
    ("plot_tree_unrooted", op_plot_unrooted, 10_000),
    ("render_unrooted", op_render, 10_000),
    ("midpoint_root", op_midpoint_root, 3_162),  # ~O(n^2) in smoke test,
    ("reroot", op_reroot, 3_162),
]


def run_once(fn: Callable[[dict], None], ctx: dict, use_tracemalloc: bool) -> dict:
    """Execute one timed call, returning a partial record (time, outcome, memory)."""
    gc.collect()
    _set_state(True)
    signal.alarm(OP_TIMEOUT_S)
    if use_tracemalloc:
        tracemalloc.start()
    outcome, error = "ok", ""
    start = time.perf_counter_ns()
    try:
        fn(ctx)
    except OpTimeout:
        outcome = "timeout"
    except RecursionError:
        outcome = "RecursionError"
    except MemoryError:
        outcome = "MemoryError"
    except Exception as exc:  # recorded as data: we want to know what breaks
        outcome, error = "error", f"{type(exc).__name__}: {str(exc)[:200]}"
    elapsed = (time.perf_counter_ns() - start) / 1e9
    signal.alarm(0)
    _set_state(False)
    record = {"time_s": elapsed, "outcome": outcome, "error": error}
    if use_tracemalloc:
        record["tracemalloc_peak_mb"] = tracemalloc.get_traced_memory()[1] / 1e6
        tracemalloc.stop()
    record["max_rss_mb"] = max_rss_mb()
    return record


def worker(args: argparse.Namespace) -> None:
    """Parse one tree file, then time every applicable operation; stream JSON lines."""
    use_baltic_path(args.baltic_path)
    import baltic as bt

    if args.recursion_limit:
        sys.setrecursionlimit(args.recursion_limit)  # sensitivity check only
    signal.signal(signal.SIGALRM, _on_alarm)
    _watch["state"] = str(Path(args.out).with_suffix(".state"))

    path = TREE_DIR / f"{args.shape}_{args.n}.nwk"
    base = {
        "shape": args.shape,
        "n": args.n,
        "recursion_limit": sys.getrecursionlimit(),
        "label": args.label,
    }
    out = Path(args.out).open("a")

    def emit(op: str, rep: int, record: dict) -> None:
        out.write(json.dumps({**base, "op": op, "rep": rep, **record}) + "\n")
        out.flush()

    warmups, repeats = repeats_for(args.n)
    if args.resume_after:
        repeats = 1  # resuming after a watchdog kill: one silent parse to rebuild the tree
    rss_baseline = max_rss_mb()
    ctx: dict = {"rng": np.random.default_rng([SEED, args.n]), "n": args.n}

    # ---- 1. parse (a fresh load per repeat; the last tree is kept) ----
    def do_parse(c: dict) -> None:
        c["tree"] = bt.io.load_newick(str(path), "time", absoluteTime=True)

    parsed = False
    _watch["op"] = "load_newick"
    for rep in range(repeats):
        ctx.pop("tree", None)
        _watch["rep"] = rep
        rec = run_once(do_parse, ctx, args.tracemalloc)
        rec["max_rss_baseline_mb"] = rss_baseline
        if not args.resume_after:
            emit("load_newick", rep, rec)
        parsed = rec["outcome"] == "ok"
        if not parsed:
            break
    if not parsed and args.resume_after:
        return
    if not parsed:
        for name, _, _ in OPERATIONS:
            emit(name, 0, {"time_s": None, "outcome": "skipped_no_tree", "error": ""})
        return

    ctx["leaves"] = ctx["tree"].get_external()
    ctx["names"] = [leaf.name for leaf in ctx["leaves"]]

    # ---- 2. operations on the parsed tree ----
    plot_failed = False
    # Resuming after a watchdog kill: skip operations already recorded, up to and including
    # the killed one. Rooting needs the divergence-type tree, so rebuild it if we resume there.
    resume_seen = not args.resume_after
    if args.resume_after == "midpoint_root":
        ctx["tree"] = bt.io.load_newick(str(path), "divergence")
    for name, fn, max_n in OPERATIONS:
        if not resume_seen:
            resume_seen = name == args.resume_after
            continue
        if args.only_ops and name not in args.only_ops:
            continue
        _watch["op"] = name
        if name in args.uncap:
            max_n = 10**9  # cap lifted for this run (e.g. rooting after the fix)
        if name == "midpoint_root":
            # rooting refuses time-calibrated trees: swap in a divergence-type parse
            # (untimed setup) so the rooting ops are measured on a valid input
            try:
                ctx["tree"] = bt.io.load_newick(str(path), "divergence")
            except Exception as exc:  # e.g. RecursionError on deep trees
                emit(name, 0, {"time_s": None, "outcome": "skipped_setup_failed", "error": type(exc).__name__})
                emit("reroot", 0, {"time_s": None, "outcome": "skipped_setup_failed", "error": type(exc).__name__})
                break
        if args.n > max_n:
            emit(name, 0, {"time_s": None, "outcome": "skipped_size_cap", "error": ""})
            continue
        if name.startswith("render_") and (plot_failed or "fig" not in ctx):
            emit(name, 0, {"time_s": None, "outcome": "skipped_no_figure", "error": ""})
            continue
        # render_* consumes the figure; rooting ops are slow and stateful: one timed call each
        single = name.startswith(("render_", "plot_", "midpoint_root", "reroot"))
        n_warm = 0 if single else warmups
        n_rep = 1 if single else repeats
        _watch["rep"] = 0  # a kill during warm-up is recorded as rep 0
        for _ in range(n_warm):
            run_once(fn, ctx, False)
        for rep in range(n_rep):
            rec = run_once(fn, ctx, args.tracemalloc)
            emit(name, rep, rec)
            if rec["outcome"] != "ok":
                break
        plot_failed = name.startswith("plot_") and rec["outcome"] != "ok"
        if name.startswith("plot_") and plot_failed:
            import matplotlib.pyplot as plt

            plt.close("all")


def use_baltic_path(path: str | None) -> None:
    """Import baltic from this directory instead of the installed checkout (before the first import)."""
    if path:
        sys.path.insert(0, str(Path(path).resolve()))


def patch_hashes() -> dict:
    """SHA-256 of each file in benchmarks/patches/, so a result names the exact fix it ran against."""
    out = {}
    for f in sorted((HERE / "patches").glob("*.patch")):
        out[f.name] = hashlib.sha256(f.read_bytes()).hexdigest()[:16]
    return out


def environment_record(label: str) -> dict:
    import matplotlib
    import baltic

    commit = subprocess.run(
        ["git", "-C", str(HERE), "rev-parse", "--short", "HEAD"],
        capture_output=True,
        text=True,
    ).stdout.strip()
    dirty = bool(
        subprocess.run(
            ["git", "-C", str(HERE), "status", "--porcelain", "--", "../baltic"],
            capture_output=True,
            text=True,
        ).stdout.strip()
    )
    return {
        "label": label,
        "git_commit": commit,
        "baltic_dirty": dirty,
        "baltic_is_repo_checkout": Path(baltic.__file__).samefile(HERE.parent / "baltic" / "__init__.py"),
        "baltic_path": str(Path(baltic.__file__).resolve().parent),
        "patches": patch_hashes(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "matplotlib": matplotlib.__version__,
        "machine": platform.machine(),
        "platform": platform.platform(),
        "seed": SEED,
        "op_timeout_s": OP_TIMEOUT_S,
        "watchdog_grace_s": WATCHDOG_GRACE_S,
    }


def run_worker(cmd: list[str], results: Path, shape: str, n: int, label: str) -> tuple[subprocess.Popen, str | None]:
    """Run one worker; kill it if a single operation exceeds the budget plus grace.

    Returns the finished process and the name of the killed operation (None if it was
    not killed). A kill is recorded as a timeout row so the gap is visible in the results.
    """
    state_path = results.with_suffix(".state")
    state_path.write_text(json.dumps({"op": None}))
    proc = subprocess.Popen(cmd)
    while proc.poll() is None:
        time.sleep(2.0)
        try:
            state = json.loads(state_path.read_text())
        except (OSError, ValueError):
            continue  # worker mid-write; look again next poll
        if state.get("op") and time.time() - state["wall_start"] > OP_TIMEOUT_S + WATCHDOG_GRACE_S:
            proc.kill()
            proc.wait()
            elapsed = time.time() - state["wall_start"]
            with results.open("a") as handle:
                handle.write(json.dumps({
                    "shape": shape, "n": n, "label": label, "op": state["op"], "rep": state["rep"],
                    "time_s": elapsed, "outcome": "timeout", "error": "hard_kill_by_watchdog",
                }) + "\n")
            return proc, state["op"]
    return proc, None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--shape", help=argparse.SUPPRESS)
    parser.add_argument("--n", type=int, help=argparse.SUPPRESS)
    parser.add_argument("--out", help=argparse.SUPPRESS)
    parser.add_argument("--shapes", nargs="+", default=list(SHAPES), choices=SHAPES)
    parser.add_argument("--sizes", type=int, nargs="+", default=list(DEFAULT_SIZES))
    parser.add_argument("--min-n", type=int, default=0)
    parser.add_argument("--max-n", type=int, default=10**9)
    parser.add_argument("--label", default=None, help="results file stem (default: git commit)")
    parser.add_argument("--recursion-limit", type=int, default=0, help="sensitivity analysis")
    parser.add_argument("--tracemalloc", action="store_true")
    parser.add_argument("--baltic-path", default=None, help="directory containing a baltic package to use instead of the installed one")
    parser.add_argument("--only-ops", nargs="+", default=[], help="run only these operations (after the parse)")
    parser.add_argument("--uncap", nargs="+", default=[], help="lift the size cap of these operations")
    parser.add_argument("--resume-after", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--force", action="store_true", help="overwrite existing cells")
    args = parser.parse_args()

    if args.worker:
        worker(args)
        return

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    use_baltic_path(args.baltic_path)
    env = environment_record("")
    label = args.label or env["git_commit"]
    env["label"] = label
    RESULT_DIR.mkdir(parents=True, exist_ok=True)
    results = RESULT_DIR / f"{label}.jsonl"
    (RESULT_DIR / f"{label}.env.json").write_text(json.dumps(env, indent=1))

    done: set[tuple[str, int]] = set()
    if results.exists():
        for line in results.read_text().splitlines():
            rec = json.loads(line)
            done.add((rec["shape"], rec["n"]))
        if done and not args.force:
            logger.info("%d cells already in %s; skipping them (--force to redo)", len(done), results.name)

    for shape in args.shapes:
        for n in args.sizes:
            if not args.min_n <= n <= args.max_n:
                continue
            if (shape, n) in done and not args.force:
                continue
            if not (TREE_DIR / f"{shape}_{n}.nwk").exists():
                logger.warning("missing tree %s_%d; run gen_trees.py first", shape, n)
                continue
            logger.info("cell %s n=%d", shape, n)
            cmd = [sys.executable, str(Path(__file__).resolve()), "--worker",
                   "--shape", shape, "--n", str(n), "--out", str(results), "--label", label]
            if args.recursion_limit:
                cmd += ["--recursion-limit", str(args.recursion_limit)]
            if args.tracemalloc:
                cmd.append("--tracemalloc")
            if args.baltic_path:
                cmd += ["--baltic-path", args.baltic_path]
            if args.only_ops:
                cmd += ["--only-ops", *args.only_ops]
            if args.uncap:
                cmd += ["--uncap", *args.uncap]
            proc, killed = run_worker(cmd, results, shape, n, label)
            while killed:  # the killed op is already recorded; resume with the ones after it
                if killed == "load_newick":
                    break
                logger.warning("watchdog killed %s n=%d during %s; resuming after it", shape, n, killed)
                proc, killed = run_worker(cmd + ["--resume-after", killed], results, shape, n, label)
            if proc.returncode not in (0, -signal.SIGKILL):  # segfault / OOM-kill: record so the gap is visible
                logger.error("worker for %s n=%d exited with %d", shape, n, proc.returncode)
                with results.open("a") as handle:
                    handle.write(json.dumps({
                        "shape": shape, "n": n, "label": label, "op": "WORKER",
                        "rep": 0, "time_s": None, "outcome": f"worker_exit_{proc.returncode}",
                        "error": "", "recursion_limit": args.recursion_limit or None,
                    }) + "\n")


if __name__ == "__main__":
    main()
