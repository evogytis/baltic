"""
Run the replicated experiment from a schedule written by ``make_schedule.py``.

Parent mode launches one worker process per schedule row (a tree, a patch condition, a
replicate, and the operations to time) and appends JSON lines to
``out/replicated/<label>.jsonl``. Worker mode (``--worker``) imports the condition's package
copy (``out/pkg_<ABC>/``, from ``build_conditions.sh``), times a canary, parses the tree,
times each operation once, records an output fingerprint for each, and times the canary again.

Parallelism: serial-tier rows (and the bias check's concurrency-1 half) run one at a time; other
rows run in a pool of ``--workers``, in schedule order, subject to a memory budget so that
several large trees are never resident at once. Each row records how many workers were running
when it started and on average while it ran.

Failures are results: a timeout, RecursionError or MemoryError is recorded as an outcome. The
signal-based 900 s limit cannot interrupt one long C call, so the parent also kills a worker
whose current operation exceeds the limit plus a grace period, records a timeout, and starts a
new worker for the row's remaining operations. A row is complete when a ``__ROW_DONE__``
record is in the results file; a re-run skips complete rows (``--retry-failed`` redoes failed ones).

    python run_replicated.py --schedule out/replicated/schedule_pilot.csv --workers 1 --dry-run
    caffeinate -i python run_replicated.py --schedule out/replicated/schedule_main.csv --workers 4
"""

from __future__ import annotations

import argparse
import csv
import gc
import hashlib
import json
import logging
import os
import platform
import signal
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

import run_benchmarks as rb

logger = logging.getLogger("benchmarks.replicated")

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE / "out" / "replicated"
SERIAL_TIERS = ("serial", "pilot", "bias_c1")
ROW_DONE = "__ROW_DONE__"
ROW_INFO = "__ROW__"
CANARY_TREE = "coalescent_1000.nwk"
CANARY_CALLS = 20
RSS_BUDGET_MB = 26_000  # of 36 GB: leave room for the OS and the parent


# ---------------------------------------------------------------------------
# Output fingerprints (worker side). Untimed; computed after each operation.
# ---------------------------------------------------------------------------


def _tip_hash(name: str) -> int:
    """64-bit hash of a tip name, XOR-combined into an order-independent tip-set hash."""
    return int.from_bytes(hashlib.blake2b(name.encode(), digest_size=8).digest(), "big")


def _digest(obj: Any) -> str:
    return hashlib.sha256(repr(obj).encode()).hexdigest()[:16]


def tree_fingerprint(tree, heights: bool) -> tuple[str, list[str]]:
    """
    Hash every branch as (tip-set hash, tip name, length[, height]), independent of branch order.

    Returns the digest and the sorted tip-set hashes of the root's children (for rooting checks).
    A post-order walk with an explicit stack: caterpillar trees are too deep for recursion.
    """
    tipset: dict[int, int] = {}
    entries = []
    stack = [(tree.root, False)]
    while stack:
        branch, visited = stack.pop()
        if branch.is_leaf():
            tipset[id(branch)] = _tip_hash(branch.name)
            children = []
        else:
            children = list(branch.children)
            if not visited:
                stack.append((branch, True))
                stack.extend((c, False) for c in children)
                continue
            combined = 0
            for child in children:
                combined ^= tipset[id(child)]
            tipset[id(branch)] = combined
        length = -1.0 if branch.length is None else round(branch.length, 9)
        entry = (f"{tipset[id(branch)]:016x}", branch.name if branch.is_leaf() else "", length)
        if heights:
            entry += (round(branch.height, 9),)
        entries.append(entry)
    entries.sort()
    root_children = sorted(f"{tipset[id(c)]:016x}" for c in getattr(tree.root, "children", []))
    return _digest(entries), root_children


def coordinate_fingerprint(tree) -> str:
    """Hash of every branch's plotted (x, y), in the tree's stored branch order."""
    coords = []
    for b in tree.Objects:
        x, y = getattr(b, "x", None), getattr(b, "y", None)
        coords.append((b.index, None if x is None else round(x, 6), None if y is None else round(y, 6)))
    return _digest(coords)


# ---------------------------------------------------------------------------
# Operations (worker side)
# ---------------------------------------------------------------------------


def op_find_mrca(ctx: dict) -> None:
    """100 seeded MRCA queries; the same pairs in every condition and replicate."""
    names = ctx["names"]
    pairs = np.random.default_rng([rb.SEED, ctx["n"], 7]).integers(0, len(names), (100, 2))
    found = []
    for a, b in pairs:
        if a != b:
            mrca = ctx["tree"].find_MRCA(names[a], names[b])
            found.append((round(mrca.height, 9), mrca.index))
    ctx["found"] = found


def op_sort_branches(ctx: dict) -> None:
    ctx["tree"].sort_branches()


def fingerprint(op: str, ctx: dict) -> dict:
    """Return the output fingerprint fields for an operation that just ran (untimed)."""
    tree = ctx["tree"]
    if op in ("load_newick", "traverse_tree"):
        return {"fingerprint": tree_fingerprint(tree, heights=True)[0]}
    if op == "get_external":
        return {"fingerprint": _digest([leaf.name for leaf in tree.get_external()])}
    if op == "find_MRCA_x100":
        return {"fingerprint": _digest(ctx["found"])}
    if op.startswith("plot_tree_"):
        return {"fingerprint": coordinate_fingerprint(tree)}
    if op == "sort_branches":
        digest = tree_fingerprint(tree, heights=True)[0]
        return {"fingerprint": _digest((digest, [leaf.name for leaf in tree.get_external()]))}
    if op == "midpoint_root":
        digest, root_split = tree_fingerprint(tree, heights=False)
        return {"fingerprint": digest, "root_split": root_split}
    return {}


# ---------------------------------------------------------------------------
# Worker
# ---------------------------------------------------------------------------


def time_canary(tree) -> float:
    """Median seconds of ``traverse_tree`` on the 1,000-tip canary tree (code no patch touches)."""
    times = []
    for _ in range(CANARY_CALLS):
        start = time.perf_counter_ns()
        tree.traverse_tree()
        times.append((time.perf_counter_ns() - start) / 1e9)
    return float(np.median(times))


def worker(args: argparse.Namespace) -> None:
    """Run one schedule row (or the remaining operations of one) and write its records."""
    row = json.loads(args.row)
    cond, n, shape = row["cond"], int(row["n"]), row["shape"]
    pkg = Path(args.pkg_root) / f"pkg_{cond}"
    rb.use_baltic_path(str(pkg))
    import baltic as bt

    if f"/pkg_{cond}/" not in str(Path(bt.__file__).resolve()):
        raise SystemExit(f"condition {cond}: imported baltic from {bt.__file__}, not {pkg}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rb.OP_TIMEOUT_S = args.op_timeout_s
    signal.signal(signal.SIGALRM, rb._on_alarm)
    rb._watch["state"] = args.state

    out = Path(args.out).open("a")
    base = {k: row[k] for k in ("row_id", "tier", "shape", "n", "cond", "rep", "pos")}
    base["segment"] = args.segment

    def emit(op: str, record: dict) -> None:
        out.write(json.dumps({**base, "op": op, **record}) + "\n")
        out.flush()

    tree_dir = Path(args.tree_dir)
    path = str(tree_dir / f"{shape}_{n}.nwk")
    ops = list(args.ops)

    canary_tree = bt.io.load_newick(str(tree_dir / CANARY_TREE), "time", absoluteTime=True)
    canary_start = time_canary(canary_tree)

    ctx: dict = {"n": n}
    timed_ops = [o for o in ops if o != "midpoint_root"]

    def run_op(name: str, fn) -> dict:
        rb._watch["op"], rb._watch["rep"] = name, 0
        rec = rb.run_once(fn, ctx, False)
        if rec["outcome"] == "ok":
            rec.update(fingerprint(name, ctx))
        emit(name, rec)
        return rec

    # ---- 1. time-calibrated parse (timed if load_newick is requested; otherwise untimed setup) ----
    tree_ok = True
    if timed_ops:

        def do_parse(c: dict) -> None:
            c["tree"] = bt.io.load_newick(path, "time", absoluteTime=True)

        if "load_newick" in ops:
            tree_ok = run_op("load_newick", do_parse)["outcome"] == "ok"
            timed_ops.remove("load_newick")
        else:
            try:
                do_parse(ctx)
            except Exception as exc:  # recorded below as skipped operations
                tree_ok = False
                logger.error("setup parse failed: %s", type(exc).__name__)
        if not tree_ok:
            for name in timed_ops:
                emit(name, {"time_s": None, "outcome": "skipped_no_tree", "error": ""})
            timed_ops = []
        else:
            ctx["leaves"] = ctx["tree"].get_external()
            ctx["names"] = [leaf.name for leaf in ctx["leaves"]]

    # ---- 2. read-only and layout operations ----
    fns = {
        "traverse_tree": rb.op_traverse,
        "get_external": rb.op_get_external,
        "find_MRCA_x100": op_find_mrca,
        "plot_tree_rectangular": lambda c: rb._plot(c, "rectangular"),
        "plot_tree_unrooted": lambda c: rb._plot(c, "unrooted"),
        "sort_branches": op_sort_branches,
    }
    for name in timed_ops:
        run_op(name, fns[name])
        if name.startswith("plot_tree_"):
            plt.close("all")
            ctx.pop("fig", None)
        gc.collect()

    # ---- 3. rooting last: it needs a divergence-type tree and replaces the tree ----
    if "midpoint_root" in ops:
        ctx.pop("tree", None)
        ctx.pop("leaves", None)
        gc.collect()
        try:
            ctx["tree"] = bt.io.load_newick(path, "divergence")
        except Exception as exc:
            emit("midpoint_root", {"time_s": None, "outcome": "skipped_setup_failed", "error": type(exc).__name__})
        else:
            run_op("midpoint_root", rb.op_midpoint_root)

    canary_end = time_canary(canary_tree)
    emit(
        ROW_INFO,
        {
            "canary_start_s": canary_start,
            "canary_end_s": canary_end,
            "max_rss_mb": rb.max_rss_mb(),
            "baltic_file": str(Path(bt.__file__).resolve()),
            "python": platform.python_version(),
        },
    )


# ---------------------------------------------------------------------------
# Parent
# ---------------------------------------------------------------------------

_machine_cache: dict = {"t": 0.0, "value": {}}


def machine_state() -> dict:
    """AC-power flag and thermal note from ``pmset`` (cached 30 s; empty if unavailable)."""
    if time.time() - _machine_cache["t"] < 30:
        return _machine_cache["value"]
    value: dict = {}
    try:
        batt = subprocess.run(["pmset", "-g", "batt"], capture_output=True, text=True, timeout=5).stdout
        therm = subprocess.run(["pmset", "-g", "therm"], capture_output=True, text=True, timeout=5).stdout
        value = {"ac_power": "AC Power" in batt, "thermal": " ".join(therm.split())[:160]}
    except (OSError, subprocess.SubprocessError):
        pass
    _machine_cache.update(t=time.time(), value=value)
    return value


def read_schedule(path: Path) -> list[dict]:
    """Read schedule rows in dispatch order."""
    with path.open() as handle:
        rows = list(csv.DictReader(handle))
    for r in rows:
        r["n"], r["rep"], r["pos"], r["est_rss_mb"] = int(r["n"]), int(r["rep"]), int(r["pos"]), int(r["est_rss_mb"])
        r["est_s"] = float(r["est_s"])
        r["ops"] = r["ops"].split(";")
    ids = [r["row_id"] for r in rows]
    if len(set(ids)) != len(ids):
        raise SystemExit("schedule has duplicate row ids; results would collide")
    return sorted(rows, key=lambda r: r["pos"])


def completed_rows(results: Path, retry_failed: bool) -> set[str]:
    """Row ids with a ``__ROW_DONE__`` record (failed rows only count when not retrying)."""
    done: set[str] = set()
    if results.exists():
        for line in results.read_text().splitlines():
            rec = json.loads(line)
            if rec["op"] == ROW_DONE and (rec["status"] == "ok" or not retry_failed):
                done.add(rec["row_id"])
    return done


def check_inputs(rows: list[dict], pkg_root: Path, tree_dir: Path) -> list[str]:
    """Return problems (missing trees or package copies) for the pending rows."""
    problems = []
    for cond in sorted({r["cond"] for r in rows}):
        if not (pkg_root / f"pkg_{cond}" / "baltic" / "__init__.py").exists():
            problems.append(f"missing package copy pkg_{cond} (run build_conditions.sh)")
    for key in sorted({(r["shape"], r["n"]) for r in rows}):
        if not (tree_dir / f"{key[0]}_{key[1]}.nwk").exists():
            problems.append(f"missing tree {key[0]}_{key[1]}.nwk (run gen_trees.py)")
    if not (tree_dir / CANARY_TREE).exists():
        problems.append(f"missing canary tree {CANARY_TREE}")
    return problems


class Job:
    """One running worker process for (a segment of) a schedule row."""

    def __init__(self, row: dict, ops: list[str], segment: int, args, run_dir: Path, concurrency_start: int):
        self.row, self.ops, self.segment = row, ops, segment
        self.out = run_dir / "rows" / f"{row['row_id']}.jsonl"
        self.state = run_dir / "state" / f"{row['row_id']}.json"
        self.state.write_text(json.dumps({"op": None}))
        self.concurrency_start = concurrency_start
        self.samples: list[int] = []
        cmd = [
            sys.executable, str(Path(__file__).resolve()), "--worker",
            "--row", json.dumps({k: row[k] for k in ("row_id", "tier", "shape", "n", "cond", "rep", "pos")}),
            "--ops", *ops, "--segment", str(segment), "--out", str(self.out), "--state", str(self.state),
            "--pkg-root", str(args.pkg_root), "--tree-dir", str(args.tree_dir),
            "--op-timeout-s", str(args.worker_timeout_s or args.op_timeout_s),
        ]
        self.started = time.time()
        self.proc = subprocess.Popen(cmd)
        self.killed_op: str | None = None

    def over_budget(self, limit_s: float) -> str | None:
        """Return the running operation's name if it has exceeded ``limit_s``."""
        try:
            state = json.loads(self.state.read_text())
        except (OSError, ValueError):
            return None
        if state.get("op") and time.time() - state["wall_start"] > limit_s:
            self.elapsed_at_kill = time.time() - state["wall_start"]
            self.killed_rep = state.get("rep", 0)
            return state["op"]
        return None


def append_row(results: Path, job: Job, status: str, machine: dict) -> None:
    """Merge a finished row's records into the results file (single writer), then its ROW_DONE record."""
    mean_conc = sum(job.samples) / len(job.samples) if job.samples else job.concurrency_start
    extra = {"attempt": job.row_started, "concurrency_start": job.concurrency_start, "concurrency_mean": round(mean_conc, 2), **machine}
    with results.open("a") as handle:
        if job.out.exists():
            for line in job.out.read_text().splitlines():
                handle.write(json.dumps({**json.loads(line), **extra}) + "\n")
        done = {"op": ROW_DONE, "row_id": job.row["row_id"], "tier": job.row["tier"], "status": status,
                "wall_s": round(time.time() - job.row_started, 2), "finished": time.time(), **extra}
        handle.write(json.dumps(done) + "\n")
        handle.flush()
    if job.out.exists():
        job.out.unlink()  # merged above; the temporary per-row file is no longer needed


def run_group(rows: list[dict], workers: int, args, run_dir: Path, results: Path, heartbeat: Path, state: dict) -> None:
    """Run ``rows`` through a pool of ``workers``, in order, within the memory budget."""
    limit = rb.OP_TIMEOUT_S + rb.WATCHDOG_GRACE_S
    pending = list(rows)
    running: list[Job] = []
    last_beat = 0.0
    while pending or running:
        while pending and len(running) < workers:
            need = sum(j.row["est_rss_mb"] for j in running) + pending[0]["est_rss_mb"]
            if running and need > args.rss_budget_mb:
                break  # keep schedule order: wait for memory rather than skip ahead
            row = pending.pop(0)
            job = Job(row, row["ops"], 0, args, run_dir, len(running) + 1)
            job.row_started = time.time()
            job.machine = machine_state()
            running.append(job)
            logger.info("start %s (%d running)", row["row_id"], len(running))
        for job in list(running):
            job.samples.append(len(running))
            code = job.proc.poll()
            killed = None
            if code is None:
                killed = job.over_budget(limit)
                if killed:
                    job.proc.kill()
                    job.proc.wait()
                    code = job.proc.returncode
            if code is None:
                continue
            if killed:
                logger.warning("watchdog killed %s during %s after %.0f s", job.row["row_id"], killed, job.elapsed_at_kill)
                rec = {"row_id": job.row["row_id"], "tier": job.row["tier"], "shape": job.row["shape"], "n": job.row["n"],
                       "cond": job.row["cond"], "rep": job.row["rep"], "pos": job.row["pos"], "segment": job.segment,
                       "op": killed, "time_s": job.elapsed_at_kill, "outcome": "timeout", "error": "hard_kill_by_watchdog"}
                with job.out.open("a") as handle:
                    handle.write(json.dumps(rec) + "\n")
                rest = job.ops[job.ops.index(killed) + 1:]
                if killed == "load_newick":  # no tree for the others
                    with job.out.open("a") as handle:
                        for name in rest:
                            handle.write(json.dumps({**{k: rec[k] for k in rec if k not in ("op", "time_s", "outcome", "error")},
                                                     "op": name, "time_s": None, "outcome": "skipped_no_tree", "error": ""}) + "\n")
                    rest = []
                if rest:  # continue the row with a fresh worker for the remaining operations
                    new = Job(job.row, rest, job.segment + 1, args, run_dir, job.concurrency_start)
                    new.row_started, new.machine, new.samples = job.row_started, job.machine, job.samples
                    running[running.index(job)] = new
                    continue
            status = "ok" if code == 0 or killed else "failed"
            if status == "failed":
                logger.error("worker for %s exited with %s", job.row["row_id"], code)
                with job.out.open("a") as handle:
                    handle.write(json.dumps({"row_id": job.row["row_id"], "tier": job.row["tier"], "shape": job.row["shape"],
                                             "n": job.row["n"], "cond": job.row["cond"], "rep": job.row["rep"], "pos": job.row["pos"],
                                             "segment": job.segment, "op": "WORKER", "time_s": None,
                                             "outcome": f"worker_exit_{code}", "error": ""}) + "\n")
            append_row(results, job, status, job.machine)
            running.remove(job)
            state["done"] += 1
            logger.info("done %s [%s] (%d/%d)", job.row["row_id"], status, state["done"], state["total"])
        if time.time() - last_beat > 10:
            heartbeat.write_text(json.dumps({"time": time.time(), "done": state["done"], "total": state["total"],
                                             "running": [j.row["row_id"] for j in running]}))
            last_beat = time.time()
        time.sleep(0.5)


def parent(args: argparse.Namespace) -> None:
    """Read the schedule, validate inputs, and run (or dry-run) the pending rows."""
    schedule = Path(args.schedule).resolve()
    meta = json.loads(schedule.with_suffix(".json").read_text())
    label = args.label or meta["label"]
    run_dir = Path(args.results_dir).resolve()
    for sub in ("rows", "state"):
        (run_dir / sub).mkdir(parents=True, exist_ok=True)
    results = run_dir / f"{label}.jsonl"
    if hashlib.sha256(schedule.read_bytes()).hexdigest() != meta["csv_sha256"]:
        raise SystemExit("schedule CSV does not match its recorded SHA-256 (edited after creation?)")

    rows = read_schedule(schedule)
    if args.tier:
        rows = [r for r in rows if r["tier"] in args.tier]
    done = completed_rows(results, args.retry_failed)
    if args.redo_file:
        redo = {line.strip() for line in Path(args.redo_file).read_text().splitlines() if line.strip()}
        unknown = redo - {r["row_id"] for r in rows}
        if unknown:
            raise SystemExit(f"--redo-file names rows not in the schedule: {sorted(unknown)[:3]}")
        done -= redo
    pending = [r for r in rows if r["row_id"] not in done]
    if args.limit_rows:
        pending = pending[: args.limit_rows]
    logger.info("%d rows in schedule (after tier filter), %d complete, %d pending", len(rows), len(rows) - len(pending), len(pending))

    problems = check_inputs(pending, Path(args.pkg_root).resolve(), Path(args.tree_dir).resolve())
    if problems:
        raise SystemExit("cannot start:\n  " + "\n  ".join(problems))
    groups: list[tuple[int, list[dict]]] = []
    for tier in dict.fromkeys(r["tier"] for r in pending):  # tiers in first-appearance (schedule) order
        group = [r for r in pending if r["tier"] == tier]
        per_tier = dict(item.split("=") for item in args.tier_workers)
        groups.append((1 if tier in SERIAL_TIERS else int(per_tier.get(tier, args.workers)), group))
    if args.dry_run:
        for workers, group in groups:
            est = sum(r["est_s"] for r in group) / (1 if workers == 1 else 0.875 * workers)
            print(f"tier {group[0]['tier']:9s} rows {len(group):5d}  workers {workers}  est. wall {est / 3600:.2f} h")
        for r in pending[:3]:
            print("first rows:", r["row_id"], r["ops"])
        print("dry run: nothing started")
        return

    rb.OP_TIMEOUT_S = args.op_timeout_s
    rb.WATCHDOG_GRACE_S = args.watchdog_grace_s
    pid_file = run_dir / f"{label}.pid"
    pid_file.write_text(str(os.getpid()))
    env_path = run_dir / f"{label}.env.json"
    if not env_path.exists():
        import matplotlib

        pkgs = {p.parent.name: p.read_text().split() for p in sorted(Path(args.pkg_root).resolve().glob("pkg_*/PATCHES.txt"))}
        env_path.write_text(json.dumps({
            "label": label, "schedule": meta, "workers": args.workers, "rss_budget_mb": args.rss_budget_mb,
            "op_timeout_s": args.op_timeout_s, "watchdog_grace_s": rb.WATCHDOG_GRACE_S,
            "python": platform.python_version(), "numpy": np.__version__, "matplotlib": matplotlib.__version__,
            "platform": platform.platform(), "machine": machine_state(), "packages": pkgs,
        }, indent=1))
    if machine_state().get("ac_power") is False:
        logger.warning("the machine reports no AC power; timings on battery are not comparable. Plug in before the real run.")
    state = {"done": 0, "total": len(pending)}
    heartbeat = run_dir / f"{label}.heartbeat.json"
    try:
        for workers, group in groups:
            logger.info("tier %s: %d rows, %d worker(s)", group[0]["tier"], len(group), workers)
            run_group(group, workers, args, run_dir, results, heartbeat, state)
    except KeyboardInterrupt:
        logger.error("interrupted; running rows are discarded and will be redone on resume")
        raise SystemExit(130)
    finally:
        pid_file.unlink(missing_ok=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--schedule", help="schedule CSV from make_schedule.py")
    parser.add_argument("--label", default=None, help="results file stem (default: the schedule's label)")
    parser.add_argument("--workers", type=int, default=1, help="pool size for non-serial tiers")
    parser.add_argument("--tier", nargs="+", default=None, help="run only these tiers")
    parser.add_argument("--tier-workers", nargs="+", default=[], metavar="TIER=W",
                        help="pool size for one tier, e.g. parallel_mem=2 (default: --workers)")
    parser.add_argument("--limit-rows", type=int, default=0, help="run only the first N pending rows")
    parser.add_argument("--rss-budget-mb", type=int, default=RSS_BUDGET_MB)
    parser.add_argument("--retry-failed", action="store_true")
    parser.add_argument("--redo-file", default=None, help="text file of row ids to run again (e.g. canary-flagged rows); "
                        "the analysis keeps only each row's latest attempt")
    parser.add_argument("--dry-run", action="store_true", help="validate inputs and print the plan; start nothing")
    parser.add_argument("--results-dir", default=str(OUT_DIR))
    parser.add_argument("--pkg-root", default=str(HERE / "out"))
    parser.add_argument("--tree-dir", default=str(HERE / "out" / "trees"))
    parser.add_argument("--op-timeout-s", type=int, default=rb.OP_TIMEOUT_S)
    parser.add_argument("--watchdog-grace-s", type=int, default=rb.WATCHDOG_GRACE_S)
    parser.add_argument("--worker-timeout-s", type=int, default=0, help=argparse.SUPPRESS)  # tests: lets the watchdog fire first
    # worker-only
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--row", help=argparse.SUPPRESS)
    parser.add_argument("--ops", nargs="+", help=argparse.SUPPRESS)
    parser.add_argument("--segment", type=int, default=0, help=argparse.SUPPRESS)
    parser.add_argument("--out", help=argparse.SUPPRESS)
    parser.add_argument("--state", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        # no log configuration in workers: library INFO logging inside a timed call would distort timings
        worker(args)
    else:
        logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
        if not args.schedule:
            parser.error("--schedule is required")
        parent(args)


if __name__ == "__main__":
    main()
