"""
Write the randomised schedule for the replicated experiment (``EXPERIMENT_DESIGN.md``).

One schedule row is one worker process: a (tree, condition, replicate) with the list of
operations that worker times. Conditions are ``ABC`` patch codes (A = slice fix, B =
suffix-sum fix, C = two-pass rooting; ``000`` is the original code, before the fixes entered the library). The row set follows
the "Conditions run for each operation" table of the design, plus the null-effect check
(all eight conditions, every operation, coalescent trees of 1,000 and 3,162 tips).

Two tiers (see "Parallel execution" in the design):

* ``serial``   the cells behind the primary hypotheses H1 and H2; run alone.
* ``parallel`` everything else; run in a bounded pool.

Dispatch order is seeded: serial rows are shuffled among themselves; parallel rows are
blocked by tree, block order shuffled, and rows shuffled within each block, so conditions
are interleaved in time. ``--pilot`` writes the pilot (3 replicates, 4 small trees, conditions
000 and 111); ``--bias-check`` writes the concurrency bias check (coalescent, 31,623 tips,
load_newick, 000 vs 110, run once at concurrency 1 and once at the chosen concurrency).

Writes ``out/replicated/schedule_<label>.csv`` and ``schedule_<label>.json`` (seed, design
parameters, SHA-256 of the CSV). Nothing here runs any benchmark.

    python make_schedule.py --label main --seed 20261203
    python make_schedule.py --label main --seed 20261203 --estimate   # print cost, write nothing
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
import random
import statistics
from collections import defaultdict
from pathlib import Path

logger = logging.getLogger("benchmarks.schedule")

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE / "out" / "replicated"
RESULT_DIR = HERE / "out" / "results"

NONCAT = ("balanced", "yule", "coalescent")
SHAPES = NONCAT + ("caterpillar",)
SIZES = (100, 316, 1000, 3162, 10000, 31623, 100000, 316228, 1000000)
CONDITIONS = tuple(f"{a}{b}{c}" for a in "01" for b in "01" for c in "01")

# Operations in the order a worker runs them. Read-only operations come first and
# midpoint_root last, because rooting replaces the tree (a divergence-type parse).
OP_ORDER = (
    "load_newick",
    "traverse_tree",
    "get_external",
    "find_MRCA_x100",
    "plot_tree_rectangular",
    "plot_tree_unrooted",
    "sort_branches",
    "midpoint_root",
)
CONTROLS = ("traverse_tree", "get_external", "find_MRCA_x100")
# Which patch bits (A, B, C) can change each operation; used only for the cost estimate.
RELEVANT_BITS = {
    "load_newick": (0, 1),
    "plot_tree_rectangular": (1,),
    "plot_tree_unrooted": (1,),
    "sort_branches": (1,),
    "midpoint_root": (2,),
}
# Rough resident size per worker (MB) by tree size, from the fixed-code run's max RSS
# (about 10 GB at 1e6 tips, 4.3 GB at 316,228). The runner uses it to keep the pool in memory.
RSS_MB_BY_N = ((1000000, 10500), (316228, 4400), (100000, 1800), (0, 700))


def est_rss_mb(n: int) -> int:
    """Estimated resident size of one worker on a tree of ``n`` tips."""
    for threshold, mb in RSS_MB_BY_N:
        if n >= threshold:
            return mb
    return 700


def design_cells() -> dict[tuple[str, int, str], set[str]]:
    """Return {(shape, n, condition): set of operations} from the design table."""
    cells: dict[tuple[str, int, str], set[str]] = defaultdict(set)

    def add(ops, conds, shape, sizes):
        for n in sizes:
            for cond in conds:
                cells[(shape, n, cond)].update(ops)

    def upto(limit):
        return [n for n in SIZES if n <= limit]

    for shape in SHAPES:
        cat = shape == "caterpillar"
        # load_newick: C cannot matter (untouched code); 110 also goes to 1,000,000
        add(["load_newick"], ["000", "100", "010", "110"], shape, upto(3162 if cat else 100000))
        if not cat:
            add(["load_newick"], ["110"], shape, [316228, 1000000])
        # rooting: original code only where it finishes; fixed rooting to 1,000,000
        slow_limit = 1000 if cat else (3162 if shape == "coalescent" else 1000)
        add(["midpoint_root"], ["000", "010"], shape, upto(slow_limit))
        # The setup parse before rooting is untimed but still runs under the condition's package, so
        # without patch A it is the slow original parser (over 900 s at 316,228 tips). Beyond 10,000
        # tips rooting is therefore run under 101 and 111 (A is irrelevant to rooting; B is toggled).
        add(["midpoint_root"], ["001", "011"], shape, upto(3162 if cat else 10000))
        if not cat:
            add(["midpoint_root"], ["101", "111"], shape, [n for n in SIZES if n >= 31623])
        # coordinate-dependent operations (patch B)
        add(["sort_branches", "plot_tree_rectangular"], ["000", "010"], shape, upto(3162 if cat else 100000))
        # caterpillar unrooted layout takes about 724 s at 3,162 tips (18 s at 1,000): capped at 1,000
        add(["plot_tree_unrooted"], ["000", "010"], shape, upto(1000 if cat else 10000))
        # negative controls
        add(list(CONTROLS), ["000", "111"], shape, upto(3162 if cat else 100000))
    # null-effect check: every operation under all eight conditions on two coalescent trees
    for n in (1000, 3162):
        add(list(OP_ORDER), list(CONDITIONS), "coalescent", [n])
    return cells


def split_tiers(cells):
    """Return (serial_cells, parallel_cells); serial holds only the H1 and H2 operations."""
    serial: dict[tuple[str, int, str], set[str]] = {}
    parallel = {k: set(v) for k, v in cells.items()}
    h1 = [("coalescent", 100000, "000"), ("coalescent", 100000, "110")]
    h2 = [("coalescent", 3162, "000"), ("coalescent", 3162, "001")]
    for key, op in [(k, "load_newick") for k in h1] + [(k, "midpoint_root") for k in h2]:
        assert op in parallel[key], f"design cell {key} lacks {op}"
        parallel[key].discard(op)
        serial[key] = {op}
    parallel = {k: v for k, v in parallel.items() if v}
    return serial, parallel


def ordered(ops: set[str]) -> list[str]:
    """Sort an operation set into worker execution order."""
    return [op for op in OP_ORDER if op in ops]


def load_medians() -> dict[tuple[str, int, str], tuple[float | None, float | None]]:
    """Median time per (shape, n, op) from the single-run original and fixed results, if present."""
    out: dict[tuple[str, int, str], list[list[float]]] = defaultdict(lambda: [[], []])
    for i, name in enumerate(("e357bd55.jsonl", "fixed.jsonl")):
        path = RESULT_DIR / name
        if not path.exists():
            continue
        for line in path.read_text().splitlines():
            rec = json.loads(line)
            if rec.get("outcome") == "ok" and rec.get("time_s") is not None:
                out[(rec["shape"], rec["n"], rec["op"])][i].append(rec["time_s"])
    # reroot/midpoint_root rows were measured twice in the original harness; fixed-rooting adds more
    path = RESULT_DIR / "fixed-rooting.jsonl"
    if path.exists():
        for line in path.read_text().splitlines():
            rec = json.loads(line)
            if rec.get("outcome") == "ok" and rec.get("time_s") is not None:
                out[(rec["shape"], rec["n"], rec["op"])][1].append(rec["time_s"])
    return {k: (statistics.median(v[0]) if v[0] else None, statistics.median(v[1]) if v[1] else None) for k, v in out.items()}


def est_seconds_single(shape: str, n: int, cond: str, op: str, medians) -> float:
    """Cost estimate for one operation (see :func:`est_seconds`)."""
    orig, fixed = medians.get((shape, n, op), (None, None))
    if orig is None and fixed is None:
        return 0.0
    bits = RELEVANT_BITS.get(op, ())
    on = sum(int(cond[b]) for b in bits)
    if orig is None:
        return fixed
    if fixed is None or not bits or on == 0:
        return orig
    return fixed if on == len(bits) else (orig * fixed) ** 0.5


def est_seconds(shape: str, n: int, cond: str, ops: list[str], medians) -> float:
    """Crude single-replicate cost: original time if no relevant patch, fixed if all, else the geometric mean."""
    total = sum(est_seconds_single(shape, n, cond, op, medians) for op in ops)
    # untimed setup parses: a time-type parse when the row does not time load_newick but needs a
    # tree, and a divergence-type parse before rooting; each costs about one load_newick
    parse = est_seconds_single(shape, n, cond, "load_newick", medians)
    others = [o for o in ops if o not in ("load_newick", "midpoint_root")]
    total += parse * ((1 if others and "load_newick" not in ops else 0) + (1 if "midpoint_root" in ops else 0))
    return total + 2.0  # process start and canary


def build_rows(args) -> list[dict]:
    """Assemble schedule rows for the chosen mode."""
    rng = random.Random(args.seed)
    medians = load_medians()
    rows: list[dict] = []

    def emit(tier, cells):
        for (shape, n, cond), ops in cells.items():
            ops_list = ordered(ops)
            # optional: original-parser rows on big trees are memory-bandwidth-bound (slice copies);
            # give them their own tier so the runner can give it a smaller pool
            row_tier = tier
            if tier == "parallel" and args.membound_tier and cond[0] == "0" and "load_newick" in ops and n >= 31623:
                row_tier = "parallel_mem"
            for rep in range(args.reps):
                rows.append(
                    {
                        "tier": row_tier,
                        "shape": shape,
                        "n": n,
                        "cond": cond,
                        "rep": rep,
                        "ops": ";".join(ops_list),
                        "est_s": round(est_seconds(shape, n, cond, ops_list, medians), 2),
                        "est_rss_mb": est_rss_mb(n),
                    }
                )

    if args.pilot:
        trees = [("coalescent", 100), ("coalescent", 1000), ("balanced", 1000), ("caterpillar", 1000)]
        pilot_ops = {"load_newick", *CONTROLS, "plot_tree_rectangular", "plot_tree_unrooted", "sort_branches", "midpoint_root"}
        cells = {(s, n, c): set(pilot_ops) for s, n in trees for c in ("000", "111")}
        emit("pilot", cells)
        rng.shuffle(rows)
    elif args.bias_check:
        cells = {("coalescent", 31623, c): {"load_newick"} for c in ("000", "110")}
        emit("bias_c1", cells)
        emit("bias_cw", cells)
        by_tier = defaultdict(list)
        for r in rows:
            by_tier[r["tier"]].append(r)
        rows = []
        for tier in ("bias_c1", "bias_cw"):
            rng.shuffle(by_tier[tier])
            rows += by_tier[tier]
    else:
        serial, parallel = split_tiers(design_cells())
        emit("serial", serial)
        serial_rows = rows[:]
        rng.shuffle(serial_rows)
        rows = []
        emit("parallel", parallel)
        blocks: dict[tuple[str, int], list[dict]] = defaultdict(list)
        for r in rows:
            blocks[(r["shape"], r["n"])].append(r)
        keys = list(blocks)
        rng.shuffle(keys)
        parallel_rows = []
        for k in keys:
            rng.shuffle(blocks[k])
            parallel_rows += blocks[k]
        rows = serial_rows + parallel_rows
    for pos, r in enumerate(rows):
        r["pos"] = pos
        r["row_id"] = f"{r['tier']}-{r['shape']}-{r['n']}-{r['cond']}-r{r['rep']}"
    assert len({r["row_id"] for r in rows}) == len(rows), "duplicate row ids in the schedule"
    return rows


def summarise(rows: list[dict], workers: int) -> None:
    """Print row counts and the serial and pooled cost estimate."""
    by_tier = defaultdict(lambda: [0, 0.0])
    for r in rows:
        by_tier[r["tier"]][0] += 1
        by_tier[r["tier"]][1] += r["est_s"]
    for tier, (count, secs) in by_tier.items():
        wall = secs if tier in ("serial", "pilot", "bias_c1") else secs / (0.875 * workers)
        print(f"{tier:9s} rows {count:5d}  serial work {secs / 3600:6.2f} h   est. wall {wall / 3600:6.2f} h (workers={workers if tier not in ('serial', 'pilot', 'bias_c1') else 1})")
    total = sum(s for _, s in by_tier.values())
    print(f"total serial work {total / 3600:.2f} h  (crude estimate from single-run medians; the design's own figure is about 13 h)")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--label", default="main")
    parser.add_argument("--seed", type=int, required=True, help="schedule shuffle seed (recorded)")
    parser.add_argument("--reps", type=int, default=10)
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--bias-check", action="store_true")
    parser.add_argument("--membound-tier", action="store_true",
                        help="put original-parser rows on 31,623+ tips in their own tier, 'parallel_mem' (own pool size in the runner)")
    parser.add_argument("--workers", type=int, default=4, help="pool size assumed by the wall-time estimate")
    parser.add_argument("--out-dir", default=str(OUT_DIR), help="where to write the schedule (default out/replicated)")
    parser.add_argument("--estimate", action="store_true", help="print the cost summary and write nothing")
    args = parser.parse_args()
    if args.pilot and args.bias_check:
        parser.error("--pilot and --bias-check are exclusive")
    if args.pilot and args.reps == 10:
        args.reps = 3  # the design's pilot replicate count

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    rows = build_rows(args)
    summarise(rows, args.workers)
    if args.estimate:
        return
    out_dir = Path(args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / f"schedule_{args.label}.csv"
    if csv_path.exists():
        raise SystemExit(f"{csv_path} exists; refusing to overwrite a schedule (choose another --label)")
    fields = ["pos", "row_id", "tier", "shape", "n", "cond", "rep", "ops", "est_s", "est_rss_mb"]
    with csv_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    meta = {
        "label": args.label,
        "seed": args.seed,
        "reps": args.reps,
        "mode": "pilot" if args.pilot else "bias_check" if args.bias_check else "main",
        "n_rows": len(rows),
        "csv_sha256": hashlib.sha256(csv_path.read_bytes()).hexdigest(),
    }
    (out_dir / f"schedule_{args.label}.json").write_text(json.dumps(meta, indent=1))
    logger.info("wrote %s (%d rows, seed %d)", csv_path.name, len(rows), args.seed)


if __name__ == "__main__":
    main()
