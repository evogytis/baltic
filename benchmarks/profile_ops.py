"""cProfile one baltic operation on one generated tree; write a text summary under out/profiles/.

Profiling overhead distorts absolute times: read the relative shares and the call counts,
not the seconds. Exploratory (not pre-specified). Usage:

    python profile_ops.py --shape yule --n 10000 --op load_newick
    python profile_ops.py --shape caterpillar --n 1000 --op min_recursion_limit
"""
from __future__ import annotations

import argparse
import cProfile
import io
import pstats
import sys
from pathlib import Path

import baltic as bt

ROOT = Path(__file__).resolve().parent
TREES = ROOT / "out" / "trees"
OUT = ROOT / "out" / "profiles"


def find_min_limit(path: Path) -> int:
    """Smallest recursion limit at which load_newick succeeds (binary search)."""
    lo, hi = 200, 9001
    while lo < hi:
        mid = (lo + hi) // 2
        sys.setrecursionlimit(mid)
        try:
            bt.io.load_newick(str(path), "time", absoluteTime=True)
            hi = mid
        except RecursionError:
            lo = mid + 1
    sys.setrecursionlimit(9001)
    return lo


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--shape", required=True)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--op", required=True, choices=["load_newick", "reroot", "midpoint_root", "min_recursion_limit"])
    args = ap.parse_args()
    path = TREES / f"{args.shape}_{args.n}.nwk"
    OUT.mkdir(parents=True, exist_ok=True)
    stem = f"{args.op}_{args.shape}_{args.n}"

    if args.op == "min_recursion_limit":
        limit = find_min_limit(path)
        text = f"min recursion limit for load_newick on {args.shape} n={args.n}: {limit} ({limit / args.n:.2f} per tip level)\n"
        (OUT / f"{stem}.txt").write_text(text)
        print(text, end="")
        return

    if args.op == "load_newick":
        fn = lambda: bt.io.load_newick(str(path), "time", absoluteTime=True)
    else:
        tree = bt.io.load_newick(str(path), "divergence")  # rooting refuses time-calibrated trees
        fn = tree.reroot if args.op == "reroot" else tree.midpoint_root

    prof = cProfile.Profile()
    prof.enable()
    fn()
    prof.disable()
    prof.dump_stats(str(OUT / f"{stem}.prof"))
    buf = io.StringIO()
    for key in ("tottime", "cumulative"):
        buf.write(f"=== sorted by {key} ===\n")
        pstats.Stats(prof, stream=buf).sort_stats(key).print_stats(18)
    (OUT / f"{stem}.txt").write_text(buf.getvalue())
    print(f"wrote {stem}")


if __name__ == "__main__":
    main()
