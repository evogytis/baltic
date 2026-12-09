"""
Generate seeded synthetic Newick trees of increasing size for baltic benchmarks.

Shapes: balanced, yule, coalescent (Kingman), caterpillar. Every tip carries a
``|YYYY-MM-DD`` date suffix and a BEAST-style ``[&...]`` comment; internal nodes carry
``posterior`` and ``rate`` comments, so the parser's date regex and annotation code
are exercised. Dates and annotations are random and independent of topology
(this benchmark measures cost, not biology).

Run from anywhere:  python benchmarks/gen_trees.py --sizes 100 1000
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
from pathlib import Path

import numpy as np

logger = logging.getLogger("benchmarks.gen_trees")

HERE = Path(__file__).resolve().parent
DEFAULT_OUT = Path("out") / "trees"  # relative to benchmarks/
MASTER_SEED = 20261202
SHAPES = ("balanced", "yule", "coalescent", "caterpillar")
DEFAULT_SIZES = (100, 316, 1000, 3162, 10000, 31623, 100000, 316228, 1000000)

# A topology is three arrays over node ids: left, right (-1 for tips) and the length of
# the branch above each node. Returned with the root id.
Topology = tuple[np.ndarray, np.ndarray, np.ndarray, int]


def _alloc(n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    total = 2 * n - 1
    return (
        np.full(total, -1, dtype=np.int64),
        np.full(total, -1, dtype=np.int64),
        np.zeros(total, dtype=np.float64),
    )


def balanced(n: int, rng: np.random.Generator) -> Topology:
    """Complete binary tree (sizes split as evenly as possible), all branches 1.0."""
    left, right, length = _alloc(n)
    next_id = 1
    stack = [(0, n)]  # (node id, number of tips below)
    while stack:
        node, size = stack.pop()
        length[node] = 1.0
        if size == 1:
            continue
        left_size = size // 2
        left[node], right[node] = next_id, next_id + 1
        stack.append((next_id, left_size))
        stack.append((next_id + 1, size - left_size))
        next_id += 2
    length[0] = 0.0
    return left, right, length, 0


def caterpillar(n: int, rng: np.random.Generator) -> Topology:
    """Maximally unbalanced (pectinate) tree of depth n-1, all branches 1.0."""
    left, right, length = _alloc(n)
    node = 0
    next_id = 1
    for _ in range(n - 1):
        left[node], right[node] = next_id, next_id + 1  # one tip, one continuing spine
        length[next_id] = length[next_id + 1] = 1.0
        node = next_id + 1
        next_id += 2
    return left, right, length, 0


def yule(n: int, rng: np.random.Generator) -> Topology:
    """Pure-birth tree: a uniformly chosen lineage splits at rate 1 per lineage."""
    left, right, length = _alloc(n)
    birth = np.zeros(2 * n - 1)
    waits = rng.exponential(1.0 / np.arange(1, n))  # k lineages -> total rate k
    picks = rng.random(n - 1)
    active = [0]
    t = 0.0
    next_id = 1
    for k in range(1, n):
        t += waits[k - 1]
        idx = int(picks[k - 1] * k)
        parent = active[idx]
        a, b = next_id, next_id + 1
        next_id += 2
        left[parent], right[parent] = a, b
        length[parent] = t - birth[parent]
        birth[a] = birth[b] = t
        active[idx] = a
        active.append(b)
    t_end = t + rng.exponential(1.0 / n)
    for node in active:  # extant tips share the present
        length[node] = t_end - birth[node]
    length[0] = 0.0 if n > 1 else length[0]
    return left, right, length, 0


def coalescent(n: int, rng: np.random.Generator) -> Topology:
    """Kingman coalescent: k lineages merge pairwise at rate k(k-1)/2, backwards in time."""
    left, right, length = _alloc(n)
    time = np.zeros(2 * n - 1)
    active = list(range(n))  # tips are ids 0..n-1; internal nodes follow
    ks = np.arange(n, 1, -1)
    waits = rng.exponential(1.0 / (ks * (ks - 1) / 2.0))
    r1, r2 = rng.random(n - 1), rng.random(n - 1)
    t = 0.0
    next_id = n
    for step, k in enumerate(ks):
        t += waits[step]
        i = int(r1[step] * k)
        j = int(r2[step] * (k - 1))
        if j >= i:
            j += 1
        a, b = active[i], active[j]
        left[next_id], right[next_id] = a, b
        time[next_id] = t
        length[a], length[b] = t - time[a], t - time[b]
        # remove both from the active list by swap-with-last, higher index first
        for idx in sorted((i, j), reverse=True):
            active[idx] = active[-1]
            active.pop()
        active.append(next_id)
        next_id += 1
    return left, right, length, next_id - 1


GENERATORS = {
    "balanced": balanced,
    "yule": yule,
    "coalescent": coalescent,
    "caterpillar": caterpillar,
}


def to_newick(topology: Topology, rng: np.random.Generator) -> str:
    """Serialise a topology iteratively (no recursion, so deep trees are safe)."""
    left, right, length, root = topology
    n_tips = int((left == -1).sum())
    days = rng.integers(0, 3650, n_tips)
    dates = (np.datetime64("2010-01-01") + days.astype("timedelta64[D]")).astype(str)
    posterior = np.round(rng.random(len(left)), 3)
    rate = np.round(rng.random(len(left)) * 0.002, 6)

    out: list[str] = []
    stack: list = [root]
    tip_index = 0
    while stack:
        item = stack.pop()
        if isinstance(item, str):
            out.append(item)
        elif isinstance(item, tuple):  # closing token for an internal node
            node = item[0]
            out.append(
                f")[&posterior={posterior[node]},rate={rate[node]}]:{length[node]:.6f}"
            )
        elif left[item] == -1:  # tip
            out.append(
                f"tip{tip_index}|{dates[tip_index]}[&rate={rate[item]}]:{length[item]:.6f}"
            )
            tip_index += 1
        else:
            out.append("(")
            stack.append((item,))
            stack.append(right[item])
            stack.append(",")
            stack.append(left[item])
    return "".join(out) + ";\n"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    parser.add_argument("--sizes", type=int, nargs="+", default=list(DEFAULT_SIZES))
    parser.add_argument("--shapes", nargs="+", default=list(SHAPES), choices=SHAPES)
    parser.add_argument("--out", type=Path, default=HERE / DEFAULT_OUT)
    parser.add_argument("--seed", type=int, default=MASTER_SEED)
    parser.add_argument("--force", action="store_true", help="regenerate existing files")
    args = parser.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(message)s")
    args.out.mkdir(parents=True, exist_ok=True)
    manifest_path = args.out / "manifest.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}

    for shape in args.shapes:
        for n in args.sizes:
            path = args.out / f"{shape}_{n}.nwk"
            key = path.name
            if path.exists() and not args.force and key in manifest:
                logger.info("skip %s (exists)", key)
                continue
            # one independent, reproducible stream per (seed, shape, n)
            rng = np.random.default_rng([args.seed, SHAPES.index(shape), n])
            topology = GENERATORS[shape](n, rng)
            path.write_text(to_newick(topology, rng))
            manifest[key] = {
                "shape": shape,
                "n_tips": n,
                "master_seed": args.seed,
                "seed_sequence": [args.seed, SHAPES.index(shape), n],
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
            logger.info("wrote %s (%.1f MB)", key, path.stat().st_size / 1e6)
            manifest_path.write_text(json.dumps(manifest, indent=1))


if __name__ == "__main__":
    main()
