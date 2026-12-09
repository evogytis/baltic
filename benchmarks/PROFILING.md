# Profiling findings (exploratory, not pre-specified)

`profile_ops.py` runs `cProfile` on one operation of one generated tree (output in
`out/profiles/`, gitignored). Profiling slows the code roughly 3-fold (reroot, Yule,
n = 1,000: 77 s profiled vs 24 s unprofiled), so only call counts and relative shares are
interpretable. Commit `e357bd55`, one run per cell, one machine.

| Question | Observation | Reading |
|---|---|---|
| Why is `load_newick` superlinear? | `make_tree` own time: 0.78 s at 10,000 tips, 14.4 s at 31,623 (18-fold for a 3.2-fold size increase). Same at 31,623 for balanced (14.5 s) and Yule (14.4 s). | The cost sits in the character-scanning loop itself. It slices the remaining string (`data[i:]`, `baltic.py` lines 157 and 216) at each step. A timing of that slice alone on the 31,623-tip Yule file (2.7 MB) gives 87 µs per slice vs 8.8 µs at 10,000 tips (0.86 MB); multiplied by about four slices per node it accounts for roughly 11 of the 14.4 s. This is an estimate: the code was not modified to confirm it. |
| Why is rooting about O(n^2)? | `reroot` on Yule: `sort_branches` called n + 2 times (318 at n = 316), each running `_assign_tree_coordinates` and five full recursive `traverse_tree` calls; 10 million recursive calls for one rerooting at n = 1,000. `midpoint_root` has identical counts. | Rooting re-sorts and re-traverses the whole tree once per branch it considers. |
| Why is caterpillar rooting so much worse? | Caterpillar n = 1,000: about 1.0 billion calls of the `get_internal` filter lambda (tree.py:2857) and 504,003 `get_internal` calls, vs 47 million lambda calls for Yule. | `_assign_tree_coordinates` calls `get_internal` per internal node and each call scans all branches, giving roughly n^3 on a deep tree. Profiled time 494 s (unprofiled 134 s). |
| Why does the caterpillar fail at 10,000 tips? | Smallest recursion limit at which `load_newick` succeeds: 324 (n = 316), 1,008 (n = 1,000), 3,170 (n = 3,162), i.e. n + 8. | One recursive frame per tree level. The 9,001 limit is exceeded because depth is 10,000, not because of extra frames per level. This replaces an earlier guess of several frames per level. |
| Why is caterpillar memory so high? | `tracemalloc` peak 242 MB at 3,162 tips vs about 8 MB for other shapes. A caterpillar's per-node sets of descendant tips hold n(n-1)/2 = 5.0 million entries at that size, about 48 bytes each. | Consistent with, but not demonstrated by, the per-node `leaves` sets (`set.union` is called 5.0 million times at n = 1,000 on Yule). |

## Test of the string-slicing explanation (scratchpad copy; baltic itself unchanged)

In a copy of the package, the two unbounded slices in `make_tree` were replaced by position-based matches:
`re.match(pat, data[i:])` became `re.compile(pat).match(data, i)` (`baltic.py` lines 157 and 216). Nothing else changed.
The parsed trees were identical to the original's on every cell checked (same object count and a hash of every
branch's name, length, height and traits: balanced, Yule and caterpillar at 1,000 tips; Yule at 10,000 and 31,623;
balanced at 31,623). Parsing was timed with `load_newick(..., "time", absoluteTime=True)`, unprofiled, same session.

| Tips (Yule) | Original, s | Patched, s | Speed-up |
|---|---|---|---|
| 10,000 | 1.20-1.25 (3 runs) | 0.64-0.66 (3 runs) | 1.9x |
| 31,623 | 17.6, 17.6 | 3.36, 3.48 | 5.1x |
| 100,000 | about 180 (stage-1 benchmark, earlier session) | 23.8 (1 run) | about 7.5x |
| 316,228 | timed out at 900 s (stage-1) | 218 (1 run) | at least 4x |

Balanced at 31,623: 17.1 s vs 3.20 s. The slicing is therefore the dominant cause of the superlinear parse
and of the 316,228-tip timeout. It is not the only superlinear term: the patched local exponents are about 1.45
(10,000 to 31,623), 1.7 (to 100,000) and 1.9 (to 316,228), so another roughly quadratic cost remains and
dominates at large n. It was not identified (candidates: the per-node leaf sets built in `traverse_tree`, and
`_assign_tree_coordinates`; neither was tested). Single runs at 100,000 and 316,228; 1,000,000 tips was not run.

## The second superlinear cost: a suffix sum per tip (scratchpad copy; baltic unchanged)

Profile of the slice-patched parse (Yule): `builtins.sum` took 1.3 s at 31,623 tips and 12.8 s at 100,000 (9.8-fold for a
3.2-fold size step, exponent about 2.0), and `_assign_tree_coordinates` own time rose 0.9 s to 7.3 s. Together they were
about 20 of 34 profiled seconds at 100,000 tips. In `_assign_tree_coordinates` (`tree.py`, about line 1823) every tip
computes its y coordinate as `sum(skips[y_idx:])`, an O(n) sum for each of n tips, so O(n^2) in total.
`_assign_tree_coordinates` is called at the end of `load_newick` (via `sort_branches`).

Test: in a second scratchpad copy (slice fix plus this change), the suffix sums are computed once with
`suffixSkips = list(itertools.accumulate(reversed(skips)))[::-1]` and the line becomes `suffixSkips[y_idx] - skips[y_idx] / 2.0`.
Parsed trees were identical to the original's by the same hash on every cell checked (caterpillar 1,000; Yule 10,000,
31,623, 100,000 and 316,228 compared against the slice-only copy; balanced 31,623).

| Tips (Yule) | Original, s | Slice fix only, s | Both fixes, s |
|---|---|---|---|
| 10,000 | 1.2 | 0.64 | 0.46 |
| 31,623 | 17.6 | 3.4 | 1.48 |
| 100,000 | about 180 | 23.8 | 5.05 |
| 316,228 | timeout (900) | 218 | 16.9 |
| 1,000,000 | not parsed | not run | 57.9 |

With both fixes the local exponent is about 1.07 between 31,623 and 316,228 and 1.07 from 316,228 to 1,000,000, i.e.
close to linear. Single runs above 10,000 tips, one machine. The same `sum` appears once per call of
`_assign_tree_coordinates`; the rooting operations call it n + 2 times, but there `traverse_tree` dominates the profile,
so this fix is not expected to rescue rooting (untested).

## Rooting: `midpoint_root` reroots once per tip (scratchpad copy; baltic unchanged)

**Correction to the benchmark's reading.** `Tree.reroot()` with no `branch` argument returns `self.midpoint_root(...)`
(`tree.py`, `reroot`). The benchmark's `reroot` and `midpoint_root` operations are therefore the same code path. Their
timings differ by 0.1-7% (run-to-run noise), not because they are two measured behaviours. A true single reroot on a
chosen branch was not in the benchmark.

**Mechanism.** `midpoint_root` finds the largest pairwise tip distance by looping over every tip, calling
`reroot(branch=tip, branchFrac=0.0)` (which runs `traverse_tree`, `make_single_type` and `sort_branches`),
then `traverse_tree`, then sorting all tips by height: n full rerootings of an O(n) operation. A single
`reroot(branch=tip, branchFrac=0.0)` on a Yule tree took 7 ms (316 tips), 24 ms (1,000) and 97 ms (3,162), about linear.
Times n: 2.2 s, 24 s and 307 s, against measured `midpoint_root` times of 2.1, 24.7 and 308 s.
This also explains the profile: n + 2 calls to `sort_branches` and `_assign_tree_coordinates`, and five
`traverse_tree` calls per tip.

**Test.** In a third scratchpad copy (parse fixes plus this change) the per-tip loop was replaced by two breadth-first
passes over the unrooted tree that do not modify it (farthest tip from any tip, then farthest tip from that one),
choosing `tip1`/`tip2` in `get_external()` order as the original does; the original code after the loop (two
reroots) is kept. Result equality was checked with the root's two tip sets and a hash of every branch's
(name, length, height), order-independent: identical for Yule, coalescent, caterpillar and balanced at 316 tips and
Yule at 1,000 tips. Not compared at larger n (the original takes minutes), and no singleton-node trees were tested.

| Tips (Yule) | Original, s | Two-pass diameter, s |
|---|---|---|
| 316 | 2.09 | 0.012 |
| 1,000 | 24.7 | 0.050 |
| 3,162 | 308 | 0.141 |
| 10,000 | not run | 0.549 |
| 31,623 | not run | 1.86 |
| 100,000 | not run | 6.04 |
| 316,228 | not run | 24.1 |
| 1,000,000 | not run | 90.2 |

Caterpillar at 3,162 tips: 4.0 s (original timed out at 900 s). Single runs. The 316,228 and 1,000,000-tip trees were
loaded with the parse fixes. Scaling of the patched version is roughly linear (about 1.1 per decade from 10,000 to 1,000,000).

## Re-benchmark of the full grid with all three fixes (label `fixed`; committed code plus `patches/`)

Single runs above 10,000 tips; coalescent medians in seconds, original / fixed.

| Operation | 3,162 tips | 10,000 | 100,000 | 316,228 | 1,000,000 |
|---|---|---|---|---|---|
| `load_newick` | 0.195 / 0.130 | 1.19 / 0.426 | 183 / 4.89 | timeout / 17.2 | timeout / 60.3 |
| `midpoint_root` (= `reroot`) | 308 / 0.139 | capped / 0.475 | capped / 5.6 | capped / 22.0 | capped / 86.8 |
| `plot_tree` rectangular | 0.438 / 0.390 | 1.08 / 0.689 | 46.2 / 6.24 | capped | capped |

Fitted `load_newick` slope over n = 100 to 100,000: 1.54 original, 1.03 fixed (all three of balanced, Yule, coalescent);
1.04 for the fixed code over 100 to 1,000,000. Descriptive, no interval.

Unchanged-code controls (traversal, tip retrieval, MRCA queries, reduction, renaming, plain export, circular layout,
rasterisation): median absolute difference 2% over 100 cells with both times at least 0.05 s, largest 20% (single runs).

`plot_tree` unrooted was 24-32% faster at 10,000 tips on all three shapes. It is caused by patch 02: on coalescent trees
(10,000 tips, six interleaved runs per stage in fresh processes, layout call only) the cumulative patch stages gave
original 2.07 s, plus patch 01 2.08 s, plus patch 02 1.47 s, plus patch 03 1.48 s. The unrooted layout calls
`_assign_tree_coordinates` first (`baltic/tree.py:1962`), the routine patch 02 changes. Not tested on balanced or Yule
trees, or on the rasterisation step.

Still slow or failing, and untouched by the patches: `to_string` with traits (108 s at 100,000 tips; over 900 s at
316,228 and 1,000,000), `collapse_branches` (about 150 s at 31,623), circular layout (about 95 s at 10,000), pairwise tip
TMRCAs (capped at 3,162), and caterpillar parsing (RecursionError from 10,000 tips, so nothing else runs on those trees).
The `to_string` cause is a reading of the code only: `sum([list(k.traits.keys()) for k in self.Objects], [])`
(`baltic/tree.py:2445`) is quadratic and holds the interpreter in one C call, which is why the signal-based timeout did
not fire. Not tested.
