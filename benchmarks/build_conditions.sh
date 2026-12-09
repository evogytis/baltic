#!/bin/sh
# Build one package copy per patch subset for the replicated experiment.
#
# Condition code ABC: A = patches/01 (make_tree slice), B = patches/02 (suffix sums),
# C = patches/03 (two-pass midpoint rooting); 1 = patch applied. 000 is the committed code,
# 111 has all three. Each copy is `git archive HEAD` of ../baltic plus the selected patches,
# so uncommitted edits in the working tree are never included. Re-extracting overwrites any
# patched files with the originals, so the script can be re-run (nothing is deleted).
#
# Run from benchmarks/:   sh build_conditions.sh
set -eu

OUT=out
PATCHES="patches/01_make_tree_no_slice.patch patches/02_coordinates_suffix_sum.patch patches/03_midpoint_two_pass.patch"
PY=${PY:-python}

for cond in 000 001 010 011 100 101 110 111; do
    dir="$OUT/pkg_$cond"
    mkdir -p "$dir"
    git -C .. archive HEAD baltic | tar -x -C "$dir"
    : > "$dir/PATCHES.txt"
    # bit 1 (A) -> patch 01, bit 2 (B) -> patch 02, bit 3 (C) -> patch 03
    i=0
    for patch in $PATCHES; do
        i=$((i + 1))
        bit=$(printf '%s' "$cond" | cut -c "$i")
        if [ "$bit" = "1" ]; then
            (cd "$dir" && patch -p1 --quiet < "../../$patch")
            hash=$(shasum -a 256 "$patch" | cut -c 1-16)
            echo "$(basename "$patch") $hash" >> "$dir/PATCHES.txt"
        fi
    done
    # the copy must import and be the one that gets used
    "$PY" -c "
import sys
sys.path.insert(0, '$dir')
import baltic
assert '/pkg_$cond/' in baltic.__file__, baltic.__file__
"
    echo "pkg_$cond ok: $(tr '\n' ' ' < "$dir/PATCHES.txt")"
done
