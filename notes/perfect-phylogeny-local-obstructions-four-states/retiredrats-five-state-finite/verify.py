"""Reproduce the exact five-state result for up to nine labelled taxa (Python and C++17)."""

import json
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path


def has_large_minimal_cover(rows, ncols, threshold):
    """Each recursive branch selects columns and tracks rows hit zero or one times."""
    row_masks = [sum(1 << (c - 1) for c in row) for row in rows]
    hits = [0] * ncols
    for i, row in enumerate(rows):
        for column in row:
            hits[column - 1] |= 1 << i
    all_columns = (1 << ncols) - 1

    @lru_cache(maxsize=65536)
    def hits_every_private_row(private_rows):
        common = all_columns
        while private_rows and common:
            bit = private_rows & -private_rows
            private_rows ^= bit
            common &= row_masks[bit.bit_length() - 1]
        return common

    def search(unhit, once, available, selected):
        if len(selected) + unhit.bit_count() < threshold:
            return False
        for column in selected:
            private = once & hits[column]
            if not private:
                return False
            available &= ~hits_every_private_row(private)
        if not unhit:
            return True

        remaining_rows = unhit
        smallest = ncols + 1
        while remaining_rows:
            bit = remaining_rows & -remaining_rows
            remaining_rows ^= bit
            options = row_masks[bit.bit_length() - 1] & available
            size = options.bit_count()
            if not size:
                return False
            if size < smallest:
                smallest, pivot = size, options
        while pivot:
            bit = pivot & -pivot
            pivot ^= bit
            available ^= bit
            column = bit.bit_length() - 1
            new_once = (once & ~hits[column]) | (unhit & hits[column])
            if search(unhit & ~hits[column], new_once, available, selected + (column,)):
                return True
        return False

    return search((1 << len(rows)) - 1, 0, all_columns, ())


def lower_bound():
    """Exhibit seven characters and count their displays using every leaf split."""
    quartets = [(a, a + 1, b, b + 1) for a in range(2) for b in range(3, 6)]
    quartets.append((0, 3, 2, 6))
    columns = []
    for a, b, c, d in quartets:
        states = [None] * 7
        states[a] = states[b] = 0
        states[c] = states[d] = 1
        unique = iter((2, 3, 4))
        for taxon, state in enumerate(states):
            if state is None:
                states[taxon] = next(unique)
        columns.append(states + [states[0], states[6]])

    def count_displays(chars):
        full = (1 << 9) - 1
        blocks = [[sum(1 << i for i, s in enumerate(col) if s == value)
                   for value in set(col)] for col in chars]
        counts = {}
        for subset in range(2, full, 2):
            if any(sum(bool(block & subset) and bool(block & (full ^ subset))
                       for block in char) > 1 for char in blocks):
                continue
            first = subset & -subset
            if first == subset:
                counts[subset] = 1
                continue
            other = subset ^ first
            child = other
            total = 0
            while child:
                total += counts.get(child, 0) * counts.get(subset ^ child, 0)
                child = (child - 1) & other
            counts[subset] = total
        return counts.get(full ^ 1, 0)

    full_count = count_displays(columns)
    deletions = [count_displays(columns[:j] + columns[j + 1:]) for j in range(7)]
    if full_count or min(deletions) <= 0:
        raise RuntimeError(("Seven-character lower bound failed", full_count, deletions))
    return {"matrix": ["".join(str(x + 1) for x in row) for row in zip(*columns)],
            "full_displays": full_count, "single_deletion_displays": deletions}


def verify_shape(executable, shape):
    with subprocess.Popen([executable, str(shape)], stdout=subprocess.PIPE, text=True) as child:
        checked = 0
        completion = None
        for line in child.stdout:
            fields = line.split("|")
            header = fields[0].split()
            if completion is not None:
                raise RuntimeError("Unexpected output after the completion marker")
            if header[0] == "END":
                orbit, cases, exported, trees, partitions = map(int, header[1:])
                if (orbit, exported, trees, partitions) != (shape, checked, 135135, 18002):
                    raise RuntimeError(("Incomplete tree shape", shape, header))
                completion = {"shape": shape, "pivot_orbits": cases, "cover_checks": checked}
                continue
            if header[0] != "H":
                raise RuntimeError(("Unknown record", header))
            ncols, nrows = map(int, header[1:])
            rows = [tuple(map(int, field.split())) for field in fields[1:]]
            if len(rows) != nrows or any(not row for row in rows):
                raise RuntimeError("Invalid incidence data")
            if has_large_minimal_cover(rows, ncols, 7):
                raise RuntimeError(("Second algorithm found a cover of size seven", shape, checked))
            checked += 1
        if child.wait() or completion is None:
            raise RuntimeError(("Incomplete native enumeration", shape))
        return completion


def main():
    positive = lower_bound()
    source = Path(__file__).with_name("verify.cpp")
    with tempfile.TemporaryDirectory() as work:
        exe = Path(work) / "verify"
        subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17", str(source),
                        "-o", str(exe)], check=True)
        with ThreadPoolExecutor(max_workers=min(3, os.cpu_count() or 1)) as pool:
            shapes = list(pool.map(lambda s: verify_shape(exe, s), range(6)))
    print(json.dumps({"taxa": 9, "states_at_most": 5, "maximum": 7, "trees": 135135,
                      "partitions": 18002, "shapes": shapes, "lower_bound": positive}))


if __name__ == "__main__":
    main()
