"""Reproduce the exact five-state result for nine or ten labelled taxa (POSIX, Python and C++17)."""

import json
import os
import subprocess
import sys
import tempfile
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


def lower_bound(taxa):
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
        columns.append(states + [states[0], states[6], states[1]][:taxa - 7])

    def count_displays(chars):
        full = (1 << taxa) - 1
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


def cover_worker(taxa, shape, work):
    expected_trees, expected_partitions = (135135, 18002) if taxa == 9 else (2027025, 86472)
    checked = 0
    completion = None
    with (work / f"shape-{shape}.pipe").open() as data:
        for line in data:
            fields = line.split("|")
            header = fields[0].split()
            if completion is not None:
                raise RuntimeError("Unexpected output after completion")
            if header[0] == "END":
                orbit, cases, exported, trees, partitions = map(int, header[1:])
                if (orbit, exported, trees, partitions) != (shape, checked, expected_trees, expected_partitions):
                    raise RuntimeError(("Incomplete shape or catalogue", shape, header))
                completion = {"shape": shape, "pivot_orbits": cases, "cover_checks": checked}
                continue
            if header[0] != "H":
                raise RuntimeError(("Unknown record", header))
            ncols, nrows = map(int, header[1:])
            rows = [tuple(map(int, field.split())) for field in fields[1:]]
            if len(rows) != nrows or any(not row for row in rows):
                raise RuntimeError("Invalid incidence data")
            if has_large_minimal_cover(rows, ncols, 7):
                raise RuntimeError(("Large cover in second search", shape, checked))
            checked += 1
    if completion is None:
        raise RuntimeError(("Missing completion marker", shape))
    (work / f"shape-{shape}.json").write_text(json.dumps(completion))
    print(json.dumps(completion), file=sys.stderr, flush=True)


def main():
    if len(sys.argv) == 5 and sys.argv[1] == "--worker":
        cover_worker(int(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4]))
        return
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("taxa", nargs="?", default=9, type=int, choices=(9, 10))
    parser.add_argument("--jobs", type=int, default=3)
    args = parser.parse_args()
    if args.jobs <= 0:
        parser.error("--jobs must be positive")
    shape_count = 6 if args.taxa == 9 else 11
    here = Path(__file__).resolve()
    positive = lower_bound(args.taxa)
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        exe = work / "verify"
        subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17", str(here.with_suffix(".cpp")),
                        "-o", str(exe)], check=True)
        children = []
        try:
            for shape in range(shape_count):
                os.mkfifo(work / f"shape-{shape}.pipe")
                children.append(subprocess.Popen([sys.executable, str(here), "--worker", str(args.taxa),
                                                  str(shape), str(work)]))
            subprocess.run([exe, str(args.taxa), work, str(min(args.jobs, shape_count))], check=True)
            for child in children:
                if child.wait():
                    raise RuntimeError("A cover worker failed")
            shapes = [json.loads((work / f"shape-{i}.json").read_text()) for i in range(shape_count)]
        finally:
            for child in children:
                if child.poll() is None:
                    child.terminate()
            for child in children:
                child.wait()
    trees, partitions = (135135, 18002) if args.taxa == 9 else (2027025, 86472)
    print(json.dumps({"taxa": args.taxa, "states_at_most": 5, "maximum": 7, "trees": trees,
                      "partitions": partitions, "shapes": shapes, "lower_bound": positive}))


if __name__ == "__main__":
    main()
