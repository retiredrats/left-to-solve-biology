"""Independent orbit counts and quartet-based checks of sampled compatibility decisions."""

import subprocess
from functools import cache
from itertools import combinations, permutations
from math import factorial, prod
from pathlib import Path


def cycle_lengths(perm):
    seen = set()
    lengths = []
    for x in range(len(perm)):
        if x in seen:
            continue
        size = 0
        while x not in seen:
            seen.add(x)
            size += 1
            x = perm[x]
        lengths.append(size)
    return tuple(sorted(lengths))


@cache
def fixed_partitions(label_cycles, states):
    # Average over color renamings before averaging over tree automorphisms.
    total = 0
    for p in permutations(range(states)):
        colors = cycle_lengths(p)
        total += prod(
            sum(c for c in colors if length % c == 0) for length in label_cycles
        )
    if total % factorial(states):
        raise ValueError("Nonintegral number of fixed partitions")
    return total // factorial(states)


def pivot_orbits(shape_file, states):
    lines = Path(shape_file).read_text().splitlines()
    n, order, *edges = map(int, lines[0].split())
    full = (1 << n) - 1
    edges.extend(1 << leaf for leaf in range(n))
    displayed = set()
    for size in range(states):
        for cuts in combinations(edges, size):
            blocks = [full]
            for split in cuts:
                blocks = [
                    side
                    for b in blocks
                    for side in (b & split, b & (full ^ split))
                    if side
                ]
            displayed.add(tuple(sorted(blocks)))
    total = 0
    for row in lines[1:]:
        p = tuple(map(int, row.split()))
        images = [0] * (full + 1)
        for b in range(1, full + 1):
            images[b] = images[b & (b - 1)] | (1 << p[(b & -b).bit_length() - 1])
        fixed_displays = sum(
            tuple(sorted(images[b] for b in col)) == col for col in displayed
        )
        total += fixed_partitions(cycle_lengths(p), states) - fixed_displays
    if len(lines) != order + 1 or total % order:
        raise ValueError("Invalid tree-group orbit average")
    return total // order, len(displayed)


def quartet_failures(column):
    """For every pair of same-state pairs, prohibit both wrong quartet resolutions."""
    n = len(column)
    full = (1 << n) - 1
    failed = bytearray(full + 1)
    groups = [
        [1 << i for i, v in enumerate(column) if v == state]
        for state in sorted(set(column))
    ]
    for left, right in combinations(groups, 2):
        for a, b in combinations(left, 2):
            for c, d in combinations(right, 2):
                free = full ^ (a | b | c | d)
                other = free
                while True:
                    for pair in (a | c, a | d, b | c, b | d):
                        failed[other | pair] = 1
                    if other == 0:
                        break
                    other = (other - 1) & free
    return failed


def check_projection(exe, shape_file, states, threshold, orbit):
    rows = subprocess.check_output(
        [exe, shape_file, str(states), str(threshold), str(orbit)], text=True
    ).splitlines()
    pivot, *columns = rows[:-1]
    tag, *values = rows[-1].split()
    if tag != "PROJECTED":
        raise ValueError("Missing projection record")
    maxima = [int(x) for x in values]
    n = len(pivot)
    root = (1 << n) - 2
    forbidden = [0] * (root + 1)
    for i, char in enumerate([pivot] + columns):
        for split, invalid in enumerate(quartet_failures(char)[: root + 1]):
            if invalid:
                forbidden[split] |= 1 << i

    def compatible(active):

        @cache
        def tree(cluster):
            if forbidden[cluster] & active:
                return False
            if cluster & (cluster - 1) == 0:
                return True
            choices = cluster ^ (cluster & -cluster)
            half = choices
            while half:
                if tree(half) and tree(cluster ^ half):
                    return True
                half = (half - 1) & choices
            return False

        result = tree(root)
        tree.cache_clear()
        return result

    for selection in range(1 << len(columns)):
        actual = compatible(1 | (selection << 1))
        expected = any(selection & ~m == 0 for m in maxima)
        if expected != actual:
            raise ValueError(
                (
                    "quartet decision disagrees",
                    shape_file,
                    orbit,
                    selection,
                    actual,
                    rows,
                )
            )
    return 1 << len(columns)


def lower_matrix(n, states):
    # The Shutters-Vakati-Fernandez-Baca quartet grid; extra taxa duplicate row 0.
    a = states // 2 + 1
    b = (states + 1) // 2 + 1
    base = a + b
    quartets = [
        (i, i + 1, a + j, a + j + 1) for i in range(a - 1) for j in range(b - 1)
    ]
    quartets.append((0, a, a - 1, base - 1))
    columns = []
    for left1, left2, right1, right2 in quartets:
        col = [None] * base
        col[left1] = col[left2] = 0
        col[right1] = col[right2] = 1
        new = 2
        for i in range(base):
            if col[i] is None:
                col[i] = new
                new += 1
        columns.append("".join(str(x) for x in col + [col[0]] * (n - base)))
    return columns


def lower_counts(n, states):
    return count_minimal_witness(lower_matrix(n, states))


def count_minimal_witness(cols):
    n = len(cols[0])
    bad = [quartet_failures(col) for col in cols]
    root = (1 << n) - 2

    def display_count(active):

        @cache
        def count(c):
            if any(col[c] for col in active):
                return 0
            if c & (c - 1) == 0:
                return 1
            ways = 0
            bits = c ^ (c & -c)
            half = bits
            while half:
                ways += count(half) * count(c ^ half)
                half = (half - 1) & bits
            return ways

        result = count(root)
        count.cache_clear()
        return result

    counts = [
        display_count([v for j, v in enumerate(bad) if j != omit])
        for omit in range(-1, len(cols))
    ]
    if counts[0] != 0 or min(counts[1:]) <= 0:
        raise ValueError(("Invalid minimal witness", counts))
    return {
        "taxon_rows": ["".join(row) for row in zip(*cols)],
        "full": counts[0],
        "deletions": counts[1:],
    }
