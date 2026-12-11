"""Check projected frontier answers independently by proper triangulation of the partition intersection graph."""

import subprocess
from functools import cache
from itertools import combinations


def compatible(columns):
    # One vertex per (column, state). An edge records that the states co-occur at a leaf.
    ids = {}
    colors = []
    for j, col in enumerate(columns):
        for x in sorted(set(col)):
            ids[j, x] = len(colors)
            colors.append(j)
    graph = [0] * len(colors)
    groups = [0] * len(columns)
    for v, c in enumerate(colors):
        groups[c] |= 1 << v
    for row in zip(*columns):
        vertices = [ids[j, x] for j, x in enumerate(row)]
        for u, v in combinations(vertices, 2):
            graph[u] |= 1 << v
            graph[v] |= 1 << u

    def eliminate(state, v):
        neighbors = state[v]
        updated = list(state)
        updated[v] = 0
        s = neighbors
        while s:
            bit = s & -s
            s ^= bit
            j = bit.bit_length() - 1
            updated[j] = (updated[j] | neighbors) & ~((1 << v) | bit)
        return tuple(updated)

    @cache
    def extends(state):
        choices = []
        for v, neighbors in enumerate(state):
            if not neighbors:
                continue
            if any((neighbors & mask).bit_count() > 1 for mask in groups):
                continue
            missing = 0
            left = neighbors
            while left:
                bit = left & -left
                left ^= bit
                missing += (left & ~state[bit.bit_length() - 1]).bit_count()
            if missing == 0:
                return extends(eliminate(state, v))
            choices.append((missing, v))
        if not any(state):
            return True
        return any(extends(eliminate(state, v)) for _, v in sorted(choices))

    result = extends(tuple(graph))
    extends.cache_clear()
    return result


def check_sample(exe, shape, states, target, orbit):
    rows = subprocess.check_output(
        [exe, shape, str(states), str(target), str(orbit)], text=True
    ).splitlines()
    pivot, *columns = rows[:-1]
    marker, *mask_text = rows[-1].split()
    if marker != "PROJECTED":
        raise ValueError("Incomplete frontier output")
    masks = [int(x) for x in mask_text]
    positive = 0
    for selection in range(1 << len(columns)):
        chosen = [col for i, col in enumerate(columns) if selection & (1 << i)]
        display = compatible([pivot] + chosen)
        if display != any(selection & ~m == 0 for m in masks):
            raise ValueError(
                ("Proper triangulation and frontier disagree", shape, orbit, selection)
            )
        positive += int(display)
    return {"subset_decisions": 1 << len(columns), "compatible": positive}


def main():
    import argparse
    import json
    import os
    from concurrent.futures import ThreadPoolExecutor
    from math import comb
    from pathlib import Path
    from tempfile import TemporaryDirectory

    from shapes import write_shapes

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    with args.results.open() as source:
        result = json.load(source)
    n, r = result["taxa"], result["states_at_most"]
    target = (r // 2) * ((r + 1) // 2) + 1
    width = sum(comb(2 * n - j - 1, j - 1) for j in range(1, r + 1))
    with TemporaryDirectory() as directory:
        work = Path(directory)
        exe = work / "frontier"
        shapes = write_shapes(n, work)
        subprocess.run(
            [
                os.getenv("CXX", "c++"),
                "-std=c++17",
                "-O3",
                f"-DMASK_WORDS={(width + 63) // 64}",
                Path(__file__).with_name("verify.cpp"),
                "-o",
                exe,
            ],
            check=True,
        )

        def check(row):
            idx = row["shape"]
            orbit = row["projection_orbit"]
            counts = check_sample(exe, shapes[idx][0], r, target, orbit)
            return {"shape": idx, "orbit": orbit, **counts}

        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            rows = list(pool.map(check, result["shapes"]))
    cols = list(zip(*result["lower_bound"]["taxon_rows"]))
    if compatible(cols) or not all(
        compatible(cols[:i] + cols[i + 1 :]) for i in range(len(cols))
    ):
        raise ValueError("The independently tested lower-bound matrix was not minimal")
    print(
        json.dumps(
            {
                "taxa": n,
                "states_at_most": r,
                "shapes_checked": len(rows),
                "subset_decisions": sum(v["subset_decisions"] for v in rows),
                "compatible": sum(v["compatible"] for v in rows),
                "lower_bound_checked": True,
                "shapes": rows,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
