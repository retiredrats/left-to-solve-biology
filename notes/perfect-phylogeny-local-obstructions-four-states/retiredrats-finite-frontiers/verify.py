"""Reproduce a finite perfect-phylogeny bound using C++17 and the Python standard library."""

import argparse
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from math import comb, factorial, prod
from pathlib import Path
from tempfile import TemporaryDirectory

from audit import check_projection, count_minimal_witness, lower_counts, pivot_orbits
from shapes import write_shapes


def partitions_at_most(n, r):
    counts = [1] + [0] * r
    for _ in range(n):
        counts = [0] + [j * counts[j] + counts[j - 1] for j in range(1, r + 1)]
    return sum(counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("taxa", type=int)
    parser.add_argument("states", type=int, choices=(4, 5))
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument(
        "--dual",
        action="store_true",
        help="Validate every nontrivial cover with a second decision procedure.",
    )
    parser.add_argument(
        "--positive-control",
        action="store_true",
        help="Lower the threshold by one and independently count displays for a matrix the search finds.",
    )
    parser.add_argument(
        "--only-shape", type=int, help="Run a single shape and emit a partial record."
    )
    args = parser.parse_args()
    n, r = args.taxa, args.states
    if not (7 <= n <= (14 if r == 4 else 11) and args.jobs > 0):
        parser.error(
            "Supported taxa: 7–14 for four states and 7–11 for five states. Supply positive jobs."
        )
    threshold = (r // 2) * ((r + 1) // 2) + 1
    binary_trees = prod(range(1, 2 * n - 4, 2))
    partitions = partitions_at_most(n, r)
    base_count = sum(comb(2 * n - j - 1, j - 1) for j in range(1, r + 1))
    words = (base_count + 63) // 64
    with TemporaryDirectory() as scratch:
        work = Path(scratch)
        shapes = write_shapes(n, work)
        if sum(factorial(n) // order for _, order in shapes) != binary_trees:
            raise ValueError(
                "Tree shape or automorphism count disagrees with the labelled tree count"
            )
        exe = work / "frontier"
        source = Path(__file__).with_suffix(".cpp")
        subprocess.run(
            [
                os.getenv("CXX", "c++"),
                "-O3",
                "-std=c++17",
                f"-DMASK_WORDS={words}",
                *(["-DSECOND_COVER"] if args.dual else []),
                str(source),
                "-o",
                str(exe),
            ],
            check=True,
        )

        if args.positive_control:
            for i, (shape, _) in enumerate(shapes):
                lines = subprocess.check_output(
                    [exe, shape, str(r), str(threshold - 1)], text=True
                ).splitlines()
                if not lines[0].startswith("FOUND "):
                    continue
                _, pivot, columns = lines[0].split()
                if (
                    len(lines[1:]) != n
                    or int(columns) < threshold
                    or any(len(row) != int(columns) for row in lines[1:])
                ):
                    raise ValueError(("Incomplete native positive control", lines))
                counts = count_minimal_witness(
                    ["".join(col) for col in zip(*lines[1:])]
                )
                print(
                    json.dumps(
                        {
                            "taxa": n,
                            "states_at_most": r,
                            "shape": i,
                            "pivot_one_based": int(pivot),
                            "cover_solvers": 2 if args.dual else 1,
                            "witness": counts,
                        },
                        indent=2,
                    )
                )
                return
            raise RuntimeError("No positive control recovered")

        def solve(item):
            i, (shape, order) = item
            expected, cut_count = pivot_orbits(shape, r)
            output = subprocess.check_output(
                [exe, shape, str(r), str(threshold)], text=True
            ).splitlines()
            if len(output) != 1 or not output[0].startswith("NONE "):
                raise RuntimeError(
                    ("Unexpected positive witness or incomplete run", i, output)
                )
            pivots, covers, parts, convex = map(int, output[0].split()[1:])
            if (pivots, parts, convex) != (
                expected,
                partitions,
                cut_count,
            ) or convex != base_count:
                raise ValueError(
                    (
                        "Independent enumeration disagrees",
                        i,
                        output,
                        expected,
                        partitions,
                        cut_count,
                        base_count,
                    )
                )
            orbit = pivots // 3
            checks = check_projection(exe, shape, r, threshold, orbit)
            row = {
                "shape": i,
                "automorphisms": order,
                "pivot_orbits": pivots,
                "cover_checks": covers,
                "projection_orbit": orbit,
                "projection_checks": checks,
            }
            print(json.dumps(row), file=sys.stderr, flush=True)
            return row

        if args.only_shape is not None:
            i = args.only_shape
            if not 0 <= i < len(shapes):
                parser.error("Shape index outside this profile")
            print(
                json.dumps(
                    {
                        "taxa": n,
                        "states_at_most": r,
                        "coverage": "single shape",
                        "shape_count": len(shapes),
                        "record": solve((i, shapes[i])),
                    },
                    indent=2,
                )
            )
            return
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            rows = list(pool.map(solve, enumerate(shapes)))
    print(
        json.dumps(
            {
                "taxa": n,
                "states_at_most": r,
                "cover_solvers": 2 if args.dual else 1,
                "maximum": threshold,
                "trees": binary_trees,
                "partitions": partitions,
                "displayed_per_tree": base_count,
                "pivot_orbits": sum(x["pivot_orbits"] for x in rows),
                "cover_checks": sum(x["cover_checks"] for x in rows),
                "shapes": rows,
                "lower_bound": lower_counts(n, r),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
