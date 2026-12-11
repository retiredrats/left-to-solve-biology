"""Enumerate unrooted binary shapes and leaf relabellings fixing each shape."""

import functools
import itertools


def rooted(edges):
    a = {}
    for u, v in edges:
        a.setdefault(u, []).append(v)
        a.setdefault(v, []).append(u)
    core = {v for v in a}
    while len(core) > 2:
        core = {v for v in core if sum(k in core for k in a[v]) > 1}
    if len(core) == 2:
        u, v = core
        z = min(a) - 1
        a[u].remove(v)
        a[v].remove(u)
        a[u].append(z)
        a[v].append(z)
        a[z] = [u, v]
        root = z
    else:
        root = next(iter(core))

    @functools.lru_cache(None)
    def sig(u, p):
        return "(" + "".join(sorted(sig(v, u) for v in a[u] if v != p)) + ")"

    return a, root, sig


def shape(edges):
    _, root, f = rooted(edges)
    return f(root, None)


def automorphisms(edges, n):
    a, root, f = rooted(edges)

    @functools.lru_cache(None)
    def assign(u, p, v, q):
        left = [x for x in a[u] if x != p]
        right = [x for x in a[v] if x != q]
        if not left:
            return (((u, v),),)
        ans = []
        for per in itertools.permutations(right):
            if any(f(x, u) != f(y, v) for x, y in zip(left, per)):
                continue
            for piece in itertools.product(
                *(assign(x, u, y, v) for x, y in zip(left, per))
            ):
                ans.append(sum(piece, ()))
        return tuple(ans)

    return [
        tuple(dict(row)[i] for i in range(n)) for row in assign(root, None, root, None)
    ]


def splits(edges, n):
    a = {}
    for u, v in edges:
        a.setdefault(u, []).append(v)
        a.setdefault(v, []).append(u)
    ret = []

    def rec(u, p):
        if u >= 0:
            return 1 << u
        s = sum(rec(v, u) for v in a[u] if v != p)
        if 1 < s.bit_count() < n - 1:
            ret.append(s)
        return s

    rec(a[0][0], 0)
    return sorted(ret)


def write_shapes(n, directory):
    trees = {"base": [(0, -1), (1, -1), (2, -1)]}
    for leaf in range(3, n):
        next_level = {}
        for edges in trees.values():
            for i, (u, v) in enumerate(edges):
                new_node = -(leaf - 1)
                expanded = (
                    edges[:i]
                    + edges[i + 1 :]
                    + [(u, new_node), (new_node, v), (new_node, leaf)]
                )
                next_level.setdefault(shape(expanded), expanded)
        trees = next_level
    rows = []
    for code, edges in trees.items():
        group = automorphisms(edges, n)
        bipartitions = splits(edges, n)
        if len(bipartitions) != n - 3:
            raise ValueError("Invalid binary shape split count")
        rows.append((len(group), code, bipartitions, group))
    representatives = []
    for i, (order, code, edges, group) in enumerate(sorted(rows, reverse=True)):
        path = directory / f"shape-{i}.txt"
        with path.open("w") as output:
            print(n, order, *edges, file=output)
            for permutation in group:
                print(*permutation, file=output)
        representatives.append((path, order))
    return representatives
