"""Exact six-state perfect-phylogeny obstruction; leaf and character deletions."""
import json

# Each string is one taxon. Digit positions are characters, indexed from zero.
ROWS = (
    "213421111111111333333333",
    "113411111111113333333333",
    "333422111111112333333333",
    "343434111111112133333333",
    "323443111111113333333333",
    "353444211111114233333333",
    "353445411111116213333333",
    "353446311111115333333333",
    "353446421111116423333333",
    "353446541111116621333333",
    "353446631111116533333333",
    "353446642111116642333333",
    "353446654111116662133333",
    "353446663111116653333333",
    "353446664211116664233333",
    "353446665411116666213333",
    "353446666311116665333333",
    "353446666421116666423333",
    "353446666541116666621333",
    "353446666631116666533333",
    "353446666642116666642333",
    "353446666654116666662133",
    "353446666663116666653333",
    "353446666664216666664233",
    "353446666665416666666213",
    "353446666666316666665333",
    "353446666666426666666423",
    "353546666666546666666621",
    "353446666666636666666533",
    "353346666666646666666642",
    "352146666666656666666662",
    "353246666666666666666653",
    "351146666666666666666664",
    "123451111111113333333333",
    "351246666666666666666665",
)


def state_blocks(rows):
    result = []
    for column in zip(*rows):
        masks = {}
        for taxon, state in enumerate(column):
            masks[state] = masks.get(state, 0) | (1 << taxon)
        result.append(tuple(b for b in masks.values() if b.bit_count() > 1))
    return result


def allowed_clusters(rows):
    """Enumerate exactly the nonempty sides of good splits away from taxon 0."""
    n = len(rows)
    full = (1 << n) - 1
    rules = [blocks for blocks in state_blocks(rows) if len(blocks) > 1]
    # Choose a branching order only. Correctness does not depend on this ordering.
    order = sorted((1 << i for i in range(1, n)),
                   key=lambda t: -sum(bool(t & b) for blocks in rules for b in blocks))
    good = []

    def extend(inside, outside):
        while True:
            previous = (inside, outside)
            for blocks in rules:
                cut = [b for b in blocks if b & inside and b & outside]
                if len(cut) > 1:
                    return
                if cut:
                    for b in blocks:
                        if b == cut[0]:
                            continue
                        if b & inside:
                            inside |= b
                        elif b & outside:
                            outside |= b
            if inside & outside:
                return
            if previous == (inside, outside):
                break
        if (inside | outside) == full:
            if inside:
                good.append(inside)
            return
        leaf = next(t for t in order if not (inside | outside) & t)
        extend(inside | leaf, outside)
        extend(inside, outside | leaf)

    extend(0, 1)
    return good


def solve(rows):
    """Count all unrooted labelled binary displays and reconstruct one if it exists."""
    n = len(rows)
    root = (1 << n) - 2
    counts = {}
    children = {}
    for cluster in sorted(allowed_clusters(rows), key=int.bit_count):
        if cluster.bit_count() == 1:
            counts[cluster] = 1
            continue
        total = 0
        for left in counts:
            if left & cluster != left:
                continue
            right = cluster ^ left
            if left < right and right in counts:
                total += counts[left] * counts[right]
                children[cluster] = (left, right)
        if total:
            counts[cluster] = total
    if root not in counts:
        return 0, []

    # Each binary vertex is numbered after its two children. Subdivide the
    # pendant edge of taxon 0 to root the tree for the state-extension check.
    pairs = []

    def build(cluster):
        if cluster.bit_count() == 1:
            return cluster.bit_length() - 1
        left, right = children[cluster]
        pair = [build(left), build(right)]
        pairs.append(pair)
        return n + len(pairs) - 1

    other = build(root)
    pairs.append([0, other])
    return counts[root], pairs


def extend_and_check(rows, pairs):
    n = len(rows)
    vertices = n + len(pairs)
    assert len(pairs) == n - 1
    used = sorted(v for pair in pairs for v in pair)
    assert used == list(range(vertices - 1))
    assert all(max(pair) < n + i for i, pair in enumerate(pairs))
    extensions = []
    for column in zip(*rows):
        available = [1 << int(x) for x in column]
        for left, right in pairs:
            a, b = available[left], available[right]
            available.append((a & b) or (a | b))
        value = [0] * vertices
        value[-1] = available[-1] & -available[-1]
        for i in reversed(range(len(pairs))):
            parent = value[n+i]
            for child in pairs[i]:
                choices = available[child]
                value[child] = parent if parent & choices else choices & -choices
        labels = [s.bit_length() - 1 for s in value]
        assert labels[:n] == list(map(int, column))
        assert set(labels) == set(map(int, column))
        changes = sum(labels[v] != labels[n+i]
                      for i, pair in enumerate(pairs) for v in pair)
        # Removing the changing edges leaves one monochromatic component
        # per observed state iff every state induces a connected subtree.
        assert 1 + changes == len(set(column))
        extensions.append(''.join(map(str, labels)))
    return extensions


def emit_witness(rows, deleted, axis):
    count, pairs = solve(rows)
    assert count > 0
    extensions = extend_and_check(rows, pairs)
    print(json.dumps({"deleted_" + axis: deleted, "binary_display_count": count,
                      "children": pairs, "state_labels_by_character": extensions},
                     separators=(',', ':')))


def main():
    n, k = len(ROWS), len(ROWS[0])
    assert (n, k) == (35, 24)
    assert len(set(ROWS)) == n and all(len(row) == k for row in ROWS)
    assert all(set(row) <= set("123456") for row in ROWS)
    assert max(len(set(column)) for column in zip(*ROWS)) == 6
    print(json.dumps({"matrix": [list(map(int, row)) for row in ROWS]}))
    assert solve(ROWS)[0] == 0
    for j in range(k):
        emit_witness([x[:j] + x[j+1:] for x in ROWS], j, "character")
    for i in range(n):
        emit_witness(ROWS[:i] + ROWS[i+1:], i, "taxon")
    print(json.dumps({"interval": [str(k), str(k)]}))


if __name__ == "__main__":
    main()
