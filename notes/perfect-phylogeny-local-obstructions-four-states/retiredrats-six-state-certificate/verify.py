"""Read candidate #1335's JSON-lines output and check the separation proof and deletion trees."""

import json
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_forced_separations(matrix):
    def separated(column, first, second):
        left = {matrix[i][column] for i in first}
        right = {matrix[i][column] for i in second}
        require(len(left) == len(right) == 1 and left.isdisjoint(right),
                f"Missing separation in column {column}")

    separated(0, [1, 33], range(2, 33))
    separated(1, [0, 1], [4, 33])
    separated(2, [32, 34], [1, 31])
    separated(3, [30, 32], [31, 34])
    for j in range(10):
        a = 3 * j
        separated(4 + j, [a, a + 2], range(a + 4, 33))
        separated(14 + j, [1, a + 4], [a + 2, a + 3])


def check_tree(rows, record):
    n = len(rows)
    pairs = record["children"]
    require(len(pairs) == n - 1, "Wrong number of internal nodes")
    vertices = 2 * n - 1
    edges = [[] for _ in range(vertices)]
    has_parent = [False] * vertices
    for parent, children in enumerate(pairs, n):
        require(len(children) == 2, "Nonbinary node")
        for child in children:
            require(type(child) is int and 0 <= child < parent and not has_parent[child],
                    "Repeated or invalid child")
            has_parent[child] = True
            edges[parent].append(child)
            edges[child].append(parent)
    require(all(has_parent[:-1]) and not has_parent[-1], "Invalid root")

    labels = record["state_labels_by_character"]
    columns = list(zip(*rows))
    require(len(labels) == len(columns), "Wrong number of characters")
    for leaves, labelling in zip(columns, labels):
        require(len(labelling) == vertices and tuple(labelling[:n]) == leaves,
                "Leaf state mismatch")
        require(set(labelling) == set(leaves), "Unobserved internal state")
        for state in set(leaves):
            start = leaves.index(state)
            todo, seen = [start], {start}
            while todo:
                for adjacent in edges[todo.pop()]:
                    if adjacent not in seen and labelling[adjacent] == state:
                        seen.add(adjacent)
                        todo.append(adjacent)
            require(len(seen) == labelling.count(state), "Disconnected state class")


def main():
    records = [json.loads(line) for line in sys.stdin if line.strip()]
    require(len(records) == 61, "Expected the matrix, 59 trees and the interval")
    matrix = records[0]["matrix"]
    require(len(matrix) == 35 and all(len(row) == 24 for row in matrix), "Wrong dimensions")
    require(all(type(s) is int and 1 <= s <= 6 for row in matrix for s in row), "Invalid state")
    matrix = ["".join(map(str, row)) for row in matrix]
    check_forced_separations(matrix)
    expected = {("deleted_taxon", i) for i in range(35)} | {("deleted_character", i) for i in range(24)}
    labellings = 0
    for record in records[1:-1]:
        keys = [key for key in ("deleted_character", "deleted_taxon") if key in record]
        require(len(keys) == 1, "Expected one deletion type")
        key = keys[0]
        index = record[key]
        require(type(index) is int and (key, index) in expected, "Duplicate or invalid deletion")
        expected.remove((key, index))
        if key == "deleted_taxon":
            rows = matrix[:index] + matrix[index + 1:]
        else:
            rows = [row[:index] + row[index + 1:] for row in matrix]
        check_tree(rows, record)
        labellings += len(rows[0])
    require(not expected and records[-1] == {"interval": ["24", "24"]}, "Incomplete stream")
    print(json.dumps({"forced_separations": 24, "deletion_trees": 59, "connected_labellings": labellings}))


if __name__ == "__main__":
    main()
