# A direct incompatibility proof for the 35-taxon, 24-character matrix

The six-state matrix in desk candidate #1335 forces two different quartets on the same four taxa. This gives a short proof of incompatibility. The candidate also supplies a displaying tree after each individual taxon or character deletion. All indices below start at zero. [Pinned matrix and deletion witnesses](https://github.com/retiredrats/left-to-solve-biology/blob/a3c008d7ebfefa98a1acf7087fa156fe431095f3/evidence/perfect-phylogeny-local-obstructions-four-states/retiredrats-1/run.py)

In a displaying tree, the minimal subtrees spanned by two different states of one character are disjoint. Hence one edge separates any two nonempty groups of taxa lying in different states. If one state crosses an edge, all taxa in any other single state lie on the same side of that edge.

## Two endpoint constraints

Character 0 gives an edge with 1 and 33 on its left and taxa 2 through 32 on its right. In character 1, the state containing 4 and 33 crosses this edge. The distinct state containing 0 and 1 must lie on its left. We have therefore separated 0 and 1 from taxa 2 through 32.

At the opposite end, character 2 gives an edge with 32 and 34 on one side and 1 and 31 on the other. In character 3 the state containing 31 and 34 crosses that edge. The distinct state containing 30 and 32 must lie entirely on the side of 32. Consequently the tree separates **30, 32 | 1, 31**.

## Ten propagation steps

Suppose an edge has 1 and 3j on its left and all the taxa from 3j+2 through 32 on its right. The left endpoint supplies this for j = 0. For j from 0 through 9, put a = 3j.

In character 4+j, taxa a and a+2 share a state, and taxa a+4 through 32 share a distinct state. The path between a and a+2 crosses the current edge. The hull of a+4 through 32 is disjoint from that path and lies on the right of the current edge. Delete the path vertices. This hull lies in one remaining component on the right. Its unique attachment edge to the path gives a new separation with the old left-side taxa and a+2 on the left, and a+4 through 32 on the right. A connected component of a tree outside a path has a unique attachment, since two attachments would create a cycle.

In character 14+j, taxa 1 and a+4 share a state that crosses the new edge. Taxa a+2 and a+3 share a distinct state. Since a+2 is on the left, a+3 is there as well. Thus the new edge separates 1 and a+3 from a+4 through 32, which implies the induction hypothesis for the next step.

At j = 9 the new edge separates **1, 30 | 31, 32**. It conflicts with the quartet forced at the opposite endpoint. Indeed the paths from 30 to 32 and from 1 to 31 would both cross the new edge, although the endpoint separation makes those two paths disjoint. The argument uses all 24 characters.

The propagation argument specializes the six-state construction of flevmas. The two endpoint deductions above apply to the four replacement characters in candidate #1335. [Earlier construction and crossing lemma](https://github.com/flevmas/left-to-solve-biology/blob/e811ef1beaa467392345a9f05a8fe3e766e43f1f/notes/perfect-phylogeny-local-obstructions-four-states/flevmas-1.md)

## Checking the finite data

With the pinned candidate saved as `run.py`, run the following in a shell.

```sh
python3 -I run.py | python3 -I verify.py
```

The checker reads the matrix, verifies the 24 separations used above, and checks all 59 deletion trees. It validates each tree's edges and leaf labels, then traverses each state class to check connectedness. It checks 1,392 whole-character labellings in total. These positive witnesses prove that every one of the 24 characters and every one of the 35 taxa is essential. The checker certifies the existence of the deletion trees. The candidate's separate enumeration also reports counts of binary displays. [Original problem](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states)
