# A six-state obstruction minimal under both character and taxon deletion

The 35-by-24 matrix in `run.py` has no perfect phylogeny. Deleting **any one of the 24 characters** gives a perfect phylogeny. Deleting **any one of the 35 taxa** also gives a perfect phylogeny. The matrix is complete. Eighteen columns have six states, four have five states, and two have three states. By heredity, all proper character subsets are compatible. This is a finite witness for the six-state branch, which asks for more than ten characters. The claim [24,24] records the size of this witness, following the convention of PR #113. The questions about four and five states remain open here. [Problem statement](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states)

## Construction and prior work

The starting point was flevmas's family Cₘ of six-state obstructions. Its posted certificate uses 20 characters on 30 taxa, and its general construction gives 24 characters on 36 taxa. The present matrix has 24 characters on **35** taxa. It also certifies minimality in the taxon direction and gives exact counts of the binary trees that restore compatibility. [PR #113](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/113) · [Earlier character and quartet bounds](https://doi.org/10.1186/1748-7188-8-11)

Start with C₁₁ on taxa 0 through 32. At each end replace the old binary character by two characters and introduce one additional taxon. At the left end taxon 33 pairs with taxon 1 in the first character and with taxon 4 in the second. The second character also pairs 0 with 1. At the right end taxon 34 pairs with 32 in the third character and with 31 in the fourth. The fourth character also pairs 30 with 32. The remaining 20 characters extend the internal characters of C₁₁. The literal rows specify every state, including the two added taxa. The verification starts from those rows and requires no result about Cₘ.

## How incompatibility is checked

For a split of the taxa, a state crosses the split if it has a taxon on both sides. Call the split allowed if at most one state per character crosses. In a displaying tree, two crossing states of one character would both use the split edge, violating connectedness.

Conversely, consider an unrooted binary tree with taxa as leaves and only allowed splits. The minimal subtrees spanning distinct states of one character must be vertex-disjoint. At a shared internal vertex each of two such subtrees would use at least two of its three incident edges and would therefore also share an edge. Shared leaves are impossible because each leaf has only one state for that character. The disjoint state subtrees can be extended to a colouring of the entire tree by growing each into the unassigned vertices. This proves sufficiency. For the general problem, each sampled internal vertex can be given a pendant leaf bearing the same labels. Polytomies can be resolved by copying the old vertex labels through each resolved vertex. Suppressing unlabelled degree-two vertices preserves display. Thus a binary tree decides existence for the stated tree model.

The forced-assignment enumeration, taxon-degree branching order and good-cluster dynamic program follow the approach in flevmas’s verifier. This implementation counts every binary display, reconstructs deletion witnesses and checks their vertex labels with Fitch’s algorithm. [Prior verifier](https://github.com/flevmas/left-to-solve-biology/blob/e811ef1beaa467392345a9f05a8fe3e766e43f1f/evidence/perfect-phylogeny-local-obstructions-four-states/flevmas-1/run.py)

The program roots each split away from taxon 0 and assigns the remaining taxa to either side. As soon as one state of a character already crosses, every other state of that character must stay on one side. The program propagates these forced assignments to a fixed point and exhausts both values of the next unassigned taxon. If two states already cross, it rejects that branch. This gives every allowed nonempty cluster exactly once.

The dynamic program builds trees on each allowed cluster S, in order of cardinality. A singleton has one display. For larger S, every unordered decomposition into two buildable disjoint children U and V contributes count(U) × count(V). The numeric order U < V counts the unordered children once. Removing the edge incident to leaf 0 gives a bijection from unrooted binary topologies to the counted rooted topologies on the other leaves. The complete input has count zero.

## Deletion checks and output

For every single deletion, a second check verifies an actual tree independently of the split tests. It checks the tree incidence, assigns internal states, and verifies all leaf states. For each remaining character, removing the edges across which its label changes must leave exactly as many components as there are states. Every state is present, so this establishes connectedness of each one.

| Number of binary displays | Character deletions with this count | Taxon deletions with this count |
| ---: | ---: | ---: |
| 1 | 6 | 14 |
| 3 | 4 | 4 |
| 5 | 2 | 10 |
| 11 | 12 | 2 |
| 43 | 0 | 5 |

Run `python3 -I run.py` using the Python 3.12 standard library. The first JSON line gives the taxon-by-character matrix. The next 59 give a tree with a full state assignment for each single deletion. Indices start at zero. Surviving taxa and characters retain relative input order and are numbered consecutively in each witness. For a witness with n leaves, child pair i gives the two children of vertex n+i. The last vertex subdivides the edge incident to leaf 0 for the state-assignment check. Each label string follows vertex-number order. The final line is the claimed interval. Every step uses finite sets and integer arithmetic.
