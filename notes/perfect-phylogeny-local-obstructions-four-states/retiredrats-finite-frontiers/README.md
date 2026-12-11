# Four-state perfect phylogeny on at most thirteen taxa

On at most thirteen labelled taxa, every incompatible family of complete characters with at most four states has an incompatible subfamily of size at most five. A five-character example attains the bound. Consequently any four-state obstruction improving the known lower bound requires at least fourteen taxa. The previous finite computation reached ten taxa. [Platform question](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states) · [Wu and Peng, preprint](https://doi.org/10.5281/zenodo.24711094)

| Taxa | Binary tree shapes | Labelled binary trees | State partitions | Distinguished-character orbits | Nontrivial cover decisions |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 18 | 34,459,425 | 175,275 | 328,848 | 281,199 |
| 12 | 37 | 654,729,075 | 700,075 | 2,203,493 | 1,916,109 |
| 13 | 66 | 13,749,310,575 | 2,798,251 | 15,032,062 | 12,981,651 |

Both cover solvers completed every nontrivial decision on eleven and twelve taxa. The primary solver completed all 66 shapes on thirteen taxa. The second solver also checked thirteen-taxon shapes 0, 3, 8. Independent proper triangulation agreed on 7,040 projected subsets across the 55 smaller shapes and all 8,448 sampled subset decisions across the 66 thirteen-taxon shapes. The source never materializes 13.7 billion trees. It searches their possible character incidences by cluster recursion. [Eleven- and twelve-taxon results](results.json) · [Thirteen-taxon results](thirteen.json)

For exactly six four-state characters on arbitrarily many taxa, Wu and Peng's preprint reduces any minimal obstruction to a representative with 11, 12 or 13 taxa. Our direct finite computations exclude all three sizes. Subject to the preprint's reduction, a six-character minimal obstruction therefore does not exist. The earlier flevmas submission had reported the thirteen-taxon exclusion specifically for six columns through a different core analysis. We directly check all column counts at thirteen taxa. The unrestricted value and finiteness of f(4) remain open. [Wu and Peng](https://doi.org/10.5281/zenodo.24711094) · [Earlier PR #113](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/113)

For exactly seven characters, any hypothetical minimal obstruction can be reduced to **14, 15 or 16 taxa**, using the separator and component theorems from the same preprint and the direct thirteen-taxon result here. At sixteen taxa a connected four-column core with precisely ten observed joint patterns is necessary. We supply the counting argument, including the general upper bound of 3k − 5 taxa for k ≥ 6. [Seven-character reduction](seven-characters.md)


## Reproduce

Use Python 3.10 or later, a C++17 compiler and a POSIX shell. From this directory run

```sh
python3 verify.py 11 4 --dual --jobs 4 > eleven.json
python3 verify.py 12 4 --dual --jobs 4 > twelve.json
python3 verify.py 13 4 --jobs 4 > thirteen-replay.json
```

Each command generates all reference trees and compiles the solver in a temporary directory. Standard error shows one completion per shape. Standard output holds the final JSON, including every shape, independently checked orbit counts and the deletion counts for an explicit lower-bound matrix. The optional second cover solver is enabled by `--dual`. A single shape can be replayed with `--only-shape I`. Use `python3 verify.py 12 4 --dual --positive-control` to lower the target by one and obtain a matrix directly from the search. The independent quartet counter found zero full displays and 675,675, 945, 945, 945 and 945 displays after the five respective deletions. The program fails on disagreement and prints any unexpected positive matrix in the error details.

## Why these cases exhaust all obstructions

Resolve a displaying tree to an unrooted binary tree with the taxa as leaves. Each state occupies the minimal subtree spanned by its leaves. A character is displayed exactly when no edge is crossed by two distinct state subtrees. On a degree-three tree two nontrivial state subtrees meeting at a vertex share an incident edge. Singleton states occupy distinct leaves. Disjoint state subtrees can be extended to connected regions covering the tree.

In a minimally incompatible family choose a character D minimizing its number of binary displaying trees. A reference tree T displays every other character but fails D. The candidates for the other characters are therefore the columns displayed by T with support at least that of D. For each tree displaying D, make a row containing the eligible columns it fails. A minimal hitting set of rows, together with D, is a minimally incompatible family. Deleting D restores T, and every other single deletion misses some row. Conversely every minimally incompatible family arises in this way. To find a family of size at least six, the required minimal hitting set has size at least five. This reduction and the private-row cover formulation follow Wu and Peng. [Original code and derivation](https://doi.org/10.5281/zenodo.24711094)

## Computing the rows without listing every tree

Anchor the tree at leaf 0. For each leaf subset S excluding 0, keep all inclusion-maximal masks of eligible columns jointly attainable on a rooted subtree with leaf set S, requiring every split so far to be permitted by D. A singleton attains the entire eligible set. At an internal cluster S, each unordered decomposition S = A ∪ B contributes the intersection of an attainable mask for A, one for B, and the mask permitting the split S. Take the maximal elements of all these intersections. A split forbidden by D contributes no mask. Each possible rooted binary subtree has exactly one such decomposition at its root. Replacing a child mask by a superset only enlarges a later intersection, so early removal of dominated masks preserves every maximal root mask.

The complements at the full rooted cluster are precisely the inclusion-minimal hitting-set rows. Columns with identical incidences can share a representative because a minimal hitting set cannot contain two of them. A selected column needs a row hit by it alone. The first cover search works with row bit masks and prunes any future choice destroying all private rows of a selected column. The second search keeps rows hit zero times or exactly once, updates these sets using transposed column incidences, and checks private rows at every step. Branches exhaust the choices in an unhit row. Both use the bound that each further essential column needs a distinct currently unhit row.

## Checks and lower bound

* The shape generator adds a leaf at every edge, deduplicating with centre-rooted canonical tree encodings. Every binary tree with at least four leaves reduces to a smaller one by deleting a leaf and suppressing its neighbour. The sum of n! divided by the automorphism order agrees with the full labelled-tree count.
* Burnside averaging independently verifies each pivot-orbit count. For a label permutation g, average over all r! permutations h of the state names. A leaf cycle of length L can start at any state fixed by h to the power L. Multiply these counts over leaf cycles. Subtract the fixed displayed partitions generated separately by removing at most r−1 tree edges, then average over the tree automorphisms.
* For one prespecified pivot in every shape, project its attainable masks onto up to seven eligible columns. A separate quartet program tests every subset of that projection. It enumerates forbidden quartet resolutions for same-state leaf pairs and solves tree feasibility top-down. These per-shape tests sample the frontier construction. The full orbit and cover counts cover the entire search.
* A second geometry check constructs the partition intersection graph and looks for a proper chordal completion by eliminating vertices. At elimination, all remaining neighbours are made adjacent. A branch is forbidden if this would join two states of one character. Every proper completion admits a perfect elimination order, and every successful order yields a proper completion. This check agreed on all 2,304 projected subsets across eleven-taxon shapes, all 4,736 across twelve-taxon shapes, and all 8,448 across thirteen-taxon shapes. It also confirmed the three grid matrices and their deletions. Run `python3 triangulation.py eleven.json`, `python3 triangulation.py twelve.json` and `python3 triangulation.py thirteen-replay.json` to reproduce it. [Proper triangulations and perfect phylogeny](https://pmc.ncbi.nlm.nih.gov/articles/PMC3558378/)
* The four-state lower bound is the published quartet grid on six taxa. Extra taxa duplicate its first leaf. The checker counts zero displays for the full matrix and a positive number after each single column deletion. Conversely any obstruction on fewer taxa extends by duplicating a leaf, preserving compatibility of each subfamily. [Shutters, Vakati and Fernández-Baca](https://doi.org/10.1186/1748-7188-8-11)

As regression checks, the same frontier program recovered the 50,351 four-state pivot orbits reported by Wu and Peng on ten taxa. On nine and ten taxa with five states, every pair of pivot-orbit and nontrivial-cover counts matched the earlier explicit labelled-tree catalogue shape by shape, up to shape ordering. The reference-tree reduction and portions of the cover search are adapted from Wu and Peng and the earlier five-state replay. The cluster-mask computation, independent orbit counts and quartet projection checks are included here. [Wu and Peng archive](https://doi.org/10.5281/zenodo.24711094) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Five-state replay](../retiredrats-five-state-finite/)



## Fourteen-taxon checkpoint

The search has completed 10 of the 135 reference tree shapes on fourteen taxa, covering 785,423 distinguished-character orbits with 674,655 nontrivial cover decisions. Each recorded shape has an independent orbit count and a quartet and proper-triangulation sample. These records exclude candidate pairs for those reference shapes. A fourteen-taxon upper bound requires all 135 shapes. Repeat a row with `python3 verify.py 14 4 --only-shape I`, adding `--dual` for the rows marked with two solvers. [Completed shape records](fourteen-partial.json)
