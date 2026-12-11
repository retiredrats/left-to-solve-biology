# Five-state perfect phylogeny on up to nine taxa

**The maximum number of characters in an inclusion-minimal incompatible family on at most nine labelled taxa, with at most five states per character, is seven.** In particular, an eight-character witness for the five-state branch of the Left to Solve problem requires at least ten taxa. The observation applies to complete character matrices. The general five-state question permits arbitrarily many taxa. [Problem statement](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states)

The seven-character construction is due to Shutters, Vakati and Fernández-Baca. The finite computation reported in PR #113 covered up to eight taxa. Here the upper-bound calculation covers all nine-taxon tree and character types. [Published lower bound](https://doi.org/10.1186/1748-7188-8-11) · [Earlier eight-taxon computation, PR #113](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/113)

## Replay

Run `python3 verify.py` in this directory with Python 3.10 or later and a C++17 compiler named `c++`. The optional `CXX` environment variable selects another compiler. The program uses the standard libraries, compiles in a temporary directory and writes a JSON result after all six tree shapes pass. Each shape checks that its complete catalogue contains 135,135 labelled unrooted binary trees and 18,002 partitions into at most five nonempty states. The six shapes are enumeration representatives under permutations of the nine taxon labels. Their orbits cover all labelled trees.

| Tree shape (zero-based) | Distinguished-character orbits tested | Cases requiring the second cover search |
| ---: | ---: | ---: |
| 0 | 3,244 | 3,061 |
| 1 | 2,134 | 1,969 |
| 2 | 3,896 | 3,647 |
| 3 | 1,335 | 1,231 |
| 4 | 738 | 723 |
| 5 | 397 | 363 |
| **Total** | **11,744** | **10,994** |

## Why the finite enumeration suffices

A compatible family has a binary displaying tree on the labelled taxa. For a character displayed on a tree, its distinct state hulls are disjoint. Expanding these hulls to a partition of the tree shows that cutting at most four edges produces any displayed character with at most five states. The program generates the partitions by cuts. Separately, for each representative tree it checks every one of the 18,002 partitions by testing all quartets required by its distinct state classes.

Consider any minimally incompatible family. Choose a character D in the family displayed by as few binary trees as possible. There is a tree T displaying all the other characters. It cannot display D. For this T and D, eligible characters are those displayed by T with support size at least that of D. Make one row per tree displaying D. A column occurs in a row when that character excludes the corresponding tree. The other characters in the family must hit every row. Deleting any of them must leave at least one row unhit. Conversely, each inclusion-minimal hitting set of eligible columns yields a minimally incompatible family on adjoining D. Removing D restores T. Thus eight or more characters are possible exactly when some case admits a minimal hitting set of size at least seven.

The program examines one T per tree shape and one D per orbit under the label permutations preserving T. A row containing another row adds no constraint on hitting sets. After nonminimal rows are discarded, columns with identical incidences can share one representative because a minimal hitting set uses at most one of them. A size-seven minimal cover needs at least seven distinct rows as private witnesses and seven distinct columns. An empty row rules out every cover.

The C++ search branches on an uncovered row, tests whether every chosen column still has a private row, and bounds the number of further choices by the number of uncovered rows. The Python implementation receives the same reduced incidence data and uses the transposed column-to-rows relation. It tracks the rows hit zero times or exactly once. If a prospective column would take away every private row of an already chosen column, it is removed from further consideration. Both algorithms exhaust the remaining choices in an uncovered row. They return the same negative decision for all 10,994 cases large enough for the test.

## Attaining seven

On seven taxa take three labels A₀ through A₂ and four labels B₀ through B₃. For each adjacent pair in each sequence use the quartet AᵢAᵢ₊₁ | BⱼBⱼ₊₁. Add the closing quartet A₀B₀ | A₂B₃. The two pairs are states and the three remaining taxa are singletons. Duplicate the first and last taxon to obtain nine labelled taxa. Direct split enumeration finds zero binary displays for the full matrix. In construction order, the seven single-character deletions have 3, 1, 3, 3, 1, 3 and 105 displays. The result JSON includes the literal matrix. Any example using fewer than nine taxa can likewise be extended by duplicating a leaf without changing compatibility of any character subset.

## Source and attribution

The tree enumeration, symmetry reduction, compressed support lists, geometric quartet check and native hitting-set routine in `verify.cpp` adapt `nine.cpp` by Peiwei Wu and Qian Peng, distributed under CC BY 4.0. The adaptation extends their four-state search to five states, checks a seven-column cover threshold and exports all eligible cases with completion markers. `verify.py` supplies the separate cover search, lower-bound calculation and replay driver. [Original archive](https://doi.org/10.5281/zenodo.24711094) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
