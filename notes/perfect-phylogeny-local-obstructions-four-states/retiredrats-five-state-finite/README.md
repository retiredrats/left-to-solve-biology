# Five-state perfect phylogeny on up to ten taxa

**The maximum size of an inclusion-minimal incompatible family of complete characters on at most ten labelled taxa, with at most five states per character, is seven.** An eight-character witness in the five-state branch therefore requires at least eleven taxa. The problem for arbitrarily many taxa remains open. [Problem statement](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states)

Shutters, Vakati and Fernández-Baca give the seven-character lower bound. PR #113 reported the finite upper bound through eight taxa. The computations here extend that upper bound through nine and ten taxa. [Published lower bound](https://doi.org/10.1186/1748-7188-8-11) · [Earlier finite computation, PR #113](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/113)

## Reproduce the result

On Linux or macOS, run `python3 verify.py 9` and `python3 verify.py 10`. Python 3.10 or later and a C++17 compiler are sufficient. The optional `CXX` variable selects the compiler. The program compiles in a temporary directory and streams each reduced problem to a second solver. The catalogue is shared between workers. The default is three concurrent tree shapes. The complete ten-taxon dual replay used `python3 verify.py 10 --jobs 7`. A smaller value reduces peak memory. Each worker emits a completion record, and the final JSON requires all shapes to pass.

| Taxa | Labelled binary trees | Partitions into at most five states | Tree shapes | Distinguished-character orbits | Nontrivial cover decisions |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 135,135 | 18,002 | 6 | 11,744 | 10,994 |
| 10 | 2,027,025 | 86,472 | 11 | 90,325 | 86,722 |

The complete ten-taxon upper bound used the transposed private-row search for all 11 shapes. Both cover solvers agreed on all 86,722 nontrivial decisions across the 11 ten-taxon shapes and all 10,994 decisions across the six nine-taxon shapes. The complete ten-taxon replay reproduced the archived JSON field for field.

The per-shape counts, explicit lower-bound matrices and individual deletion counts are in [results.json](results.json). The shape representatives account for every labelled tree under taxon permutations.

## Why the finite enumeration suffices

A compatible family has a binary displaying tree on the labelled taxa. For a character displayed on a tree, its distinct state hulls are disjoint. Expanding these hulls to a partition of the tree shows that cutting at most four edges produces any displayed character with at most five states. The program generates the partitions by cuts. Separately, for each representative tree it checks every one of the partitions in the corresponding catalogue by testing all quartets required by its distinct state classes.

Consider any minimally incompatible family. Choose a character D in the family displayed by as few binary trees as possible. There is a tree T displaying all the other characters. It cannot display D. For this T and D, eligible characters are those displayed by T with support size at least that of D. Make one row per tree displaying D. A column occurs in a row when that character excludes the corresponding tree. The other characters in the family must hit every row. Deleting any of them must leave at least one row unhit. Conversely, each inclusion-minimal hitting set of eligible columns yields a minimally incompatible family on adjoining D. Removing D restores T. Thus eight or more characters are possible exactly when some case admits a minimal hitting set of size at least seven.

The program examines one T per tree shape and one D per orbit under the label permutations preserving T. A row containing another row adds no constraint on hitting sets. After nonminimal rows are discarded, columns with identical incidences can share one representative because a minimal hitting set uses at most one of them. A size-seven minimal cover needs at least seven distinct rows as private witnesses and seven distinct columns. An empty row rules out every cover.

The C++ search reads the remaining rows to identify which selected columns own a private row. It rejects a partial cover if a selected column has lost its last private row. The Python search uses transposed column-to-row incidences and tracks two sets of rows by bit masks, those hit zero times and those hit exactly once. Both remove future choices that hit every private row of an already selected column. Every additional essential choice needs a distinct currently unhit row. Branching on the choices in an uncovered row and excluding the choices already explored exhausts all possible minimal covers. The searches share the reduced incidences and use separate implementations to decide them.

## Attaining seven

Take taxa A₀, A₁, A₂ and B₀, B₁, B₂, B₃. For each pair of adjacent labels from each sequence use the quartet AᵢAᵢ₊₁ | BⱼBⱼ₊₁. Add the closing quartet A₀B₀ | A₂B₃. The two pairs are states and the remaining three taxa are singletons. Duplicate A₀ and B₃ for nine labelled taxa and also A₁ for ten. Independent split enumeration finds zero binary displays for each full matrix. The seven deletion counts are 3, 1, 3, 3, 1, 3 and 105 on nine taxa. On ten taxa they are 3, 1, 3, 3, 1, 3 and 441. Duplicating or removing a duplicate leaf preserves compatibility of every character subset, so the upper bound for ten taxa includes every smaller taxon set.

## Source and attribution

The tree generation, symmetry reduction, compressed support lists and geometric quartet check are adapted from Peiwei Wu and Qian Peng's four-state `nine.cpp`, distributed under CC BY 4.0. The five-state extension uses four cuts, compact column indices, two cover searches and explicit per-shape completion checks. The directory also includes the lower-bound calculation and replay driver. [Original archive](https://doi.org/10.5281/zenodo.24711094) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
