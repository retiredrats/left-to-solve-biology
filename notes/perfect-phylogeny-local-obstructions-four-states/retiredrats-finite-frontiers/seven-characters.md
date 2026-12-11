# A taxon bound for a seven-character counterexample

Suppose there is an inclusion-minimal incompatible family of exactly seven complete characters, each with at most four states. Then it has a representative with at most **16 taxa**. If the representative requires 16 taxa, every character has four states. All disconnected pair projections then lie in a connected core of four characters with precisely ten observed joint patterns. Every disconnected pair in the core has two incidence components. This deduction uses Wu and Peng’s separator lemma and their theorem for components of size at most three. [Wu and Peng, manuscript and proofs](https://doi.org/10.5281/zenodo.24711094)

We also replayed the preprint’s pair-envelope checker. It reproduced all 4,704 compatible relation types and all 276,270 maximal envelopes. This checks the finite test used in the component theorem.

**Reduce the taxa.** Delete taxa as long as all seven columns together stay incompatible. Proper column subsets remain compatible after restriction. In the resulting matrix, no pair of taxa can agree off a single column, by the separator lemma for a minimal conflict with more columns than the number of states of any one column. Consequently each single-column deletion leaves N distinct six-column patterns, where N is the number of retained taxa.

**Select four columns.** On the seven columns put an edge ij whenever the bipartite incidence graph of observed i- and j-states has more than one component. Write cᵢⱼ for the number of those components. If every component of the column graph had size at most three, five-column locality in the cited theorem would make the family compatible. Some four vertices therefore support a tree F of three edges in this graph. Delete a column outside those four and let J be the six retained columns. They are compatible.

**Count the observed tuples.** For any compatible set J and any forest F on J, the number of distinct observed tuples is at most

$$1 + \sum_{j\in J}(r_j-1) - \sum_{ij\in F}(c_{ij}-1).$$

Here the first sum ranges over the retained characters in J and rⱼ is the number of observed states of j. To see the estimate, extend the forest to a tree on J and add its vertices parent first. The joint patterns already present define a compatible compound character on the same displaying tree. Distinct patterns have disjoint hulls because their coordinate state classes do. Its incidence with the next character is a forest. Projecting the compound to the parent maps this graph onto the parent–child incidence graph. Adding child j therefore creates at most rⱼ − cᵢⱼ additional patterns. Summing yields the estimate. Unused edges of the extended tree have nonnegative deficits and can be dropped. This is the forest count of Wu and Peng, applied to six retained columns.

In the chosen projection there are six contributions of at most three and three deficits of at least one. Thus N ≤ 1 + 6 × 3 − 3 = **16**. More generally, with k ≥ 6 minimally incompatible four-state columns, the same argument gives a representative on at most 3k − 5 taxa.

**Equality at 16.** Fix the four core columns and their three forest edges. Any specified column can be retained with this core among six columns. A column with fewer than four states, or a forest edge with deficit at least two, would give N ≤ 15. Any edge of the connected core can occur in one of its spanning trees, so every disconnected core pair has exactly two incidence components. If another edge met a vertex outside the core, it could be added to the forest on at most six vertices, giving four deficits and again N ≤ 15. The other three columns therefore have only connected pair projections.

On the four core columns the pattern bound is 1 + 4 × 3 − 3 = 10. Adding two outsiders to make a six-column deletion can add at most three patterns per column. Since that deletion has 16 patterns, the core already has exactly ten. Deleting a leaf of a core spanning tree likewise leaves a three-column projection with exactly eight patterns. The retained two forest edges give at most eight and reattaching the leaf adds at most 4 − 2 = 2.

**Multiplicities at 16.** The ten core patterns have a further restriction. Apart from patterns occurring once, their multiplicities must be one of **(7)**, **(5, 3)**, or **(3, 3, 3)**.

To see this, attach one peripheral character j to the core. This gives exactly 13 patterns. The upper bound is 10 + 3, while a second peripheral must be able to raise the count to 16 by adding at most three. For a core pattern p write mₚ for its taxon multiplicity and dₚⱼ for the number of j-states represented there. Summing dₚⱼ over the ten core patterns gives 13 for every peripheral j.

For two distinct peripherals a and b, the pairs observed in a fixed core pattern form a bipartite forest because they are a subgraph of a compatible pair incidence graph. There are mₚ distinct edges, since the core together with a and b distinguishes all 16 taxa. Hence mₚ ≤ dₚₐ + dₚᵦ − 1 for each p. Summed over patterns this reads 16 ≤ 13 + 13 − 10 = 16. Every fibre inequality is therefore an equality, for each of the three peripheral pairs. Comparing the three equalities shows that all three peripheral state counts in fibre p are the same number dₚ and that mₚ = 2dₚ − 1. The positive excesses dₚ − 1 sum to three. Their only possible multisets are (3), (2, 1), and (1, 1, 1), giving the multiplicities above.

The interval is a necessary condition on taxon-minimal representatives. It supplies no existence claim for a seven-character obstruction.
