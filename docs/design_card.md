# Design card: quartetturn (phylo)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| fasttree | 0.476 | 0.833 |
| raxml-ng-fast | 0.471 | 0.500 |
| veryfasttree | 0.476 | 0.833 |
| iqtree-fast | 0.686 | 0.833 |
| veryfasttree-cuda | 0.476 | 0.833 |

fasttree, veryfasttree, iqtree-fast and veryfasttree-cuda explain the largest share of this tool's components alone (0.833).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.262.

The reference tools score 0.000 to 0.139 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: fasttree 0.000, raxml-ng-fast 0.083, veryfasttree 0.000, iqtree-fast 0.139, veryfasttree-cuda 0.000. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| starting_tree | For larger inputs, farthest-first anchors define disjoint nearest-anchor groups; neighbor-joining group trees are attached through split anchor pendant edges to an anchor backbone before likelihood search. | No starting_tree family/method fits the decomposition-and-assembly choice beyond the separately mapped neighbor-joining subroutine. subset_decomposition_merging is in topology_search, whose slot description concerns improvement after the starting tree; scope rule 5 places this construction in starting_tree according to its actual role. |
| substitution_model | For protein data, a reversible transition kernel combines identity, equilibrium within five fixed residue groups, and global equilibrium using alignment-derived frequencies. | No family/method fits this group-structured protein kernel: empirical_amino_acid_matrix requires a fixed exchangeability matrix estimated beforehand from many alignments. The three kernel terms are not latent site classes, so neither profile_mixture nor matrix_mixture applies. |
| parameter_optimisation | Branch lengths are selected by finite multiplicative grids, for central edges during NNI and for all edges in one final pass whose conditional choices share pre-pass messages and are installed together. | The univariate_search family fits, but neither listed method does: a finite grid is not derivative-based Newton-Raphson or a bracketed Brent search. Simultaneous installation is not joint quasi-Newton optimization, and there are no repeating branch/model blocks to support alternating_rounds. The grid choices are one method used in two phases, not two optimizer components. |

Slots in which the mapping found no component: parameter_optimisation, model_selection, branch_support.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 174 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 01774f69d309.
- Reference library: phylo_sota_v1 (fasttree, raxml-ng-fast, veryfasttree, iqtree-fast, veryfasttree-cuda).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
