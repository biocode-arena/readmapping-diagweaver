# Design card: diagweaver (readmapping)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pbmm2 | 0.000 | 0.000 |
| winnowmap | 0.475 | 0.487 |
| strobealign | 0.608 | 0.693 |
| minimap2 | 0.499 | 0.560 |
| snap-aligner | 0.293 | 0.247 |
| bwa-mem2 | 0.464 | 0.540 |
| lra | 0.652 | 0.520 |
| nextgenmap | 0.563 | 0.487 |
| dragmap | 0.623 | 0.640 |
| ngmlr | 0.542 | 0.487 |
| bowtie2 | 0.447 | 0.467 |

strobealign explains the largest share of this tool's components alone (0.693).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 5 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.401.

The reference tools score 0.000 to 1.000 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pbmm2 1.000, winnowmap 0.036, strobealign 0.250, minimap2 0.062, snap-aligner 0.222, bwa-mem2 0.125, lra 0.062, nextgenmap 0.000, dragmap 0.143, ngmlr 0.222, bowtie2 0.119. Each reference is scored against the other 10 references and this tool against all 11, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| reference_index | The reference seed index is a sorted array of selected canonical seed keys and positions, queried by exact-key binary-search ranges or shorter-prefix ranges with a directory that narrows the searches. | no family/method fits: kmer_position_table literally requires a hash or direct-address table from seed keys to position lists; the directory here only bounds binary searches over a sorted key array. This is also not an index of reference suffixes supporting arbitrary-length text matches. Packing, radix passes and the accelerating directory are not separate components. |
| candidate_selection | Short-read search processes rare seeds first, limits common seeds to spatially separated query starts, and stops adding seed groups after the hit budget is exceeded. | no family/method fits: this is occurrence-dependent thinning and budgeted acquisition of seed hits, not simply rejecting every seed above an occurrence cap. prioritised_extension_order describes alignment evaluation and improvement-based stopping, which these anchors do not show. The method is recorded as one selection policy, not as separate parameter cutoffs. |
| base_level_alignment | For long-read gap segments that are too large or length-disparate, the mapper assigns a common-length diagonal alignment followed by the residual insertion or deletion without optimizing base-level alignment. | no family/method fits: this default-path approximation decides base correspondence and gap placement without DP or a successful Hamming-distance screen. It is not merely output formatting, a free affine long gap, bounded edit distance, or split alignment. |
| alignment_selection | Short reads retain a best-scoring placement after same-strand positional deduplication or the joint pair decision; long reads align only the best-scoring chain, with no secondary reporting, explicit random tie rule, or reranking after final traceback. | no family/method fits: the ontology lacks best-only score selection with positional deduplication. This policy neither marks overlapping read spans as secondary, picks tied hits pseudo-randomly, nor reports all admissible hits. Pair scoring is mapped in its own slot rather than invented here. |
| mapping_quality | Long-read MAPQ scales the best-versus-alternative chain-score ratio by the query span covered between terminal anchors, excludes nearby-diagonal competitors, and caps confidence for low coverage. | no family/method fits: the chain_margin family fits, but its only method explicitly requires anchor count. This formula uses anchor-span coverage instead, which is not anchor count; using that method with unlisted would not repair the mismatch. No final alignment score or candidate posterior is involved. |

Slots in which the mapping found no component: reference_index, split_and_structural_alignment, alignment_selection.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 198 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ce899c85f2ec.
- Reference library: readmapping_sota_v1 (pbmm2, winnowmap, strobealign, minimap2, snap-aligner, bwa-mem2, lra, nextgenmap, dragmap, ngmlr, bowtie2).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
