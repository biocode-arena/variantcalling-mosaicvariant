# Design card: mosaicvariant (variantcalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| bcftools | 0.669 | 0.875 |
| clair3 | 0.507 | 0.875 |
| deepvariant | 0.636 | 0.875 |
| gatk | 0.226 | 0.500 |
| freebayes | 0.500 | 0.625 |

bcftools, clair3 and deepvariant explain the largest share of this tool's components alone (0.875).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 4 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.333.

The reference tools score 0.083 to 0.333 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: bcftools 0.083, clair3 0.286, deepvariant 0.083, gatk 0.292, freebayes 0.333. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| read_likelihood | Categorical allele-count emissions use fixed platform/event-specific error rates in stage one and tested-genotype-dependent error rates in stage two, with genotype dosage determining category probabilities. | no family/method fits: these probabilities do not derive from base or mapping qualities, sum over read alignments, or depend on repeat context. The nearest base_quality_error_model explicitly requires quality-derived error probabilities; its independent_observations variant cannot remove that method requirement. Edit-distance assignment is already mapped as local realignment. |
| genotype_model | The first stage enumerates unordered diploid allele pairs and selects the largest categorical count log likelihood after fixed nonreference and two-alternate penalties, without calculating genotype or variant quality. | no family/method fits literally: site_genotype_posterior requires a heterozygosity or allele-frequency prior and a posterior supplying the call and its quality. Fixed penalties can be interpreted mathematically as unnormalized log priors, but the extraction establishes penalized likelihood maximization, not that specified posterior-and-quality method. This is also not probability-free allele_fraction_rule genotyping. |
| genotype_model | The second stage re-genotypes same-anchor indel groups by maximizing a categorical haplotype-count score over diploid pairs, with genotype-dependent error rates and nonreference penalties including a depth-dependent homozygote penalty; insufficient assigned evidence retains the initial calls. | no family/method fits literally: the score has no reported posterior quality or specified heterozygosity/allele-frequency prior, and its depth-dependent penalty is an evidence-dependent scoring rule. Despite using sequences called haplotypes, it only compares alternative edits at one anchor and does not jointly genotype nearby variants with phase, as haplotype_genotype_posterior requires. It is neither a learned rescoring model nor probability-free rule genotyping. |
| genotype_model | A default post-score rule replaces a reference/alternate genotype with two alternate alleles when both have sufficient assigned support and reference support is small enough relative to the smaller alternate count. | no family/method fits literally: the rule_based_genotyping family is close, but allele_fraction_rule describes deciding variant status and heterozygous versus homozygous status from cut-offs. This rule instead changes the allele identities within an already heterozygous genotype selected by a probabilistic score. It is not post-call annotation filtering because it rewrites the genotype rather than flagging, removing, or re-scoring a call. |

Slots in which the mapping found no component: read_likelihood, genotype_model, phasing, variant_filtering.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 98 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 baadd703ec48.
- Reference library: variantcalling_sota_v1 (bcftools, clair3, deepvariant, gatk, freebayes).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
