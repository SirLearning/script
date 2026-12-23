# Genetics context

The domain language for the v4 genotype release and population-structure analyses in this repository.

## Language

**v4_filtered**:
The v4 genotype release used for this work; it excludes samples whose ploidy is absent from a subgenome and sites with F_MISS at or above 0.5.
_Avoid_: v4 release, v4b_filtered

**K=10 cluster**:
One of ten hard ancestry assignments from the v4 common-cohort ADMIXTURE, produced independently for each subgenome; the same C-number on A, B and D is not the same group and must be reported separately.
_Avoid_: K=10 population, global K=10 group, merged same-number cluster

**evolution_classified**:
The curated evolutionary category of a sample before any consolidation of uncertain labels.
_Avoid_: ADMIXTURE cluster, normalized evolution label

**callable site**:
A genomic position with sufficient callable sequence to contribute its base length to a per-base diversity denominator.
_Avoid_: variant site, reference-length site

**Landrace panel**:
The complete 1,964 LR samples used in each of A, B, and D. It includes all prior-use roles and is not a held-out or independent validation panel.
_Avoid_: LR validation panel, 24-line panel, independent LR holdout

**Cultivar projection**:
The downstream use of the complete 1,576 CL samples as projection recipients after the LR analyses are complete. It is not an independent validation.
_Avoid_: CL validation, independent projection, CL discovery panel

**IBD sharing**:
Pairwise sharing of chromosomal haplotype segments that are identical by descent. It is distinct from a per-locus relatedness statistic and from a copying profile.
_Avoid_: site identity-by-state, pairwise coancestry

**copying profile**:
A recipient's inferred haplotype-level copying contribution from the LR donor panel. It is not a K=10 cluster assignment, a geographic ancestry label, or an IBD-sharing statistic.
_Avoid_: ancestry cluster, K=10 group, admixture proportion
