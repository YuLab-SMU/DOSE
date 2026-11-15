# Why per-term rank fails, and what actually moves it

Exploration on the same mdx signature (GSE334131), 2026-11-15. Companion script:
[`data-raw/explore-mouse-ora-ranking.R`](<../data-raw/explore-mouse-ora-ranking.R>).
This is an exploration record, not an implemented method. Nothing here is part of
the public API.

## Starting point

[The real-data check](<mouse-human-ora-real-data.md>) found Duchenne muscular
dystrophy (DOID:11723) at p.adjust 0.048 but rank 193 of 906, behind broad terms
such as *coronary artery disease* and *immune system disease*.

Two things had to be separated: is the ranking wrong because of the **score**, or
because of the **query**?

## What was tried

All variants reuse the identical mapped query, effective background and HDO
snapshot from the earlier run, so differences are due to the ranking rule only.
The recomputed hypergeometric p reproduces `ora_gson()` exactly (max absolute
difference 0), so the variants are comparable to the engine.

| Rule | mdx: DMD rank | Top 5 |
|---|---:|---|
| raw hypergeometric p (baseline) | 242 / 2,390 | artery disease; coronary artery disease; immune system disease; kidney failure; urinary system disease |
| hypergeometric z-score | 301 / 2,390 | kidney failure; coronary artery disease; familial hyperlipidemia; artery disease; immune system disease |
| fold enrichment | 1,402 / 2,390 | calcium oxalate nephrolithiasis; protein-energy malnutrition; preterm premature rupture of membranes; intracranial vasospasm; Silver-Russell syndrome |
| restrict to sets ≤ 100 genes | 150 / 2,179 | familial hyperlipidemia; Coronavirus infectious disease; acute kidney failure; hypersensitivity reaction disease; blood coagulation disease |
| percentile within a 1.5× size stratum | 340 / 2,390 | hypersensitivity reaction type III; thrombophilia; familial hyperlipidemia; Coronavirus infectious disease; calcium oxalate nephrolithiasis |

Denominators differ from the earlier 906 because those runs relied on
`ora_gson()` defaults (`minGSSize = 10`, `maxGSSize = 500`), which silently drop
terms outside that size range; these runs use every term with at least one
overlapping gene. That is itself worth knowing: the default size window changes
which terms are even eligible.

**Conclusion 1: no simple rescoring fixes it.** z-scores and fold enrichment are
worse; size-stratified ranking is worse. Size bias is real but modest here
(Spearman between set size and log10 p = −0.233); the dominant problem is that a
1,000-gene query makes hundreds of broad terms significant at once.

## Query size matters more than the score

Using the same DEG table, varying only how the query was defined:

| Query | Effective genes | DMD overlap | DMD p | DMD percentile |
|---|---:|---:|---:|---:|
| all DEG (FDR < 0.05) | 1,518 | 15 | 0.0348 | 4.8% |
| top 100 by \|logFC\| | 34 | 2 | 0.0188 | **1.3%** |
| top 200 by \|logFC\| | 69 | 2 | 0.0685 | 4.0% |
| top 500 by \|logFC\| | 183 | 3 | 0.1049 | 7.3% |
| DEG up only | 819 | 8 | 0.1298 | 15.1% |
| DEG down only | 699 | 7 | 0.1390 | 10.3% |

Note: *Dmd* itself is **not** differentially expressed in mdx muscle
(log2FC −0.60, FDR 0.20), so the disease signal comes from downstream pathology,
which is the honest case to test.

**Conclusion 2:** both too large and too small a query lose the signal; the
"best" size is not stable across settings, which is another reason not to read
absolute ranks.

## Switching to GSEA does not help

Same signature ranked by signed significance, mapped to human, run through
`gseDisease()` on HDO: DMD p = 0.124, p.adjust = 0.253, rank 460 of 937. The same
broad terms top the list (*mitochondrial metabolism disease*, *immune system
disease*).

**Conclusion 3:** the problem is the ontology's annotation structure, not ORA
specifically.

## The hierarchy is the actual problem

For DOID:11723 and its ancestors, raw p-values on the mdx query:

| Term | Overlap genes | p |
|---|---:|---:|
| Duchenne muscular dystrophy (DOID:11723) | 13 | 0.0102 |
| muscular dystrophy (DOID:9884) | 28 | 0.294 |
| myopathy (DOID:423) | 72 | 0.0137 |
| muscle tissue disease (DOID:66) | 72 | 0.0274 |
| muscular disease (DOID:0080000) | 83 | 0.0086 |
| immune system disease (DOID:2914) | 500 | 1.5e-14 |

The child is far more significant than its own parent: the specific term carries
signal its parent does not. That is exactly the situation **conditional
(elim-style) testing** was designed for in GO analysis (Alexa et al., topGO):
test from the most specific term upward and remove genes already explained by a
significant descendant.

A hand-rolled elim pass (α = 0.01, own implementation, not topGO) gives:

| | raw p rank | elim rank |
|---|---:|---:|
| mdx | 193 / 906 (21%) | **52 / 6,181 (0.84%)** |
| DMD-null | 339 / 889 (38%) | 706 / 6,223 (11.4%) |

After elimination, *immune system disease* falls from p = 1.5e-14 to 0.436 and
the dystrophy ancestors fall to 0.16–0.63, while DMD rises to the top 1%.

## But is that improvement real?

Size-matched random queries of the same size, run through the same elim pass
(100 replicates):

| | observed rank percentile | null median | null 5% | tail (random ≤ observed) |
|---|---:|---:|---:|---:|
| mdx | 0.84% | 21.8% | 0.8% | **6%** |
| DMD-null | 11.4% | 19.1% | 1.3% | 20% |

So mdx sits at the edge of the null's 5% quantile and the null tail is 6% — a
suggestive improvement, not a demonstrated one at this sample size. DMD-null
remains indistinguishable from chance.

## What this suggests for the method

1. **Do not expose a per-term ORA rank as model–disease relevance.** It is
   dominated by query size and by ancestor terms absorbing the signal.
2. **The most promising direction is conditional testing over the DO DAG**
   (elim/decorrelated family), not a different ORA score. It is the only variant
   tried that moved the specific disease from the 21st percentile to the top 1%.
3. **Evaluate at the disease-family level with pre-registered models.** A single
   signature, in one allele, is not enough: the two mdx alleles disagree even
   under the improved rule.
4. **Any new rule needs a null calibrated to query size and term size**, and the
   size window must be reported rather than inherited silently from defaults.

## Limitations

- Hand-rolled elim, not a validated implementation; α = 0.01 was not tuned, and
  residual gene sets after removal can be small enough to inflate significance.
- 100 null replicates give a coarse tail estimate; the mdx result needs a few
  thousand to be reported as a p-value.
- One disease, one tissue, one series. The null controls size and mapping
  coverage only.
