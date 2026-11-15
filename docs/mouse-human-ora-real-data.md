# Mouse → human HDO ORA: first real-data check

Date: 2026-11-15. Companion script:
[`data-raw/eval-mouse-ora-real-data.R`](<../data-raw/eval-mouse-ora-real-data.R>).
This is a **positive-control check on one published mouse model**, not a
benchmark and not a claim about the method's accuracy.

## Question

Does a real mouse disease-model transcriptome, projected through the strict
one-to-one map, retrieve the expected human disease — and is any retrieval better
than chance?

## Data and decisions fixed before looking at any result

- Source: GEO [GSE334131](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334131),
  tibialis anterior muscle, 12 samples: mdx ×4, DMD-null ×4, wild type ×4.
- Processed file: `GSE334131_genes_fpkm_expression.xlsx` (contains both FPKM and
  raw counts). Raw counts were used. MD5 `d5dc10dda623b342d87739a48103e266`.
- Contrasts evaluated separately: **mdx vs WT** (primary), **DMD-null vs WT**
  (replication of the same disease, different allele).
- DE: edgeR quasi-likelihood on raw counts, TMM normalisation.
- Detectable background: `filterByExpr()` genes — an assay-specific set, not all
  annotated genes.
- DEG: FDR < 0.05 and |log2FC| > 1.
- Expected human disease: **DOID:11723 Duchenne muscular dystrophy**, chosen from
  the model, not from the results.
- Null: 500 random human gene sets of the observed effective size, drawn from the
  same mapped + HDO-annotated background and scored by the same `ora_gson` call.
  The observed run itself always goes through the public `interpretDisease()`.
- Mapping and HDO snapshot: strict global one-to-one map from the frozen
  2026-11-09 MGI report; HDO `SOURCEDATE 20260930` (refreshed this session,
  `md5 866c455b010b32052f620345e2295aca`).

## Result

| Contrast | Detected | DEGs | Mapped | Effective query | DMD p | DMD p.adjust | Rank | Size-matched rank | Null tail |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| mdx vs WT | 17,096 | 2,576 | 2,042 | 1,067 | 0.0102 | 0.048 | 193 / 906 | 3 / 6 | 0.8% |
| DMD-null vs WT | 17,006 | 1,844 | 1,470 | 804 | 0.109 | 0.286 | 339 / 889 | 4 / 9 | 10.2% |

"Size-matched rank" counts terms whose HDO set size is within 2× of the DMD term
(40 and 39 genes respectively). "Null tail" is the fraction of size-matched
random gene sets whose DMD p-value is at least as small.

Mapping losses were substantial and visible, as designed: for mdx, 245 query
genes were ambiguous and 289 unmapped; 975 of the 2,042 mapped genes carry no
HDO annotation.

### What the top of the list actually contains

mdx vs WT, top five: coronary artery disease, immune system disease, kidney
failure, familial hyperlipidemia, myocardial infarction (p.adjust 5.3e-12 to
7.0e-10). DMD-null vs WT: disease by infectious agent, immune system disease,
coronavirus infectious disease, kidney failure, coronary artery disease.

These are broad, gene-rich DO terms. Their significance tracks annotation
density, not the muscle pathology.

## Interpretation

1. **The expected disease is detectable but not prioritized.** In mdx, Duchenne
   muscular dystrophy is nominally significant (p.adjust 0.048) and beats 99.2%
   of size-matched random gene sets, so the projection carries real signal. But
   it ranks 193rd, behind terms that are far larger.
2. **Raw ORA ranking is dominated by term size.** Within its own size stratum the
   same term ranks 3rd of 6 — competitive, not exceptional. The 193rd place is a
   scale artifact of ranking a 40-gene term against thousand-gene terms.
3. **The two genotype contrasts disagree.** DMD-null vs WT does not reach
   significance (p.adjust 0.286) and its DMD p-value is reached by 10.2% of the
   size-matched random sets. This single dataset does not establish why the
   contrasts differ, nor justify ordering model severity; it only shows that this
   ORA readout is not stable across the two genotypes in this study.
4. **Better ranking needs size-aware scoring, not just a bigger gene list.**
   Matches the roadmap's warning that raw phenotype/annotation counts reward
   annotation density.

## A failed attempt, kept for the record

The first candidate was GEO
[GSE273812](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE273812)
(Cftr knockout, colon and lung; 8 + 8 samples). It was abandoned because the
supplied "normalized counts" are zero-inflated with zeros replaced by 1
(>40% of genes have median 1), so `filterByExpr()` cannot separate detected from
undetected genes: colon gave **0 DEGs** at FDR < 0.05 and |log2FC| > 1, and lung
gave 0 DEGs at FDR < 0.05. Only *Cftr* itself reached p.adjust 0.08. No
enrichment was computed from this dataset, and none of these numbers enter the
table above. File MD5 `df35e5af646854ed8ebb34e8340761e9`.

## Limitations

- One series, one tissue, one disease. Two contrasts of the same gene are not
  independent evidence.
- mdx and DMD-null differ in allele and secondary pathology. This analysis does
  not establish their relative severity or explain the disagreement.
- Labels were fixed by model identity. No negative-control disease was scored, so
  specificity is untested.
- The null controls set size and mapping/annotation coverage, not array-specific
  detectability beyond `filterByExpr()`.
- HDO annotations are gene-level and ontology-propagated; the DMD overlap
  (13 genes) includes genes annotated to the disease through ontology structure,
  not only direct curation.

## What this implies for the next step

- Do not present per-term ORA ranks as model–disease relevance.
- Evaluate at the disease level with size-aware scoring, and pre-register several
  models per disease before comparing methods.
- Report the size-matched rank and the null tail alongside any raw rank.
