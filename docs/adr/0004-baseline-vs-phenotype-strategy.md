# ADR 0004: Gene-mapping ORA is the baseline; phenotype semantics is the research direction

## Status

Accepted

## Context

DOSE 4.7.5 implements a mouse Entrez gene vector → strict one-to-one ortholog
projection → human HDO over-representation analysis. A single-disease check
(GSE334131, mdx vs WT) showed the expected disease is detectable but ranked
193/906 behind broad, gene-rich terms, and that two alleles of the same model
disagreed. Follow-up exploration found that rescoring, GSEA, and query-size
tuning did not fix the ranking, while the ontology hierarchy and the size of the
gene list dominated it.

Two responses were possible: keep improving this ranking, or treat it as the
comparison standard and move the research claim elsewhere. Without a recorded
decision, later work would drift between the two, and a tuned baseline could be
mistaken for the intended contribution.

## Decision

- The mouse-gene → human-HDO ORA path is the **baseline**. It is kept simple,
  transparent, and reproducible; it is not optimised against single datasets and
  is not presented as the scientific contribution.
- The research direction is **semantic comparison of human disease phenotype
  profiles (HPO) with mouse model phenotype profiles (MP)**, anchored by a
  versioned MP–HPO mapping and integrated with — not substituted for — gene and
  ortholog evidence.
- Any claim that phenotype evidence improves ranking must be supported by a
  paired comparison against the gene baseline on the same folds, candidate
  universe, and tuning split. A null or negative result must be reported as such.
- Composite scores are not introduced until component definitions and weights
  are frozen and validated on independent data. Disagreeing evidence channels are
  reported as disagreement rather than averaged away.
- Absence of annotation is never encoded as biological absence: results use
  support / conflict / missing / ambiguous (the existing `direction` vocabulary),
  with computability recorded at result level rather than as a fifth direction,
  and low-coverage
  queries abstain instead of receiving a zero score.
- Existing within-ontology similarity (`doseSim()`/`doSim()` over HDO/HPO/MPO) is
  reusable infrastructure. Cross-ontology profile comparison is **new** and must
  be validated separately; cross-ontology similarity scores may not be assumed
  comparable to within-ontology information content.

## Consequences

- Roadmap phases that build gene-based cross-species ranking functions are
  secondary to the phenotype data, mapping, and comparison work; their ordering
  changes accordingly.
- `docs/cross-species-strategy.md` becomes the governing statement of stages and
  gates; the roadmap keeps the data and API specifications.
- Benchmark design must separate two controls so that the contribution of
  semantics is measured rather than assumed:
  - **baseline A** keeps the main method's MP–HPO mapping set and predicates but
    performs only strict equality matching after projection, with no semantic
    extension. It is the reference for every "semantics helped" claim.
  - **baseline B** additionally restricts mapping to strict `exact` predicates,
    isolating the effect of a wider mapping set. It is reported alongside A and
    never substitutes for it.
  A gain over B but not over A means the improvement came from broader mapping,
  and must be described that way.
- Publication framing must describe the baseline as a baseline. If phenotype
  gates fail, the claim narrows to evidence lookup and descriptive comparison
  instead of falling back to the gene ranking as if it met the objective.
