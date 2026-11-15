# ADR 0003: Enable `target = "both"` with supplied cross-species contract files

## Status

Accepted (supersedes the `target = "both"` clause of ADR 0002)

## Context

ADR 0002 reserved `target = "both"` until a "Phase 4 cross-species target
contract" existed, and required early calls to fail. That reservation has been
overtaken by implementation: since DOSE 4.7.5 the human-source path accepts
`target = "both"` when `disease_model_file`, `homology_file`, and
`gene_pheno_file` are all supplied, and returns one canonical result containing
both `disease` and `mouse_model` target types.

The behaviour is locked by tests
(`tests/testthat/test-interpretDisease-cross-species.R`), and calls without the
three files still fail early with an actionable error
(`tests/testthat/test-interpretDisease-contract.R`). Leaving ADR 0002 unamended
made the accepted design record contradict the shipped package, which is worse
than either choice alone.

## Decision

- `target = "both"` is enabled for **human source input only**, and only when all
  three contract files are supplied. It is not a "not yet enabled" path.
- Supplying a subset of the files, or omitting them, must fail before analysis.
  Silent degradation to `target = "disease"` remains prohibited.
- `target = "both"` must not collapse the two target types into one column,
  score scale, or evidence vocabulary; each result row keeps its own
  `target_type` and its own evidence rows.
- Mouse-source input still rejects `target = "both"` and `target =
  "mouse_model"`. Enabling them requires a separate decision and a mouse model
  evidence path, not an extension of this ADR.
- `input = "phenotype"` remains gated exactly as ADR 0002 states; this ADR does
  not loosen any phenotype gate.
- Known mouse-model annotations remain lookup evidence. Combining targets does
  not authorise using those annotations as a discovery feature or benchmark
  label.

## Consequences

- The roadmap's canonical API section and ADR 0002 must stop describing
  `target = "both"` as unavailable; the compatibility matrix is now partly
  implemented rather than wholly aspirational.
- A result produced with `target = "both"` mixes two evidence families. Score
  components from different `target_type` rows must not be compared numerically
  without an explicit shared `score_type`.
- ADR 0002 remains authoritative for phenotype gating and for the definition of
  a mouse-model target.
