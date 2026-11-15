# Stage 1 coverage audit: can HPO disease profiles meet MP model profiles?

Date: 2026-11-15. Script:
[`data-raw/stage1-coverage-audit.R`](<../data-raw/stage1-coverage-audit.R>).
This measures whether the planned phenotype comparison has enough data to exist
at all. It computes no score and ranks nothing.

## Inputs (frozen, checksummed)

| File | Size | MD5 | Version |
|---|---:|---|---|
| `phenotype.hpoa` | 35.8 MB | `b4125a21c9ba916d10ce7551e55ead53` | HPOA 2026-09-02, hpo 2026-09-01 |
| `MGI_PhenoGenoMP.rpt` | 54.2 MB | `c9a73f75798113dc82bb8c460a1e3e67` | MGI live report, accessed 2026-11-15 |
| `mp_hp_mgi_all.sssom.tsv` | 0.3 MB | `57696c0f78cbf619ddd8481ddb2c50f0` | mapping-commons `master`, MGI-generated |

Source URLs: `purl.obolibrary.org/obo/hp/hpoa/phenotype.hpoa`;
`informatics.jax.org/downloads/reports/MGI_PhenoGenoMP.rpt`;
`raw.githubusercontent.com/mapping-commons/mh_mapping_initiative/master/mappings/mp_hp_mgi_all.sssom.tsv`.

All three downloaded directly; no proxy was needed for these endpoints.

## Headline numbers

- **HPOA**: 12,880 diseases, 11,648 distinct HPO terms, 733 `NOT` rows (0.3%).
  Median 17 terms per disease (IQR 8–30).
- **MGI**: 76,826 genotypes, 11,675 distinct MP terms.
  Median **3** MP terms per genotype (IQR 1–7) — model profiles are small.
- **Mapping**: 1,564 MP–HP pairs, 1,355 MP and 1,148 HP terms.
  `exactMatch` 625, `broadMatch` 438, `narrowMatch` 335, `relatedMatch` 159,
  `closeMatch` 7. 19.9% of mapped HPO terms fan out to more than one MP.

## Coverage is much thinner than the plan assumed

| Accepted predicates | HPO terms covered | MP terms covered | Median disease fraction mapped | Median model fraction mapped |
|---|---:|---:|---:|---:|
| exact only | 4.8% | 4.7% | 0.18 | **0.00** |
| exact + broad | 6.1% | 8.1% | 0.21 | 0.13 |
| all predicates | 9.2% | 11.0% | 0.36 | 0.31 |

Median *disease-level* coverage tops out at about **36%** even when every
predicate is accepted, and **model-level coverage is 31%** — with a median of
three MP terms, a typical model maps **zero** terms under an exact-only policy.

Coverage improves with profile size, as expected, but never gets high:

| Disease terms | n | Median mapped fraction | IQR |
|---|---:|---:|---|
| 1–4 | 1,611 | 0.00 | 0.00–0.50 |
| 5–9 | 2,298 | 0.22 | 0.11–0.43 |
| 10–19 | 3,348 | 0.33 | 0.20–0.50 |
| 20–39 | 3,714 | 0.42 | 0.29–0.55 |
| 40+ | 1,909 | 0.47 | 0.37–0.57 |

## How many queries could be computed at all

| Threshold (mappable unique terms) | Diseases | Genotypes |
|---|---:|---:|
| ≥ 1 | 11,438 (88.8%) | 48,391 (63.0%) |
| ≥ 3 | 8,894 (69.1%) | 19,119 (24.9%) |
| ≥ 5 | 7,219 (56.0%) | 9,518 (12.4%) |
| ≥ 10 | 4,498 (34.9%) | 2,054 (2.7%) |
| ≥ 20 | 1,754 (13.6%) | 178 (0.2%) |

The binding constraint is on the **model** side: at a threshold of 5 mappable
phenotypes, only 12.4% of genotypes qualify, against 56% of diseases.

## Frequency annotations are usable but heterogeneous

Of positive HPOA rows: 21.9% have no frequency, 36.3% use a ratio (`1/2`),
41.8% use an HPO frequency term. No other formats appear. This supports
frequency-aware weighting, but the 21.9% blank rate means "no frequency" must be
handled as unknown, not as rare.

## What this means for the decisions

1. **Exact-only as the main analysis is not viable.** Median model coverage is
   zero; there would be almost nothing to compare. Any main analysis needs at
   least `exact + broad`, and the predicate choice must be justified by these
   numbers rather than by principle alone.
2. **The corpus must be selected by coverage, not by disease fame.** At
   ≥5 mappable terms the usable set is 56% of diseases but only 12% of
   genotypes; a "well-annotated diseases" corpus will over-represent large,
   heavily curated profiles and must include explicit low-coverage abstention
   cases.
3. **`noncomputable` will be common, not exceptional.** Reporting it as a real
   outcome, rather than as a footnote, is a requirement of the design, not a
   nicety.
4. **Model profiles are the weak side.** Median 3 MP terms means many genotypes
   cannot support coverage-based reasoning regardless of how good the semantic
   measure is. This argues for picking model contexts with richer phenotypes, or
   for reporting per-context availability rather than a single model score.

## Limitations

- The MGI report is a live `latest` file with no release identifier; only its
  access date and checksum pin it. A temporal split needs archived snapshots.
- The MP–HP mapping comes from a `master` branch of a mapping-commons repository
  with no release tag. Predicate counts and coverage must be re-measured if the
  file changes.
- Coverage is measured as "term has at least one mapping". It says nothing about
  whether the pairing is biologically correct; false mappings would inflate it.
- HPOA covers rare diseases (OMIM/DECIPHER/ORPHA). Common diseases will be
  under-represented, which biases any corpus built from it.
- No ontology ancestor propagation was applied on either side; propagated
  coverage would look higher and is deliberately not used here.
