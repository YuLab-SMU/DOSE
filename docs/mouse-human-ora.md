# Mouse genes → human HDO ORA: first supported slice

Scope: human and mouse only. This path projects a mouse Entrez gene vector to
human disease annotations; it does not diagnose a mouse, establish disease
causality, or rank mouse models. Human-source workflows are unchanged.

## Usage

Supply a complete, frozen local `HOM_MouseHumanSequence.rpt` and the mouse genes
that were eligible to be selected in the experiment. Do not supply human IDs as
the background and do not use only the significant genes as the background.

```r
x <- interpretDisease(
    mouse_genes,                   # character mouse Entrez vector
    organism = "mouse",
    target = "disease",
    ontology = "HDO",             # "auto" also resolves to HDO
    id_type = "ENTREZID",
    orthology = "one_to_one",
    universe = mouse_background,   # explicitly supplied experimental background
    homology_file = "/path/to/frozen/HOM_MouseHumanSequence.rpt",
    explain = "template"
)
as.data.frame(x)
summary(x)$mapping_summary
x@parameters$mapping_audit
x@parameters$analysis_status
evidence(x, type = "ortholog")
evidence(x, type = "gene")
x@sources
```

Gene symbols, Ensembl IDs, ranked mouse genes/GSEA, mouse gene-set lists, broad
homology mapping, mouse-source model targets, phenotype inputs, weighted ORA and
`readable = TRUE` are not supported in this first slice. Numeric Entrez IDs do
not encode organism: callers remain responsible for declaring the correct species.
The file's taxon IDs (10090 and 9606), not symbol capitalization, identify species.

## Mapping and denominator policy

1. Require query inclusion in the supplied mouse background before mapping.
   Duplicate input IDs are deduplicated; row and duplicate counts are recorded.
2. Parse named columns as character and deduplicate class/taxon/Entrez triples.
   Malformed schema, class IDs, taxon IDs or target-species Entrez IDs fail
   explicitly for the whole report. Dropping a malformed row could hide an
   unknown competing partner, including one in another class.
3. Build partner degrees from all human–mouse pairs in the complete report,
   including complex classes. Keep only class-level 1:1 pairs whose mouse and
   human endpoints are globally reciprocal unique. Never recompute eligibility
   after restricting to the experiment or HDO annotation.
4. Convert query and background with the same map. Intersect both with the human
   genes actually present in the HDO GSON used for scoring. These are the ORA
   denominators, even if `options(enrichment_force_universe = TRUE)` is set.
5. Run the existing `enrichit::ora_gson()` engine with this same GSON snapshot;
   preserve the existing ORA size/cutoff and multiple-testing behavior.

The [complete-source audit](<mouse-human-ortholog-audit.md>) found 18,783 local
1:1 pairs but only 17,091 globally reciprocal-unique pairs in the frozen
2026-11-13 download. This is a conservative homology-class policy, not an
independent sequence-based validation of orthology or functional conservation.

## Reading the output

The result has `query$organism = "mouse"` and
`parameters$analysis_organism = "human"`. Disease IDs remain HDO DOIDs, not MONDO.

`parameters$mapping_audit` is a full background ledger, with `in_query` flags.
Its `status` is `one_to_one`, `ambiguous`, or `unmapped`. Ambiguous rows retain
available candidate human IDs and class IDs but never contribute to scoring.
Unmapped IDs are retained with missing human/class IDs when unavailable.
`annotated` indicates HDO membership, not mapping eligibility; `in_effective`
requires both strict mapping and HDO membership.

`parameters$mapping_summary` contains one row for each scope (`query`,
`universe`), with unique `input_count`, `mapped_count`, `ambiguous_count`,
`unmapped_count`, `annotated_count`, and `effective_count`. The last two agree
in this ORA slice because annotation intersection is the final denominator
restriction. `input_row_count` and `duplicate_count` separately count raw input
rows and duplicate losses. The mapped/effective human ID vectors are also stored.

`analysis_status` distinguishes:

- `no_mapping`: no query gene passes strict mapping (ambiguous/unmapped losses
  remain distinguishable in the ledger);
- `no_annotation`: query genes map, but none has HDO annotation;
- `no_enriched_disease`: annotated query exists but no target remains after size
  and significance filtering;
- `ok`: at least one ranked disease is returned.

All audit metadata and input fingerprints survive empty results and `top`
truncation. Empty results do not contain dangling target-linked evidence rows.

Each retained disease has `ortholog` evidence rows with explicit mouse and human
Entrez IDs and homology class ID. Its HDO `gene` evidence points back to the
ortholog row through `derived_from_evidence_id` and shares `evidence_path_id`.
Conversion is not a second independent disease experiment. `overlap_gene_count`
counts human overlap genes; `evidence_count` counts trace rows. The result also
shows `query_gene_count` and `universe_gene_count` (effective ORA denominators).

## Provenance and limitations

The supplied report's bytes and the actual HDO scoring tables are fingerprinted
with MD5, with the algorithm and scope recorded. HDO fingerprints serialize the
`gsid2gene` and `gsid2name` tables as uncompressed RDS version 2. An unknown source
release remains labelled `unknown`; a content checksum does not establish the
original publication provenance or license. The homology file is fingerprinted
before and after parsing to detect a concurrent replacement.

HDO currently reduces Alliance annotations to disease–gene links and propagates
ontology membership. These evidence rows identify the scoring relation and
analysis snapshot, not the original disease-gene source record or an independently
validated causal relationship. No paper-level provenance or phenotype evidence
is claimed. The local full source is kept outside the repository; redistribution
permission has not been established. Do not publish source data or a derived
mapping without verifying the applicable terms.

## Offline acceptance test

The synthetic reports in `tests/testthat/fixtures/mouse-ora/` exercise duplicate
rows, complex classes, cross-class endpoint collisions, malformed data, and
unmapped IDs. Tests replace only the annotation loader with a tiny GSON and run
the real ORA engine. Mouse results must equal human `enrichDisease()` results for
the independently hand-mapped query/background, including P values and adjusted
P values. No network or live annotation is required by these new tests.

## Complete-map / cached-HDO integration check (2026-11-13)

A separate integration smoke used the full downloaded MGI report and the locally
cached HDO annotation. The loader explicitly reported that this HDO cache was
outdated; its release is `unknown`. It was deliberately not refreshed mid-check.
These counts describe this fingerprinted cache, not the current online release:

| Full-report mouse background stage | Unique genes |
|---|---:|
| Input mouse Entrez IDs | 21,927 |
| Globally strict mapped mouse/human pairs | 17,091 |
| Ambiguous mouse IDs excluded | 3,091 |
| Unmapped mouse IDs | 1,745 |
| Strict pairs with cached HDO annotation (effective background) | 7,487 |

The test query was the first ten HDO-annotated pairs in an independently
constructed strict map, **not an experimental gene signature or a disease
recovery benchmark**. Its effective query size was ten. All 92 returned disease
rows matched the independently mapped human ORA in nominal and adjusted P values;
full-map counts and target-linked evidence checks passed. The number of diseases
is not a biological accuracy metric.

Input fingerprints:

- MGI source MD5: `32ff192209b576e7063b0d40d698a175`.
- HDO scoring-table MD5: `bd408826f87c92910766c1003fc2e251`.

The exact external [validation script](</home/wang/.cache/DOSE/audit-20261113/validate-mouse-ora.R>),
[run log](</home/wang/.cache/DOSE/audit-20261113/validate-mouse-ora.log>) and
[frozen HDO scoring tables](</home/wang/.cache/DOSE/audit-20261113/HDO-scoring-tables.rds>)
are retained outside Git. From the package root, the script can be rerun with
`R_LIBS_USER=~/Rlib Rscript ~/.cache/DOSE/audit-20261113/validate-mouse-ora.R`;
it loads the current cached HDO, so verify its output checksum before comparing
with this recorded run. The frozen tables preserve the exact old scoring input
for reconstruction if the normal annotation cache is later updated.
