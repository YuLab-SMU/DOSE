# MGI mouse–human mapping audit

Audit date: 2026-11-13. Scope: evidence for the approved first-stage mouse Entrez
vector → human HDO ORA, with an explicit mouse universe and strict global
one-to-one mappings. This report audits the source, not an implemented ORA API.
The standalone [audit script](<../data-raw/audit-mouse-human-ortholog.R>) takes one
local file and prints counts using base R only; it neither downloads nor writes
mapping data and does not depend on any new package runtime helper.

## Finding

**Class-local 1:1 filtering is insufficient.** There are 18,783 classes containing
one human and one mouse Entrez ID, but only **17,091 distinct pairs** survive
reciprocal uniqueness across the complete class-derived mouse–human graph.
Another **1,692 local-1:1 pairs must be rejected** because an endpoint has another
partner elsewhere. Human genes recur across classes: 1,198 human IDs belong to
multiple classes; no mouse IDs do.

The graph here means every human × mouse co-membership in every class, including
complex classes, before any 1:1 selection. It does **not** mean independently
validated orthology, reciprocal best sequence hits, or functional equivalence.

## Source and retrieval provenance

- URL: <https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt>
- Complete local source: [external cached report](</home/wang/.cache/DOSE/audit-20261113/HOM_MouseHumanSequence.rpt>).
- Direct attempt: 2026-11-13T13:08:03Z–13:08:33Z (21:08:03–21:08:33 +08:00).
  HTTP 200 headers arrived, but curl exited 28 at 30 seconds after receiving
  1,925,902 of 15,112,917 bytes. That incomplete body was not audited.
- Required proxy retry: 2026-11-13T13:08:50Z–13:09:14Z
  (21:08:50–21:09:14 +08:00); curl exit 0, HTTP 200, 15,112,917 downloaded bytes.
  The retry overwrote the incomplete body with the full response.
- Response Last-Modified: `Mon, 09 Nov 2026 13:09:47 GMT`.
- ETag: `"e69ad5-65fd7ad1ecba5"`; Content-Length: `15112917`.
- Local size: **15,112,917 bytes**, **46,522 newline-terminated lines**
  (one header plus 46,521 records). Size agrees with Content-Length and curl.
- SHA-256: `0b8eb746eb41eb9505b3bf3c5c8b986aba8a51e6a75df77642dcac34322aeb06`.
- Source redistribution/license terms were **not verified**; permission is
  unknown. No permission to redistribute is inferred from public download access.
  Do not vendor this source or publish a derived mapping without checking terms.

### Exact retrieval and audit commands

Working directory: `/home/wang/data/source/clusterProfiler_family/DOSE`.
The actual direct and proxy invocations were:

```bash
mkdir -p "$HOME/.cache/DOSE/audit-20261113"
date -u +'%Y-%m-%dT%H:%M:%SZ'
curl --noproxy '*' --connect-timeout 10 --max-time 30 --fail --location --show-error --silent --dump-header "$HOME/.cache/DOSE/audit-20261113/direct.headers" --output "$HOME/.cache/DOSE/audit-20261113/HOM_MouseHumanSequence.rpt" --write-out 'http_code=%{http_code}\nsize_download=%{size_download}\nurl_effective=%{url_effective}\n' https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt
rc=$?; printf 'curl_exit=%s\n' "$rc"
date -u +'%Y-%m-%dT%H:%M:%SZ'
# Direct exit 28; then the following separate proxy retry:
date -u +'%Y-%m-%dT%H:%M:%SZ'
curl --proxy http://127.0.0.1:7897 --noproxy '' --connect-timeout 10 --max-time 30 --fail --location --show-error --silent --dump-header "$HOME/.cache/DOSE/audit-20261113/proxy.headers" --output "$HOME/.cache/DOSE/audit-20261113/HOM_MouseHumanSequence.rpt" --write-out 'http_code=%{http_code}\nsize_download=%{size_download}\nurl_effective=%{url_effective}\n' https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt
rc=$?; printf 'curl_exit=%s\n' "$rc"
date -u +'%Y-%m-%dT%H:%M:%SZ'
if [ "$rc" -eq 0 ]; then
  sha256sum "$HOME/.cache/DOSE/audit-20261113/HOM_MouseHumanSequence.rpt"
  wc -lc "$HOME/.cache/DOSE/audit-20261113/HOM_MouseHumanSequence.rpt"
fi
export R_LIBS_USER=~/Rlib
Rscript data-raw/audit-mouse-human-ortholog.R "$HOME/.cache/DOSE/audit-20261113/HOM_MouseHumanSequence.rpt" > "$HOME/.cache/DOSE/audit-20261113/audit-counts.tsv"
Rscript --version
```

Proxy output: `http_code=200`, `size_download=15112917`, effective URL unchanged,
`curl_exit=0`. Audit exit: **0**. R: **4.6.2 (2026-10-29)**.
Raw output is in the [external count log](</home/wang/.cache/DOSE/audit-20261113/audit-counts.tsv>).
The latest source URL is mutable: future downloads need not match this checksum.

## Inspected schema and counting rules

The file has 13 tab-separated columns, in order:

1. `DB Class Key`
2. `Common Organism Name`
3. `NCBI Taxon ID`
4. `Symbol`
5. `EntrezGene ID`
6. `Mouse MGI ID`
7. `HGNC ID`
8. `OMIM Gene ID`
9. `Genetic Location`
10. `Genome Coordinates (mouse: GRCm39 human: GRCh38)`
11. `Nucleotide RefSeq IDs`
12. `Protein RefSeq IDs`
13. `SWISS_PROT IDs`

Taxa are human **9606** and laboratory mouse **10090**. IDs are read as strings;
no numeric conversion, splitting of RefSeq lists, or symbol-based joining is used.
The deduplication key is exactly **class + taxon + Entrez ID**, not whole rows,
symbols, sequence identifiers, or gene IDs alone. Cardinalities count unique valid
Entrez IDs per taxon per class. Valid syntax is `^[1-9][0-9]*$` for class, taxon,
and Entrez identifiers; blank, zero, negative, leading-zero and nonnumeric values
fail. This does not establish whether an Entrez ID is current, withdrawn, merged,
or assigned to the correct organism in current NCBI records.

Any class with a syntactically invalid gene/taxon row is excluded from strict
candidates in its entirety; valid rows in that class still contribute to global
partner degrees, conservatively preventing false uniqueness. There are no such
rows/classes in this snapshot. Invalid class rows cannot be assigned to a class
and are excluded and counted. Non-target taxa are counted and not mapped.

## Complete computed counts

| Metric | Count |
|---|---:|
| Raw records | 46,521 |
| Raw human rows | 24,592 |
| Raw mouse rows | 21,929 |
| Distinct class/taxon/Entrez triples | 46,519 |
| Duplicate triple rows removed | 2 |
| Valid target-species triples | 46,519 |
| Human valid triples | 24,592 |
| Mouse valid triples | 21,927 |
| Unique human Entrez IDs | 19,366 |
| Unique mouse Entrez IDs | 21,927 |
| Classes total | 21,928 |
| Classes with both species | 20,181 |
| Human-only classes | 2 |
| Mouse-only classes | 1,745 |
| Classes with neither valid target species | 0 |
| 1 human : 1 mouse classes | 18,783 |
| 1 human : many mouse classes | 1 |
| Many human : 1 mouse classes | 1,397 |
| Many human : many mouse classes | 0 |
| Cross-species edges before pair deduplication | 24,585 |
| Distinct cross-species pairs | 24,585 |
| Human genes with multiple mouse partners | 1,199 |
| Mouse genes with multiple human partners | 1,397 |
| Human genes in multiple classes | 1,198 |
| Mouse genes in multiple classes | 0 |
| Global reciprocal-unique pairs | 17,091 |
| Untainted local-1:1 distinct candidate pairs | 18,783 |
| Local-1:1 AND global reciprocal-unique pairs | 17,091 |
| Local-1:1 pairs rejected by global degrees | 1,692 |
| Invalid class rows | 0 |
| Invalid taxon rows | 0 |
| Invalid Entrez rows (all taxa) | 0 |
| Blank Entrez rows | 0 |
| Nonblank invalid Entrez rows | 0 |
| Target-species invalid Entrez rows | 0 |
| Valid but non-target taxon rows | 0 |
| Tainted classes | 0 |

The two later duplicate triple occurrences are mouse `Try5` (class `52454015`,
Entrez `103964`) and mouse `Myoparr` (class `52461157`, Entrez `114004354`).

Exact class cardinality distribution (human and mouse counts in that order):

```text
human  mouse  classes
0      1      1745
1      0      1
1      1      18783
1      2      1
2      1      737
3      1      262
4      1      117
5      1      50
6      1      20
7      0      1
7      1      33
8      1      17
9      1      14
10     1      14
11     1      26
12     1      7
13     1      17
14     1      17
15     1      24
17     1      7
20     1      1
21     1      28
23     1      1
26     1      5
```

## Validation commands and results

The script asserts uniqueness of both endpoints in the strict map, conservation
of valid triples, and agreement between summed class cross-products and expanded
edges. These checks passed on the complete downloaded file. Additional checks
were executed with the following base-R command (fixture and logs remain outside
the repository):

```bash
export R_LIBS_USER=~/Rlib
Rscript - <<'RS'
script <- "data-raw/audit-mouse-human-ortholog.R"
cache <- path.expand("~/.cache/DOSE/audit-20261113")
fixture <- data.frame(
    class = c(1,1,1,2,2,2,3,3,4,4,4,5,5,6,6),
    taxon = c(9606,10090,10090,9606,9606,10090,9606,10090,
              9606,10090,10090,9606,10090,9606,10090),
    gene = c("10","20","20","10","11","21","12","22",
             "13","23","bad","14","24","13","25"))
names(fixture) <- c("DB Class Key", "NCBI Taxon ID", "EntrezGene ID")
path <- file.path(cache, "synthetic.rpt")
write.table(fixture, path, sep="\t", quote=FALSE, row.names=FALSE)
out <- system2(file.path(R.home("bin"), "Rscript"), c(script, path), stdout=TRUE)
stopifnot(is.null(attr(out,"status")))
expect <- c("raw_rows\t15", "duplicate_triple_rows\t1", "invalid_entrez_rows\t1",
            "tainted_classes\t1", "classes_1human_1mouse\t5",
            "global_reciprocal_unique_pairs\t2",
            "untainted_1to1_class_unique_pairs\t4",
            "strict_1to1_and_global_reciprocal_pairs\t2",
            "class_1to1_pairs_rejected_by_global_degrees\t2")
stopifnot(all(expect %in% out))
writeLines(out, file.path(cache,"synthetic-counts.tsv"))
x <- read.delim(file.path(cache,"HOM_MouseHumanSequence.rpt"), quote="",
                check.names=FALSE, colClasses="character", na.strings=character())
d <- unique(x[c("DB Class Key","NCBI Taxon ID","EntrezGene ID")])
species <- split(d, d[[2]])
p <- unique(merge(species[["9606"]][c(1,3)], species[["10090"]][c(1,3)],
                  by="DB Class Key")[2:3])
keep_h <- names(which(lengths(split(p[[2]],p[[1]])) == 1L))
keep_m <- names(which(lengths(split(p[[1]],p[[2]])) == 1L))
stopifnot(nrow(p)==24585L, sum(p[[1]] %in% keep_h & p[[2]] %in% keep_m)==17091L)
cat("Synthetic assertions: PASS (9 expected metrics; duplicate, complex, global-conflict, tainted-class checks)\n")
cat("Independent complete-report reciprocal-degree check: PASS (24585 pairs; 17091 reciprocal)\n")
cat("Duplicate triple rows (later occurrences):\n")
print(x[duplicated(x[c("DB Class Key","NCBI Taxon ID","EntrezGene ID")]),1:5],row.names=FALSE)
RS
```

Result: **exit 0**, both PASS messages, and the two duplicates described above.
The synthetic case verifies that ambiguity is detected from complex classes
before local filtering and that a tainted class cannot create a strict mapping.

## Implications and limits for the approved first stage

- Construct global degrees from the full source, never from the submitted query,
  submitted universe, local-1:1 subset, or HDO-annotated subset. Otherwise filtering
  can make an ambiguous gene appear unique.
- Apply one frozen strict mapping to both the explicit mouse query and the explicit
  mouse universe; preserve mouse↔human provenance and count unmapped/ambiguous
  losses separately. Enforce query containment in the supplied mouse universe.
  Intersect with HDO annotation only after global mapping eligibility is fixed;
  report the effective annotation-supported background separately.
- The 17,091 retained pairs are **source-derived eligible mappings**, not measured
  HDO coverage. No HDO annotation snapshot, user gene vector, explicit experimental
  universe, ORA results, enrichment calibration, or disease-transfer accuracy was
  audited here. There is no claim about coverage of all mouse/human genes.
- Homology-class co-membership is not independently validated orthology, sequence
  similarity is not proof of conserved disease biology, and a mouse-driven human
  ORA is not a direct mouse disease association or causal claim.
- A successful complete HTTP transfer plus matching response size/checksum provides
  reproducibility for this local snapshot, not a guarantee of upstream biological
  completeness or correctness. NCBI ID currency and source redistribution terms
  remain unverified.
- No package build/install/check was run: this is an offline standalone audit,
  not a package-runtime modification. The package Makefile was read; its targets
  were not needed for this scoped script execution. No runtime R source, package
  tests, Makefile, or package metadata were changed.
