#!/usr/bin/env Rscript
# Local-file audit only: no network, package dependencies, or package runtime code.
# Usage: export R_LIBS_USER=~/Rlib; Rscript data-raw/audit-mouse-human-ortholog.R FILE
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !file.exists(args[1L]))
    stop("Supply one existing local HOM_MouseHumanSequence.rpt file")
x <- read.delim(args[1L], header = TRUE, sep = "\t", quote = "",
                comment.char = "", colClasses = "character", check.names = FALSE,
                na.strings = character(), fill = FALSE)
required <- c("DB Class Key", "NCBI Taxon ID", "EntrezGene ID")
if (anyDuplicated(names(x)) || !all(required %in% names(x)))
    stop("Unexpected MGI schema: require unique column names and ",
         paste(required, collapse = ", "))
if (!nrow(x)) stop("Report contains no data rows")
cat("schema\n")
write.table(data.frame(column = seq_along(x), name = names(x)), stdout(),
            sep = "\t", quote = FALSE, row.names = FALSE)
n <- nrow(x)
x <- x[required]
names(x) <- c("class", "taxon", "gene")
positive_id <- function(z) !is.na(z) & grepl("^[1-9][0-9]*$", z)
valid_class <- positive_id(x$class)
valid_taxon <- positive_id(x$taxon)
valid_gene <- positive_id(x$gene)
target <- x$taxon %in% c("9606", "10090")
metric <- function(name, value) cat(name, value, sep = "\t", fill = TRUE)
cat("\nmetrics\nmetric\tcount\n")
metric("raw_rows", n)
metric("invalid_class_rows", sum(!valid_class))
metric("invalid_taxon_rows", sum(!valid_taxon))
metric("invalid_entrez_rows", sum(!valid_gene))
metric("blank_entrez_rows", sum(x$gene == ""))
metric("nonblank_invalid_entrez_rows", sum(x$gene != "" & !valid_gene))
metric("non_target_taxon_rows", sum(valid_taxon & !target))
metric("target_invalid_entrez_rows", sum(target & !valid_gene))
metric("distinct_class_taxon_entrez_triples", nrow(unique(x)))
metric("duplicate_triple_rows", n - nrow(unique(x)))
# Exclude a whole tainted class from strict candidates, not just its bad row.
tainted <- unique(x$class[valid_class & (!valid_gene | !valid_taxon)])
d <- unique(x[valid_class & valid_taxon & valid_gene & target, ])
classes <- sort(unique(x$class[valid_class]))
h <- table(factor(d$class[d$taxon == "9606"], levels = classes))
m <- table(factor(d$class[d$taxon == "10090"], levels = classes))
card <- data.frame(class = classes, human = as.integer(h), mouse = as.integer(m))
metric("valid_target_triples", nrow(d))
metric("human_raw_rows", sum(x$taxon == "9606"))
metric("mouse_raw_rows", sum(x$taxon == "10090"))
metric("human_valid_triples", sum(d$taxon == "9606"))
metric("mouse_valid_triples", sum(d$taxon == "10090"))
metric("classes_total", nrow(card))
metric("tainted_classes", length(tainted))
metric("human_unique_entrez", length(unique(d$gene[d$taxon == "9606"])))
metric("mouse_unique_entrez", length(unique(d$gene[d$taxon == "10090"])))
metric("classes_both_species", sum(h > 0 & m > 0))
metric("classes_human_only", sum(h > 0 & m == 0))
metric("classes_mouse_only", sum(m > 0 & h == 0))
metric("classes_neither_valid_target", sum(m == 0 & h == 0))
metric("classes_1human_1mouse", sum(h == 1 & m == 1))
metric("classes_1human_manymouse", sum(h == 1 & m > 1))
metric("classes_manyhuman_1mouse", sum(h > 1 & m == 1))
metric("classes_manyhuman_manymouse", sum(h > 1 & m > 1))
# All cross-species co-memberships define global degrees BEFORE 1:1 filtering.
human <- d[d$taxon == "9606", c("class", "gene")]
mouse <- d[d$taxon == "10090", c("class", "gene")]
names(human)[2L] <- "human"
names(mouse)[2L] <- "mouse"
edges_by_class <- merge(human, mouse, by = "class", sort = FALSE)
edges <- unique(edges_by_class[c("human", "mouse")])
hdegree <- table(edges$human)
mdegree <- table(edges$mouse)
reciprocal <- function(z) as.integer(hdegree[z$human]) == 1L &
    as.integer(mdegree[z$mouse]) == 1L
recip <- edges[reciprocal(edges), , drop = FALSE]
one_classes <- card$class[h == 1 & m == 1 & !card$class %in% tainted]
candidates <- unique(edges_by_class[edges_by_class$class %in% one_classes,
                                    c("human", "mouse")])
strict <- candidates[reciprocal(candidates), , drop = FALSE]
metric("cross_species_edges_before_pair_dedup", nrow(edges_by_class))
metric("cross_species_unique_pairs", nrow(edges))
metric("human_genes_with_multiple_mouse_partners", sum(hdegree > 1L))
metric("mouse_genes_with_multiple_human_partners", sum(mdegree > 1L))
metric("human_genes_in_multiple_classes", sum(table(human$human) > 1L))
metric("mouse_genes_in_multiple_classes", sum(table(mouse$mouse) > 1L))
metric("global_reciprocal_unique_pairs", nrow(recip))
metric("untainted_1to1_class_unique_pairs", nrow(candidates))
metric("strict_1to1_and_global_reciprocal_pairs", nrow(strict))
metric("class_1to1_pairs_rejected_by_global_degrees", nrow(candidates) - nrow(strict))
stopifnot(!anyDuplicated(strict$human), !anyDuplicated(strict$mouse),
          nrow(edges_by_class) == sum(as.double(h) * as.double(m)),
          sum(h) + sum(m) == nrow(d))
cat("\nexact_cardinality_distribution\nhuman\tmouse\tclasses\n")
distribution <- aggregate(rep.int(1L, nrow(card)), card[c("human", "mouse")], sum)
names(distribution)[3L] <- "classes"
write.table(distribution[order(distribution$human, distribution$mouse), ],
            stdout(), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
cat("\ninvalid_id_values\nfield\tvalue\trows\n")
for (field in names(x)) {
    bad <- x[[field]][!positive_id(x[[field]])]
    if (length(bad)) {
        counts <- table(ifelse(bad == "", "<blank>", bad))
        write.table(data.frame(field = field, value = names(counts),
                               rows = as.integer(counts)), stdout(), sep = "\t",
                    quote = FALSE, row.names = FALSE, col.names = FALSE)
    }
}
cat("\nNOTE: IDs checked for syntax only, not current NCBI validity.\n",
    "NOTE: Homology-class co-membership is not independently validated orthology.\n",
    "NOTE: Pair counts are not HDO coverage or enrichment results.\n", sep = "")
