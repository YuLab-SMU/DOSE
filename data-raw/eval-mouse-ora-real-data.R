#!/usr/bin/env Rscript
# Positive control for the mouse->human HDO ORA path on real published data:
# GEO GSE334131, tibialis anterior muscle from mdx and DMD-null mice vs WT.
#
# Decisions fixed before looking at any enrichment result:
#   - contrasts: mdx vs WT (primary), DMD-null vs WT (replication), one at a time
#   - edgeR QL on the supplied raw counts, TMM normalisation
#   - background = filterByExpr() genes (assay-specific detectable set)
#   - DEG = FDR < 0.05 AND |log2FC| > 1
#   - expected human disease = DOID:11723 Duchenne muscular dystrophy
#   - null = size-matched random human sets from the same effective background,
#     scored by the same enrichit call
# Inputs live outside the repository; see docs/mouse-human-ora-real-data.md.
suppressMessages({
    library(edgeR)
})
devtools::load_all(".", quiet = TRUE)

cache <- path.expand("~/.cache/DOSE/eval-20261115")
fpkm_file <- file.path(cache, "GSE334131_genes_fpkm_expression.xlsx")
homology_file <- path.expand("~/.cache/DOSE/audit-20261113/HOM_MouseHumanSequence.rpt")
stopifnot(file.exists(fpkm_file), file.exists(homology_file))

n_null <- as.integer(Sys.getenv("N_NULL", "500"))
set.seed(20261115)
expected <- c(DOID = "DOID:11723", name = "Duchenne muscular dystrophy")

# ---- counts and identifiers ----------------------------------------------
x <- as.data.frame(readxl::read_excel(fpkm_file))
count_cols <- grep("^count\\.", names(x), value = TRUE)
cnt <- as.matrix(x[, count_cols, drop = FALSE])
storage.mode(cnt) <- "double"
colnames(cnt) <- sub("^count\\.", "", colnames(cnt))
rownames(cnt) <- x$gene_name

keep <- nzchar(rownames(cnt)) & !duplicated(rownames(cnt))
cnt <- cnt[keep, , drop = FALSE]

sym2eg <- suppressMessages(
    AnnotationDbi::select(org.Mm.eg.db::org.Mm.eg.db, keys = rownames(cnt),
                          keytype = "SYMBOL", columns = "ENTREZID")
)
sym2eg <- sym2eg[!is.na(sym2eg$ENTREZID) & !duplicated(sym2eg$SYMBOL), , drop = FALSE]
cnt <- cnt[sym2eg$SYMBOL, , drop = FALSE]
rownames(cnt) <- sym2eg$ENTREZID
cnt <- cnt[!duplicated(rownames(cnt)), , drop = FALSE]

# ---- fixed sample sheet ---------------------------------------------------
strip <- sub("^[A-Za-z]+\\.", "", colnames(cnt))
sample_sheet <- data.frame(
    sample = colnames(cnt),
    rep = as.integer(sub("^[A-Za-z]+", "", strip)),
    genotype = sub("[0-9]+$", "", strip),
    stringsAsFactors = FALSE
)
write.table(sample_sheet, file.path(cache, "GSE334131_counts_samples.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(sample_sheet, row.names = FALSE)

# ---- strict mouse->human map (same policy as the package) -----------------
pairs <- local({
    raw <- read.delim(homology_file, colClasses = "character", check.names = FALSE,
                      quote = "", na.strings = character())
    d <- unique(raw[c("DB Class Key", "NCBI Taxon ID", "EntrezGene ID")])
    names(d) <- c("cls", "tax", "gene")
    h <- d[d$tax == "9606", c("cls", "gene")]
    m <- d[d$tax == "10090", c("cls", "gene")]
    names(h)[2] <- "human"; names(m)[2] <- "mouse"
    p <- merge(h, m, by = "cls")
    pr <- unique(p[c("human", "mouse")])
    hn <- table(h$cls); mn <- table(m$cls); hd <- table(pr$human); md <- table(pr$mouse)
    ok <- hn[p$cls] == 1 & mn[p$cls] == 1 & hd[p$human] == 1 & md[p$mouse] == 1
    unique(p[ok, c("mouse", "human")])
})
anno <- DOSE:::get_anno_data("HDO")
annotated <- unique(as.character(anno@gsid2gene$gene))
effective_universe <- unique(pairs$human[pairs$human %in% annotated])

# ---- one contrast ---------------------------------------------------------
run_contrast <- function(case, control = "WT") {
    sub <- sample_sheet[sample_sheet$genotype %in% c(case, control), , drop = FALSE]
    y <- cnt[, sub$sample, drop = FALSE]
    group <- factor(sub$genotype, levels = c(control, case))

    dge <- DGEList(counts = y, group = group)
    det <- filterByExpr(dge, group = group)
    dge <- dge[det, , keep.lib.sizes = FALSE]
    dge <- calcNormFactors(dge)
    dge <- estimateDisp(dge, model.matrix(~ group))
    fit <- glmQLFit(dge, model.matrix(~ group))
    qlf <- glmQLFTest(fit, coef = 2)
    tt <- topTags(qlf, n = Inf)$table
    tt$mouse_entrez <- rownames(tt)

    universe <- rownames(y)[det]
    deg <- tt$mouse_entrez[tt$FDR < 0.05 & abs(tt$logFC) > 1]

    observed <- interpretDisease(
        deg, organism = "mouse", target = "disease", ontology = "HDO",
        id_type = "ENTREZID", orthology = "one_to_one",
        universe = universe, homology_file = homology_file,
        pvalueCutoff = 1, qvalueCutoff = 1, top = 100000
    )
    res <- as.data.frame(observed)
    hit <- res[res$target_id == expected[["DOID"]], , drop = FALSE]
    rank_hit <- if (nrow(hit)) hit$rank else NA_integer_

    q_eff <- observed@parameters$effective_gene
    null <- vapply(seq_len(n_null), function(i) {
        s <- sample(effective_universe, length(q_eff))
        r <- suppressMessages(enrichit::ora_gson(gene = s, universe = effective_universe,
                                                 gson = anno, pvalueCutoff = 1,
                                                 qvalueCutoff = 1))
        if (is.null(r)) return(NA_real_)
        d <- as.data.frame(r)
        row <- d[d$ID == expected[["DOID"]], , drop = FALSE]
        if (!nrow(row)) return(1)
        row$pvalue[[1]]
    }, numeric(1))

    list(case = case, n_detected = sum(det), n_deg = length(deg),
         observed = observed, hit = hit, rank = rank_hit, null = null,
         n_eff_query = length(q_eff), summary = observed@parameters$mapping_summary)
}

results <- lapply(c("MDX", "Null"), run_contrast)
names(results) <- c("mdx", "Null")
saveRDS(results, file.path(cache, "eval-dmd-results.rds"))

# ---- report ---------------------------------------------------------------
cat("\nHDO annotated genes:", length(annotated),
    "| effective universe:", length(effective_universe), "\n")
for (r in results) {
    cat(sprintf("\n[%s vs WT] detected=%d DEG=%d effective query=%d\n",
                r$case, r$n_detected, r$n_deg, r$n_eff_query))
    print(r$summary, row.names = FALSE)
    if (nrow(r$hit)) {
        cat(sprintf("EXPECTED %s (%s): rank %d/%d, p=%.3g, p.adjust=%.3g, FE=%.2f, overlap=%d\n",
                    expected[["name"]], expected[["DOID"]], r$rank,
                    nrow(as.data.frame(r$observed)), r$hit$pvalue,
                    r$hit$p.adjust, r$hit$score, r$hit$overlap_gene_count))
        genes <- evidence(r$observed, target_id = expected[["DOID"]], type = "gene")
        cat("  overlap genes (human Entrez):",
            paste(utils::head(genes$feature_id, 12), collapse = ", "), "\n")
    } else {
        cat("EXPECTED disease not returned\n")
    }
    cat("top 5 diseases:\n")
    print(head(as.data.frame(r$observed)[, c("target_id", "target_name", "pvalue",
                                             "p.adjust", "overlap_gene_count")], 5),
          row.names = FALSE)
    obs_p <- if (nrow(r$hit)) r$hit$pvalue else 1
    nn <- r$null[is.finite(r$null)]
    cat(sprintf("null (n=%d): random sets reach p<=observed in %.1f%%; median null p=%.3g\n",
                length(nn), 100 * mean(nn <= obs_p), stats::median(nn)))
}
