#!/usr/bin/env Rscript
# Exploration: which ranking rule (if any) surfaces the expected disease in the
# mdx signature? Reproduces docs/mouse-human-ora-ranking-exploration.md.
#
# Requires the artefacts produced by data-raw/eval-mouse-ora-real-data.R:
#   ~/.cache/DOSE/eval-20261115/{mdx-de.rds,eval-dmd-results.rds}
# Run from the package root. N_NULL controls the elimination null replicates
# (the reported numbers used 100).
suppressMessages(devtools::load_all(".", quiet = TRUE))
cache <- path.expand("~/.cache/DOSE/eval-20261115")
n_null <- as.integer(Sys.getenv("N_NULL", "100"))
set.seed(20261115)

DMD <- "DOID:11723"
anno <- DOSE:::get_anno_data("HDO")
gsid2gene <- anno@gsid2gene
gsid2name <- anno@gsid2name
anc <- GOSemSim:::getAncestors("HDO")
name_of <- function(ids) gsid2name$name[match(ids, gsid2name$gsid)]

results <- readRDS(file.path(cache, "eval-dmd-results.rds"))
de <- readRDS(file.path(cache, "mdx-de.rds"))

# ---- 1. score variants on the frozen mapped query --------------------------
hg_stats <- function(query, universe) {
    N <- length(universe); n <- length(query)
    K <- tapply(gsid2gene$gene %in% universe, gsid2gene$gsid, sum)
    k <- tapply(gsid2gene$gene %in% query & gsid2gene$gene %in% universe,
                gsid2gene$gsid, sum)
    K[is.na(K)] <- 0; k[is.na(k)] <- 0
    p <- phyper(k - 1, K, N - K, n, lower.tail = FALSE)
    ratio <- K / N
    var <- n * ratio * (1 - ratio) * (N - n) / (N - 1)
    data.frame(id = names(K), K = as.integer(K), k = as.integer(k),
               p = as.numeric(p),
               z = ifelse(var > 0, (k - n * ratio) / sqrt(var), NA_real_),
               fe = ifelse(K > 0, (k / n) / ratio, NA_real_),
               stringsAsFactors = FALSE)
}

show_rank <- function(tag, s, ord, top_n = 5L) {
    r <- s[ord, , drop = FALSE]
    r <- r[!is.na(r$p) & r$k > 0, , drop = FALSE]
    cat(sprintf("%-30s DMD rank %4d/%4d | top: %s\n", tag,
                match(DMD, r$id), nrow(r),
                paste(head(name_of(r$id), top_n), collapse = "; ")))
}

for (nm in names(results)) {
    o <- results[[nm]]$observed
    U <- o@parameters$effective_universe; q <- o@parameters$effective_gene
    cat(sprintf("\n===== %s | effective query %d / universe %d\n", nm, length(q), length(U)))
    s <- hg_stats(q, U)
    show_rank("raw hypergeometric p", s, order(s$p))
    show_rank("hypergeometric z", s, order(-s$z))
    show_rank("fold enrichment", s, order(-s$fe, s$p))
    small <- s[s$K <= 100, , drop = FALSE]
    show_rank("sets <= 100 genes", small, order(small$p))
    pct <- vapply(seq_len(nrow(s)), function(i) {
        idx <- which(s$K >= s$K[i] / 1.5 & s$K <= s$K[i] * 1.5 & s$k > 0)
        mean(s$p[idx] <= s$p[i])
    }, numeric(1))
    show_rank("size-matched percentile", s, order(pct, s$p))
}

# ---- 2. query definition variants (mdx) ------------------------------------
strict <- local({
    raw <- read.delim(path.expand("~/.cache/DOSE/audit-20261113/HOM_MouseHumanSequence.rpt"),
                      colClasses = "character", check.names = FALSE, quote = "",
                      na.strings = character())
    d <- unique(raw[c("DB Class Key", "NCBI Taxon ID", "EntrezGene ID")])
    names(d) <- c("cls", "tax", "gene")
    h <- d[d$tax == "9606", c("cls", "gene")]; m <- d[d$tax == "10090", c("cls", "gene")]
    names(h)[2] <- "human"; names(m)[2] <- "mouse"
    p <- merge(h, m, by = "cls"); pr <- unique(p[c("human", "mouse")])
    hn <- table(h$cls); mn <- table(m$cls); hd <- table(pr$human); md <- table(pr$mouse)
    ok <- hn[p$cls] == 1 & mn[p$cls] == 1 & hd[p$human] == 1 & md[p$mouse] == 1
    unique(p[ok, c("mouse", "human")])
})
mapped_universe <- results[["mdx"]]$observed@parameters$effective_universe
map_query <- function(mouse_ids) {
    i <- match(mouse_ids, strict$mouse)
    q <- unique(strict$human[i][!is.na(i)])
    intersect(q, mapped_universe)
}

tt <- de$tt
cat("\n===== mdx query variants\n")
cat(sprintf("%-26s %5s %7s %8s %9s\n", "query", "n_eff", "DMD k", "DMD p", "percentile"))
variants <- list(
    "all DEG (FDR<0.05)" = tt$mouse[tt$FDR < 0.05],
    "top 100 |logFC|" = head(tt$mouse[order(-abs(tt$logFC))], 100),
    "top 200 |logFC|" = head(tt$mouse[order(-abs(tt$logFC))], 200),
    "top 500 |logFC|" = head(tt$mouse[order(-abs(tt$logFC))], 500),
    "DEG up" = tt$mouse[tt$FDR < 0.05 & tt$logFC > 0],
    "DEG down" = tt$mouse[tt$FDR < 0.05 & tt$logFC < 0]
)
for (tag in names(variants)) {
    q <- map_query(variants[[tag]])
    s <- hg_stats(q, mapped_universe)
    cat(sprintf("%-26s %5d %7d %8.4f %8.1f%%\n", tag, length(q),
                s$k[s$id == DMD], s$p[s$id == DMD],
                100 * mean(s$p <= s$p[s$id == DMD])))
}

# ---- 3. hierarchy: does the child beat its parent? ------------------------
o <- results[["mdx"]]$observed; tab <- as.data.frame(o)
chain <- unique(c(DMD, anc[[DMD]]))
m <- match(chain, tab$target_id)
cat("\n===== DOID:11723 and ancestors (raw p on mdx query)\n")
print(data.frame(name = name_of(chain), overlap = tab$overlap_gene_count[m],
                 p = signif(tab$pvalue[m], 3), rank = tab$rank[m]), row.names = FALSE)

# ---- 4. conditional (elim-style) testing ---------------------------------
elim_pass <- function(query, universe, alpha = 0.01) {
    gs <- split(gsid2gene$gene[gsid2gene$gene %in% universe],
                gsid2gene$gsid[gsid2gene$gene %in% universe])
    depth <- vapply(names(gs), function(t) length(anc[[t]]), integer(1))
    removed <- character(); p <- setNames(rep(NA_real_, length(gs)), names(gs))
    for (t in names(gs)[order(-depth)]) {
        genes <- setdiff(gs[[t]], removed)
        bg <- setdiff(universe, removed); qq <- setdiff(query, removed)
        K <- length(genes); N <- length(bg); n <- length(qq)
        k <- length(intersect(genes, qq))
        if (K > 0 && n > 0) p[t] <- phyper(k - 1, K, N - K, n, lower.tail = FALSE)
        if (!is.na(p[t]) && p[t] < alpha) removed <- union(removed, intersect(genes, qq))
    }
    p
}

cat("\n===== elim (alpha = 0.01)\n")
for (nm in names(results)) {
    o <- results[[nm]]$observed
    U <- o@parameters$effective_universe; q <- o@parameters$effective_gene
    p_obs <- elim_pass(q, U)
    rank_obs <- sum(p_obs <= p_obs[[DMD]], na.rm = TRUE)
    n_terms <- sum(!is.na(p_obs))
    cat(sprintf("[%s] DMD elim p=%.3g rank=%d/%d (%.2f%%)\n", nm,
                p_obs[[DMD]], rank_obs, n_terms, 100 * rank_obs / n_terms))
    if (n_null > 0) {
        null <- vapply(seq_len(n_null), function(i) {
            p <- elim_pass(sample(U, length(q)), U)
            sum(p <= p[[DMD]], na.rm = TRUE) / sum(!is.na(p))
        }, numeric(1))
        cat(sprintf("  null (n=%d): median %.3f, 5%% %.3f, tail(<=obs) %.1f%%\n",
                    n_null, stats::median(null), stats::quantile(null, 0.05),
                    100 * mean(null <= rank_obs / n_terms)))
        saveRDS(list(p_obs = p_obs, null = null),
                file.path(cache, paste0("elim-", nm, ".rds")))
    }
}
