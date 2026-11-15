#!/usr/bin/env Rscript
# Stage 1 audit: can human disease phenotype profiles (HPOA) and mouse model
# phenotype profiles (MGI genotype->MP) be brought into contact at all, and how
# much of each side survives an MP-HP mapping?
#
# Reads only local frozen files; records checksums and source versions.
# No scoring, no model ranking. Produces counts only.
#
# Expected inputs (see docs/cross-species-stage1-coverage.md):
#   phenotype.hpoa                        HPO disease annotations
#   MGI_PhenoGenoMP.rpt                   MGI genotype -> MP annotations
#   mp_hp_mgi_all.sssom.tsv               MGI MP-HP mappings

suppressWarnings(suppressMessages({
    files <- c(hpoa = "phenotype.hpoa",
               mgi  = "MGI_PhenoGenoMP.rpt",
               map  = "mp_hp_mgi_all.sssom.tsv")
    stopifnot(all(file.exists(files)))
}))

md5 <- function(f) unname(tools::md5sum(f))
cat("## inputs\n")
for (k in names(files)) cat(sprintf("%-6s %-34s %10.1f MB  md5=%s\n",
    k, files[[k]], file.size(files[[k]]) / 1e6, md5(files[[k]])))

## ---- HPOA ---------------------------------------------------------------
hpoa_lines <- readLines(files[["hpoa"]], warn = FALSE)
meta <- grep("^#(version|hpo-version|description)", hpoa_lines, value = TRUE)
cat("\n## HPOA header\n"); cat(head(meta, 4), sep = "\n")

hpoa <- read.delim(text = hpoa_lines[!grepl("^#", hpoa_lines)],
                   sep = "\t", quote = "", stringsAsFactors = FALSE)
hpoa$qualifier[is.na(hpoa$qualifier)] <- ""
pos <- hpoa[hpoa$qualifier != "NOT", , drop = FALSE]

dis_hp <- lapply(split(pos$hpo_id, pos$database_id), unique)
n_terms <- vapply(dis_hp, length, integer(1))
cat("\n## disease profiles (HPOA, NOT excluded)\n")
cat(sprintf("rows=%d  NOT rows=%d (%.1f%%)  diseases=%d  unique HPO=%d\n",
            nrow(hpoa), sum(hpoa$qualifier == "NOT"),
            100 * mean(hpoa$qualifier == "NOT"), length(dis_hp),
            length(unique(pos$hpo_id))))
cat(sprintf("terms per disease: median %.0f  IQR %.0f-%.0f  min %d  max %d\n",
            median(n_terms), quantile(n_terms, .25), quantile(n_terms, .75),
            min(n_terms), max(n_terms)))

## ---- MGI genotype -> MP -------------------------------------------------
mgi <- read.delim(files[["mgi"]], header = FALSE, sep = "\t", quote = "",
                  stringsAsFactors = FALSE, col.names = c(
    "genotype", "allele_symbol", "background", "mp_id", "pmid",
    "mgi_allele_id", "mgi_genotype_id"))
mod_mp <- lapply(split(mgi$mp_id, mgi$mgi_genotype_id), unique)
n_mp <- vapply(mod_mp, length, integer(1))
cat("\n## mouse model profiles (MGI genotype -> MP)\n")
cat(sprintf("rows=%d  genotypes=%d  unique MP=%d\n",
            nrow(mgi), length(mod_mp), length(unique(mgi$mp_id))))
cat(sprintf("MP per genotype: median %.0f  IQR %.0f-%.0f  min %d  max %d\n",
            median(n_mp), quantile(n_mp, .25), quantile(n_mp, .75),
            min(n_mp), max(n_mp)))

## ---- MP-HP mapping ------------------------------------------------------
mp_lines <- readLines(files[["map"]], warn = FALSE)
mp <- read.delim(text = mp_lines[!grepl("^#", mp_lines)], sep = "\t",
                 quote = "", stringsAsFactors = FALSE)
mp <- mp[nzchar(mp$subject_id) & nzchar(mp$object_id), ]
cat("\n## MP-HP mappings (MGI)\n")
cat(sprintf("mappings=%d  unique MP=%d  unique HP=%d\n", nrow(mp),
            length(unique(mp$subject_id)), length(unique(mp$object_id))))
print(table(mp$predicate_id))
hp_per_mp <- table(mp$subject_id); mp_per_hp <- table(mp$object_id)
cat(sprintf("MP with >1 HP: %d/%d (%.1f%%)   HP with >1 MP: %d/%d (%.1f%%)\n",
            sum(hp_per_mp > 1), length(hp_per_mp), 100 * mean(hp_per_mp > 1),
            sum(mp_per_hp > 1), length(mp_per_hp), 100 * mean(mp_per_hp > 1)))

## ---- cross coverage -----------------------------------------------------
cover <- function(predicates) {
    sub <- mp[mp$predicate_id %in% predicates, ]
    list(hp_mapped = unique(sub$object_id), mp_mapped = unique(sub$subject_id))
}
strata <- list(
    "exact only"        = cover("skos:exactMatch"),
    "exact+broad"       = cover(c("skos:exactMatch", "skos:broadMatch")),
    "all predicates"    = cover(unique(mp$predicate_id))
)

cat("\n## coverage by accepted predicate set\n")
cat(sprintf("%-18s %10s %10s %10s %10s\n", "predicates",
            "HP cov", "MP cov", "dis med", "mod med"))
for (nm in names(strata)) {
    hp_cov <- mean(unique(pos$hpo_id) %in% strata[[nm]]$hp_mapped)
    mp_cov <- mean(unique(mgi$mp_id) %in% strata[[nm]]$mp_mapped)
    # per-disease fraction of its own terms that map
    dis_frac <- vapply(dis_hp, function(t) mean(t %in% strata[[nm]]$hp_mapped), numeric(1))
    mod_frac <- vapply(mod_mp, function(t) mean(t %in% strata[[nm]]$mp_mapped), numeric(1))
    cat(sprintf("%-18s %9.1f%% %9.1f%% %9.2f %9.2f\n", nm,
                100 * hp_cov, 100 * mp_cov,
                median(dis_frac), median(mod_frac)))
}

## ---- computability at thresholds ---------------------------------------
cat("\n## diseases with >= k mappable unique HPO terms (all predicates)\n")
allmap <- strata[["all predicates"]]
mapped_terms <- lapply(dis_hp, function(t) intersect(t, allmap$hp_mapped))
k_terms <- vapply(mapped_terms, length, integer(1))
for (k in c(1, 3, 5, 10, 20)) {
    cat(sprintf("k>=%-3d %6d / %d diseases (%.1f%%)\n", k,
                sum(k_terms >= k), length(k_terms), 100 * mean(k_terms >= k)))
}
cat("\n## genotypes with >= k mappable unique MP terms (all predicates)\n")
mod_terms <- lapply(mod_mp, function(t) intersect(t, allmap$mp_mapped))
m_terms <- vapply(mod_terms, length, integer(1))
for (k in c(1, 3, 5, 10, 20)) {
    cat(sprintf("k>=%-3d %6d / %d genotypes (%.1f%%)\n", k,
                sum(m_terms >= k), length(m_terms), 100 * mean(m_terms >= k)))
}

## ---- source reference ---------------------------------------------------
cat("\n## provenance\n")
cat(sprintf("HPOA: %s\nMGI: %s\nMAP: %s\n",
            paste(grep("^#(version|hpo-version)", hpoa_lines, value = TRUE), collapse = " | "),
            "informatics.jax.org/downloads/reports/MGI_PhenoGenoMP.rpt",
            "mapping-commons/mh_mapping_initiative mappings/mp_hp_mgi_all.sssom.tsv"))
