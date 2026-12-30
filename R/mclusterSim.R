##' Pairwise semantic similarity for a list of gene clusters
##'
##'
##' @title mclusterSim
##' @param clusters A list of gene clusters
##' @param organism species of the Entrez gene IDs. If omitted, it is inferred
##' from `ont`.
##' @param ont one of "HDO", "HPO" and "MPO"
##' @param measure one of "Wang", "Resnik", "Rel", "Jiang", and "Lin".
##' @param combine One of "max", "avg", "rcmax", "BMA" methods, for combining semantic similarity scores of multiple DO terms associated with gene/protein.
##' @return similarity matrix
##' @importFrom GOSemSim combineScores
##' @export
##' @author Guangchuang Yu 
##' @examples
##' \dontrun{
##'	cluster1 <- c("835", "5261","241")
##'	cluster2 <- c("578","582")
##'	cluster3 <- c("307", "308", "317")
##'	clusters <- list(a=cluster1, b=cluster2, c=cluster3)
##'	mclusterSim(clusters, measure="Wang")
##' }
mclusterSim <- function(clusters, 
                        ont = "HDO",
                        organism = NULL,
                        measure="Wang", 
                        combine="BMA") {
    info <- .resolve_ontology_organism(ont, organism)
    ont <- info$ontology
    organism <- info$organism
    invisible(lapply(seq_along(clusters), function(i) {
        .validate_entrez_ids(clusters[[i]], sprintf("clusters[[%d]]", i))
    }))

    n <- length(clusters)
    scores <- matrix(NA_real_, nrow = n, ncol = n)
    rownames(scores) <- names(clusters)
    colnames(scores) <- names(clusters)
    if (n == 0L) {
        return(scores)
    }

    cluster_dos <- lapply(clusters, function(cl) {
        d <- gene2DO(cl, organism = organism, ont = ont)
        d[!is.na(d)]
    })

    valid <- which(lengths(cluster_dos) > 0L)
    if (length(valid) > 0L) {
        u_do <- unique(unlist(cluster_dos[valid], use.names = FALSE))
        tmat <- doseSim(u_do, u_do, measure = measure, ont = ont)
        if (!is.matrix(tmat)) {
            tmat <- matrix(tmat, nrow = length(u_do), ncol = length(u_do),
                           dimnames = list(u_do, u_do))
        }
        idx_list <- lapply(cluster_dos, match, table = u_do)

        for (ii in seq_along(valid)) {
            i <- valid[ii]
            r_idx <- idx_list[[i]]
            for (jj in seq_len(ii)) {
                j <- valid[jj]
                val <- combineScores(tmat[r_idx, idx_list[[j]], drop = FALSE], combine)
                scores[i, j] <- val
                if (i != j) {
                    scores[j, i] <- val
                }
            }
        }
    }

    removeRowNA <- rowSums(!is.na(scores)) > 0L
    removeColNA <- colSums(!is.na(scores)) > 0L
    return(scores[removeRowNA, removeColNA, drop = FALSE])
}
