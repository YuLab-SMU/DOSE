##' measuring similarities bewteen two gene vectors.
##'
##' provide two entrez gene vectors, this function will calculate their similarity.
##' @title geneSim
##' @param geneID1 entrez gene vector
##' @param geneID2 entrez gene vector
##' @param organism species of the Entrez gene IDs. If omitted, it is inferred
##' from `ont`.
##' @param ont one of "HDO" and "MPO"
##' @param measure one of "Wang", "Resnik", "Rel", "Jiang", and "Lin".
##' @param combine One of "max", "avg", "rcmax", "BMA" methods, for combining semantic similarity scores of multiple DO terms associated with gene/protein.
##' @return score matrix
##' @importFrom GOSemSim combineScores
##' @export
##' @examples
##' g <- c("835", "5261","241", "994")
##' geneSim(g)
##' @author Guangchuang Yu \url{https://yulab-smu.top}
geneSim <- function(geneID1,
                    geneID2=NULL,
                    ont = "HDO",
                    organism = NULL,
                    measure="Wang",
                    combine="BMA") {

    info <- .resolve_ontology_organism(ont, organism)
    ont <- info$ontology
    .validate_entrez_ids(geneID1, "geneID1")
    if (!is.null(geneID2)) .validate_entrez_ids(geneID2, "geneID2")

    g1_chr <- as.character(geneID1)
    symmetric <- is.null(geneID2) ||
        (length(g1_chr) == length(geneID2) &&
         identical(g1_chr, as.character(geneID2)))

    DOID1 <- genes2DO(g1_chr, ont = ont)
    if (is.null(geneID2)) {
        geneID2 <- geneID1
    }
    g2_chr <- as.character(geneID2)
    DOID2 <- if (symmetric) DOID1 else genes2DO(g2_chr, ont = ont)

    m <- length(geneID1)
    n <- length(geneID2)
    scores <- matrix(NA_real_, nrow = m, ncol = n)
    rownames(scores) <- geneID1
    colnames(scores) <- geneID2

    valid1 <- which(lengths(DOID1) > 0L)
    valid2 <- if (symmetric) valid1 else which(lengths(DOID2) > 0L)

    if (length(valid1) > 0L && length(valid2) > 0L) {
        u1 <- unique(unlist(DOID1[valid1], use.names = FALSE))
        u2 <- if (symmetric) u1 else unique(unlist(DOID2[valid2], use.names = FALSE))
        tmat <- doseSim(u1, u2, measure = measure, ont = ont)
        if (!is.matrix(tmat)) {
            tmat <- matrix(tmat, nrow = length(u1), ncol = length(u2),
                           dimnames = list(u1, u2))
        }
        idx1 <- lapply(DOID1, match, table = u1)
        idx2 <- if (symmetric) idx1 else lapply(DOID2, match, table = u2)

        for (ii in seq_along(valid1)) {
            i <- valid1[ii]
            r_idx <- idx1[[i]]
            j_pool <- if (symmetric) valid1[seq_len(ii)] else valid2
            for (j in j_pool) {
                val <- combineScores(tmat[r_idx, idx2[[j]], drop = FALSE], combine)
                scores[i, j] <- val
                if (symmetric && j != i) {
                    scores[j, i] <- val
                }
            }
        }
    }

    if (nrow(scores) == 1L && ncol(scores) == 1L) {
        scores <- as.numeric(scores)
    }
    return(scores)
}
