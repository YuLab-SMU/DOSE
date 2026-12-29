##' measuring similarities between two DO term vectors.
##'
##' provide two term vectors, this function will calculate their similarities.
##' @title doseSim
##' @rdname doseSim
##' @param DOID1 DO term, MPO term or HPO term vector
##' @param DOID2 DO term, MPO term or HPO term vector
##' @param ont one of "HDO", "HPO" and "MPO"
##' @param measure one of "Wang", "Resnik", "Rel", "Jiang", "Lin", and "TCSS".
##' @return score matrix
##' @importFrom GOSemSim termSim
##' @export
##' @author Guangchuang Yu \url{https://yulab-smu.top}
doseSim <- function(DOID1,
                  DOID2,
                  measure="Wang",
                  ont = "HDO") {
    ont <- match.arg(ont, c("DO", "HDO", "MPO", "HPO"))                

    if (ont == "DO") ont <- 'HDO'
    measure <- match.arg(measure, c("Wang", "Resnik", "Rel", "Jiang", "Lin", "TCSS"))

    m <- length(DOID1)
    n <- length(DOID2)
    if (m == 0L || n == 0L) {
        return(matrix(numeric(0), nrow = m, ncol = n,
                      dimnames = list(DOID1, DOID2)))
    }

    valid1 <- !is.na(DOID1) & nzchar(as.character(DOID1))
    valid2 <- !is.na(DOID2) & nzchar(as.character(DOID2))
    if (!any(valid1) || !any(valid2)) {
        if (m == 1L && n == 1L) return(NA_real_)
        return(matrix(NA_real_, nrow = m, ncol = n,
                      dimnames = list(DOID1, DOID2)))
    }

    processTCSS <- identical(measure, "TCSS")
    sdata <- semdata2(processTCSS = processTCSS, ont = ont)

    if (all(valid1) && all(valid2)) {
        scores <- GOSemSim::termSim(
            as.character(DOID1),
            as.character(DOID2),
            sdata,
            measure
        )
    } else {
        scores <- matrix(NA_real_, nrow = m, ncol = n,
                         dimnames = list(DOID1, DOID2))
        scores[valid1, valid2] <- GOSemSim::termSim(
            as.character(DOID1[valid1]),
            as.character(DOID2[valid2]),
            sdata,
            measure
        )
    }

    if (is.matrix(scores) && nrow(scores) == 1L && ncol(scores) == 1L) {
        scores <- as.numeric(scores)
    }

    return(scores)
}

##' @rdname doseSim
##' @export
doSim <- doseSim
