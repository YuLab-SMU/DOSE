test_that("semdata and doSim support TCSS without S4 slot overwrite crash across HDO, HPO, MPO", {
    hdo_terms <- c("DOID:1612", "DOID:162", "DOID:4")
    for (m in c("Wang", "Resnik", "Rel", "Lin", "Jiang", "TCSS")) {
        mat <- doSim(hdo_terms, hdo_terms, measure = m, ont = "HDO")
        expect_true(is.matrix(mat), info = m)
        expect_equal(dim(mat), c(3L, 3L), info = m)
        expect_false(anyNA(mat), info = m)
        expect_equal(mat, t(mat), tolerance = 1e-12, info = m)
    }

    ## Cross-ontology TCSS and root IC checks (HPO: HP:0000001, MPO: MP:0000001)
    hpo_ic <- DOSE:::computeIC("HPO")
    mpo_ic <- DOSE:::computeIC("MPO")
    hdo_ic <- DOSE:::computeIC("HDO")

    expect_true("DOID:4" %in% names(hdo_ic) && abs(hdo_ic[["DOID:4"]]) < 1e-12)
    expect_true("HP:0000001" %in% names(hpo_ic) && is.finite(hpo_ic[["HP:0000001"]]) && hpo_ic[["HP:0000001"]] < 1e-3)
    expect_true("MP:0000001" %in% names(mpo_ic) && abs(mpo_ic[["MP:0000001"]]) < 1e-12)

    hpo_sample <- c(names(hpo_ic[is.finite(hpo_ic) & hpo_ic > 2])[1:2], "HP:0000001")
    mpo_sample <- c(names(mpo_ic[is.finite(mpo_ic) & mpo_ic > 2])[1:2], "MP:0000001")

    expect_false(anyNA(doSim(hpo_sample, hpo_sample, measure = "TCSS", ont = "HPO")))
    expect_false(anyNA(doSim(mpo_sample, mpo_sample, measure = "TCSS", ont = "MPO")))
})

test_that("computeIC preserves bit-identical IC for directly annotated terms while filling roots and branches", {
    DO2EG <- DOSE:::get_ont2gene("HDO")
    Offsprings <- GOSemSim:::getOffsprings("HDO")
    docount <- lengths(DO2EG)
    doids_old <- names(docount)
    cnt_old <- docount[doids_old] + vapply(
        doids_old,
        function(i) sum(docount[Offsprings[[i]]], na.rm = TRUE),
        numeric(1L)
    )
    ic_old <- -log(cnt_old / sum(docount))

    ic_new <- DOSE:::computeIC("HDO")
    expect_gt(length(ic_new), length(ic_old))
    expect_equal(unname(ic_new[doids_old]), unname(ic_old), tolerance = 0)
})

test_that("gene2DO, clusterSim, mclusterSim, geneSim, and simplot handle unmapped genes and match pairwise reference", {
    ## Vector input to gene2DO no longer crashes with recursive [[ indexing
    d_single <- gene2DO("835", ont = "HDO")
    d_vec <- gene2DO(c("835", "5261"), ont = "HDO")
    expect_true(all(d_single %in% d_vec))
    expect_true(is.na(gene2DO("999999999", ont = "HDO")))

    ## clusterSim strips unmapped genes cleanly instead of contaminating doseSim with NA
    c_clean <- clusterSim(c("835", "5261"), c("307", "308"), ont = "HDO", measure = "Resnik")
    c_mixed <- clusterSim(c("835", "5261", "999999999"), c("307", "308", "888888888"), ont = "HDO", measure = "Resnik")
    expect_true(is.finite(c_clean))
    expect_equal(c_mixed, c_clean, tolerance = 1e-12)
    expect_true(is.na(clusterSim("999999999", c("835", "5261"), ont = "HDO")))

    ## mclusterSim preserves 1x1 matrix when only 1 cluster maps and matches clusterSim
    m_one <- mclusterSim(list(valid = c("835", "5261"), empty = "999999999"), ont = "HDO")
    expect_true(is.matrix(m_one))
    expect_equal(dim(m_one), c(1L, 1L))
    expect_equal(rownames(m_one), "valid")

    cls <- list(a = c("835", "5261", "241"), b = c("578", "582"), c = c("307", "308", "317"))
    for (comb in c("BMA", "avg", "max", "rcmax")) {
        mc <- mclusterSim(cls, ont = "HDO", measure = "Lin", combine = comb)
        expect_equal(mc["a", "b"], clusterSim(cls$a, cls$b, ont = "HDO", measure = "Lin", combine = comb), tolerance = 1e-12)
        expect_equal(mc["a", "c"], clusterSim(cls$a, cls$c, ont = "HDO", measure = "Lin", combine = comb), tolerance = 1e-12)
    }

    ## geneSim batch matrix matches pairwise doseSim + combineScores
    genes <- c("835", "5261", "241", "999999999", "994")
    gs <- geneSim(genes, ont = "HDO", measure = "Wang", combine = "BMA")
    expect_true(is.matrix(gs))
    expect_equal(gs, t(gs), tolerance = 1e-12)
    expect_true(all(is.na(gs["999999999", ])))

    for (g1 in c("835", "5261", "241")) {
        for (g2 in c("835", "5261", "241")) {
            ref <- GOSemSim::combineScores(
                as.matrix(doseSim(gene2DO(g1), gene2DO(g2), measure = "Wang", ont = "HDO")),
                "BMA"
            )
            expect_equal(gs[g1, g2], ref, tolerance = 1e-12)
        }
    }

    ## simplot handles NA cells and unnamed matrices cleanly under ggplot2 4.0
    p1 <- simplot(gs)
    expect_s3_class(p1, "ggplot")
    expect_false("NA" %in% p1$data$label)
    p2 <- simplot(unname(gs[1:3, 1:3]))
    expect_s3_class(p2, "ggplot")
    expect_no_warning(ggplot2::ggplot_build(p1))
    expect_no_warning(ggplot2::ggplot_build(p2))
})
