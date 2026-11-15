mouse_ora_fixture <- function(name = "synthetic") {
    testthat::test_path(
        "fixtures", "mouse-ora",
        paste0("HOM_MouseHumanSequence.", name, ".rpt")
    )
}

mouse_ora_gson <- function() {
    sets <- list(
        "DOID:900001" = c("1", "2", "3"),
        "DOID:900002" = c("2", "4", "5", "6"),
        "DOID:900003" = as.character(7:20)
    )
    links <- utils::stack(sets)
    gson::gson(
        gsid2gene = data.frame(
            gsid = as.character(links$ind), gene = links$values,
            stringsAsFactors = FALSE
        ),
        gsid2name = data.frame(
            gsid = names(sets), name = c("Disease A", "Disease B", "Disease C"),
            stringsAsFactors = FALSE
        ),
        species = "Homo sapiens", gsname = "HDO", keytype = "ENTREZID",
        version = "synthetic-mouse-ora", accessed_date = "2026-11-13"
    )
}

mouse_ora_call <- function(gene, universe = as.character(1001:1020), ...) {
    args <- utils::modifyList(list(
        x = gene, organism = "mouse", input = "gene", target = "disease",
        ontology = "auto", orthology = "one_to_one", explain = "none",
        homology_file = mouse_ora_fixture(), universe = universe,
        minGSSize = 1, maxGSSize = 500, pvalueCutoff = 1, qvalueCutoff = 1
    ), list(...), keep.null = TRUE)
    do.call(interpretDisease, args)
}

mouse_ora_expect_audit <- function(x) {
    audit <- x@parameters$mapping_audit
    expect_s3_class(audit, "data.frame")
    expect_true(all(c(
        "mouse_gene_id", "human_gene_id", "homology_class_id", "status",
        "in_query", "in_universe"
    ) %in% names(audit)))
    expect_type(audit$mouse_gene_id, "character")
    expect_type(audit$human_gene_id, "character")
    expect_type(audit$homology_class_id, "character")
    expect_type(audit$in_query, "logical")
    expect_type(audit$in_universe, "logical")
    expect_true(all(audit$status %in% c("one_to_one", "ambiguous", "unmapped")))
    expect_equal(anyDuplicated(audit), 0L)
    audit
}

mouse_ora_expect_summary <- function(x, scope, counts) {
    summary <- x@parameters$mapping_summary
    expect_s3_class(summary, "data.frame")
    fields <- c("input_count", "mapped_count", "ambiguous_count",
                "unmapped_count", "annotated_count", "effective_count")
    expect_true(all(c("scope", fields) %in% names(summary)))
    expect_setequal(summary$scope, c("query", "universe"))
    row <- summary[summary$scope == scope, , drop = FALSE]
    expect_equal(nrow(row), 1L)
    expect_equal(as.numeric(unlist(row[fields], use.names = FALSE)), counts)
}

test_that("mouse ORA equals hand mapped human ORA using the real enrichment engine", {
    annotation <- mouse_ora_gson()
    local_mocked_bindings(
        get_anno_data = function(ontology) {
            expect_identical(ontology, "HDO")
            annotation
        },
        .package = "DOSE"
    )
    # Expected qvalue diagnostics from tiny synthetic gene sets are not failures.
    direct <- as.data.frame(enrichDisease(
        gene = c("1", "2"), universe = as.character(1:20),
        organism = "human", ontology = "HDO", minGSSize = 1,
        pvalueCutoff = 1, qvalueCutoff = 1
    ))
    expect_gt(nrow(direct), 0L)
    for (ontology in c("auto", "HDO")) {
        x <- mouse_ora_call(c("1001", "1002"), ontology = ontology)
        actual <- as.data.frame(x)
        expect_s4_class(x, "doseInterpretResult")
        expect_true(methods::validObject(x))
        expect_setequal(actual$target_id, direct$ID)
        idx <- match(actual$target_id, direct$ID)
        expect_equal(actual$pvalue, direct$pvalue[idx])
        expect_equal(actual$p.adjust, direct$p.adjust[idx])
        # Hand calculation: N=20, n=2; A has K=3,k=2; B has K=4,k=1.
        expected_p <- c(`DOID:900001` = 3 / 190, `DOID:900002` = 70 / 190)
        expect_equal(actual$pvalue, unname(expected_p[actual$target_id]))
        expect_equal(actual$p.adjust, unname(stats::p.adjust(expected_p, "BH")[actual$target_id]))
        expect_equal(actual$query_gene_count, rep(2L, nrow(actual)))
        expect_equal(actual$universe_gene_count, rep(20L, nrow(actual)))
        expect_equal(actual$overlap_gene_count, c(2L, 1L)[match(actual$target_id, names(expected_p))])
        expect_true(all(actual$target_type == "disease"))
        expect_true(all(x@query$organism == "mouse"))
        expect_identical(x@parameters$analysis_organism, "human")
        expect_identical(x@parameters$analysis_status, "ok")
        expect_setequal(x@parameters$mapped_gene, c("1", "2"))
        expect_setequal(x@parameters$mapped_universe, as.character(1:20))
        expect_setequal(x@parameters$effective_gene, c("1", "2"))
        expect_setequal(x@parameters$effective_universe, as.character(1:20))
        audit <- mouse_ora_expect_audit(x)
        safe <- audit[audit$mouse_gene_id == "1001", , drop = FALSE]
        expect_equal(nrow(safe), 1L) # duplicate report rows are not paralogs
        expect_identical(safe$human_gene_id, "1")
        expect_identical(safe$homology_class_id, "900001")
        expect_identical(safe$status, "one_to_one")
        mouse_ora_expect_summary(x, "query", c(2, 2, 0, 0, 2, 2))
        mouse_ora_expect_summary(x, "universe", c(20, 20, 0, 0, 20, 20))
    }
})

mouse_ora_force_background <- function(code) {
    old <- options(enrichment_force_universe = TRUE)
    on.exit(options(old), add = TRUE)
    force(code)
}

test_that("mouse ORA audit deduplicates inputs and separates mapping from annotation", mouse_ora_force_background({
    annotation <- mouse_ora_gson()
    local_mocked_bindings(get_anno_data = function(ontology) annotation, .package = "DOSE")
    universe <- c(as.character(1001:1021), "2001", "9999", "1001")
    query <- c("1001", "1002", "1021", "2001", "9999", "1001")
    x <- mouse_ora_call(query, universe)
    expect_setequal(x@parameters$mapped_gene, c("1", "2", "21"))
    expect_setequal(x@parameters$mapped_universe, as.character(1:21))
    expect_setequal(x@parameters$effective_gene, c("1", "2"))
    expect_setequal(x@parameters$effective_universe, as.character(1:20))
    mouse_ora_expect_summary(x, "query", c(5, 3, 1, 1, 2, 2))
    mouse_ora_expect_summary(x, "universe", c(23, 21, 1, 1, 20, 20))
    audit <- mouse_ora_expect_audit(x)
    for (id in unique(query)) {
        rows <- audit[audit$mouse_gene_id == id, , drop = FALSE]
        expect_gt(nrow(rows), 0L)
        expect_true(all(rows$in_query & rows$in_universe))
    }
    expect_identical(x@parameters$duplicate_count, c(query = 1L, universe = 1L))
    expect_equal(summary(x)$mapping_summary, x@parameters$mapping_summary)
    expect_true(all(!audit$in_query[audit$mouse_gene_id == "1003"]))
    expect_true(all(audit$in_universe[audit$mouse_gene_id == "1003"]))
    ambiguous <- audit[audit$mouse_gene_id == "2001", , drop = FALSE]
    expect_setequal(ambiguous$human_gene_id, c("31", "32"))
    expect_true(all(ambiguous$status == "ambiguous"))
    expect_true(all(audit$status[audit$mouse_gene_id == "9999"] == "unmapped"))
    direct <- as.data.frame(enrichDisease(
        c("1", "2"), organism = "human", ontology = "HDO",
        universe = as.character(1:20), minGSSize = 1,
        pvalueCutoff = 1, qvalueCutoff = 1
    ))
    actual <- as.data.frame(x)
    expect_setequal(actual$target_id, direct$ID)
    idx <- match(actual$target_id, direct$ID)
    expect_equal(actual$pvalue, direct$pvalue[idx])
    expect_equal(actual$p.adjust, direct$p.adjust[idx])
}))

test_that("reciprocal uniqueness is checked globally, never on query or universe only", {
    annotation <- mouse_ora_gson()
    local_mocked_bindings(get_anno_data = function(ontology) annotation, .package = "DOSE")
    # mouse11 is absent from BOTH input scopes, but invalidates mouse10 -> human1.
    x <- mouse_ora_call("10", "10", homology_file = mouse_ora_fixture("global-collision"))
    expect_identical(x@parameters$analysis_status, "no_mapping")
    expect_length(x@parameters$mapped_gene, 0L)
    expect_length(x@parameters$mapped_universe, 0L)
    expect_equal(nrow(as.data.frame(x)), 0L)
    audit <- mouse_ora_expect_audit(x)
    rows <- audit[audit$mouse_gene_id == "10", , drop = FALSE]
    expect_gt(nrow(rows), 0L)
    expect_true(all(rows$status == "ambiguous"))
    expect_true(all(rows$human_gene_id == "1"))
    mouse_ora_expect_summary(x, "query", c(1, 0, 1, 0, 0, 0))
    mouse_ora_expect_summary(x, "universe", c(1, 0, 1, 0, 0, 0))

    # Also reject the converse: one mouse has distinct humans in separate classes.
    y <- mouse_ora_call(c("3001", "4001"), c("3001", "4001"))
    expect_identical(y@parameters$analysis_status, "no_mapping")
    audit <- mouse_ora_expect_audit(y)
    for (id in c("3001", "4001")) {
        expect_true(all(audit$status[audit$mouse_gene_id == id] == "ambiguous"))
    }
    expect_setequal(audit$human_gene_id[audit$mouse_gene_id == "4001"], c("51", "52"))
})

test_that("empty mouse results retain all nonmapped inputs and precise analysis status", {
    annotation <- mouse_ora_gson()
    local_mocked_bindings(get_anno_data = function(ontology) annotation, .package = "DOSE")
    cases <- list(
        list(query = c("2001", "9999", "5001", "5002"), status = "no_mapping"),
        list(query = "1021", status = "no_annotation"),
        list(query = "1001", status = "no_enriched_disease")
    )
    for (case in cases) {
        x <- mouse_ora_call(
            case$query, unique(c(as.character(1001:1021), case$query)),
            pvalueCutoff = if (case$status == "no_enriched_disease") 0 else 1
        )
        expect_equal(nrow(as.data.frame(x)), 0L)
        expect_identical(x@parameters$analysis_status, case$status)
        expect_true(methods::validObject(x))
        audit <- mouse_ora_expect_audit(x)
        expect_true(all(case$query %in% audit$mouse_gene_id))
        expect_true(all(audit$in_query[audit$mouse_gene_id %in% case$query]))
        expect_true(all(x@query$organism == "mouse"))
        if (case$status == "no_mapping") {
            expect_length(x@parameters$mapped_gene, 0L)
            # Identical symbols cannot rescue a missing Entrez or wrong-taxon row.
            for (id in c("9999", "5001", "5002")) {
                expect_false(any(audit$status[audit$mouse_gene_id == id] == "one_to_one"))
            }
        }
        if (case$status == "no_annotation") {
            expect_identical(x@parameters$mapped_gene, "21")
            expect_length(x@parameters$effective_gene, 0L)
            mouse_ora_expect_summary(x, "query", c(1, 1, 0, 0, 0, 0))
        }
    }
})

test_that("mouse disease evidence has stable machine-readable ortholog provenance", {
    annotation <- mouse_ora_gson()
    local_mocked_bindings(get_anno_data = function(ontology) annotation, .package = "DOSE")
    x <- mouse_ora_call(c("1001", "1002"))
    ev <- evidence(x)
    expect_true(all(c("mouse_gene_id", "human_gene_id", "homology_class_id") %in% names(ev)))
    ortholog <- ev[ev$evidence_type == "ortholog", , drop = FALSE]
    disease <- ev[ev$evidence_type == "gene" & ev$source == "HDO", , drop = FALSE]
    expect_gt(nrow(ortholog), 0L)
    expect_gt(nrow(disease), 0L)
    expect_true(all(ortholog$source == "HOM_MouseHumanSequence"))
    expect_equal(anyDuplicated(ev$evidence_id), 0L)
    expect_setequal(ortholog$target_id, as.data.frame(x)$target_id)
    expect_setequal(disease$target_id, as.data.frame(x)$target_id)
    expect_type(ortholog$mouse_gene_id, "character")
    expect_type(ortholog$human_gene_id, "character")
    expect_type(ortholog$homology_class_id, "character")
    for (i in seq_len(nrow(disease))) {
        parent <- match(disease$derived_from_evidence_id[[i]], ortholog$evidence_id)
        expect_false(is.na(parent))
        if (is.na(parent)) next
        expect_identical(disease$target_id[[i]], ortholog$target_id[[parent]])
        expect_identical(disease$query_id[[i]], ortholog$query_id[[parent]])
        expect_identical(disease$feature_id[[i]], ortholog$human_gene_id[[parent]])
        expect_identical(ortholog$mouse_gene_id[[parent]],
                         as.character(1000 + as.integer(disease$feature_id[[i]])))
        expect_identical(ortholog$homology_class_id[[parent]],
                         as.character(900000 + as.integer(disease$feature_id[[i]])))
    }
    expect_true(all(c("HDO", "HOM_MouseHumanSequence") %in% x@sources$source))
    expect_true("checksum_algorithm" %in% names(x@sources))
    sources <- x@sources[x@sources$source %in% c("HDO", "HOM_MouseHumanSequence"), , drop = FALSE]
    expect_true(all(!is.na(sources$checksum) & nzchar(sources$checksum)))
    expect_true(all(!is.na(sources$checksum_algorithm) & nzchar(sources$checksum_algorithm)))
    again <- mouse_ora_call(c("1001", "1002", "1001"))
    expect_setequal(evidence(again)$evidence_id, ev$evidence_id)
})

test_that("incomplete or invalid homology classes never become false bijections", {
    annotation <- mouse_ora_gson()
    local_mocked_bindings(get_anno_data = function(ontology) annotation, .package = "DOSE")
    for (fixture in c("invalid-blank", "invalid-na", "invalid-nonnumeric", "missing-column")) {
        x <- tryCatch(
            mouse_ora_call("10", "10", homology_file = mouse_ora_fixture(fixture)),
            error = identity
        )
        # Both a clear parser failure and whole-class exclusion satisfy fail-closed.
        if (inherits(x, "error")) {
            expect_match(conditionMessage(x), "homolog|class|column|Entrez|invalid|report|missing", ignore.case = TRUE)
        } else {
            expect_identical(x@parameters$analysis_status, "no_mapping")
            expect_length(x@parameters$mapped_gene, 0L)
            expect_equal(nrow(as.data.frame(x)), 0L)
            audit <- mouse_ora_expect_audit(x)
            expect_false(any(audit$status == "one_to_one"))
        }
    }
})

test_that("mouse ORA requires an explicit nonempty vector universe and query inclusion", {
    annotation <- mouse_ora_gson()
    local_mocked_bindings(get_anno_data = function(ontology) annotation, .package = "DOSE")
    expect_error(interpretDisease(
        "1001", organism = "mouse", target = "disease", explain = "none",
        homology_file = mouse_ora_fixture()
    ), "universe")
    for (background in list(NULL, character(), list("1001"), c("1001", NA_character_))) {
        expect_error(mouse_ora_call("1001", background), "universe|Entrez|missing|vector")
    }
    expect_error(mouse_ora_call("1001", "1002"), "universe|subset")
    expect_error(mouse_ora_call("1001", homology_file = NULL), "homology|report|file")
    expect_error(mouse_ora_call("1001", readable = TRUE), "readable|stable|evidence")
    expect_error(mouse_ora_call(matrix("1001")), "character gene vector")
    expect_error(mouse_ora_call("1001", matrix("1001")), "universe.*vector")
    expect_error(mouse_ora_call("1001", weight = c(`1001` = 1)), "Unsupported or duplicated")
    expect_error(interpretDisease("1001", organism = "mouse", universe = "1001",
                                 homology_file = mouse_ora_fixture(), gene = "1"),
                 "Unsupported or duplicated")
    args <- list(x = "1001", organism = "mouse", universe = "1001",
                 universe = "1001", homology_file = mouse_ora_fixture())
    expect_error(do.call(interpretDisease, args), "Unsupported or duplicated")
})

test_that("unsupported mouse input, target and orthology modes remain gated", {
    annotation <- mouse_ora_gson()
    local_mocked_bindings(get_anno_data = function(ontology) annotation, .package = "DOSE")
    for (target in c("both", "mouse_model")) {
        expect_error(mouse_ora_call("1001", target = target), "mouse|target|gated|support")
    }
    expect_error(mouse_ora_call("1001", orthology = "all"), "one_to_one|orthology|gated")
    expect_error(mouse_ora_call(c("1001" = 2, "1002" = 1), input = "ranked_gene"),
                 "mouse|gene|ranked|gated|support")
    expect_error(mouse_ora_call(list(group = c("1001", "1002")), input = "gene_set_list"),
                 "mouse|gene|list|gated|support")
    expect_error(mouse_ora_call("MP:0000001", input = "phenotype"),
                 "mouse|phenotype|gated|support")
    expect_error(mouse_ora_call("1001", ontology = "MPO"), "HDO|ontology|disease|mouse")
})

test_that("source fingerprints identify the actual file and scoring tables", {
    annotation <- mouse_ora_gson()
    local_mocked_bindings(get_anno_data = function(ontology) annotation, .package = "DOSE")
    x <- mouse_ora_call(c("1001", "1002"))
    checksum <- function(x, source) x@sources$checksum[x@sources$source == source]
    expect_identical(checksum(x, "HOM_MouseHumanSequence"),
                     unname(tools::md5sum(mouse_ora_fixture())))
    annotation@accessed_date <- "2099-01-01"
    annotation@version <- NULL
    y <- mouse_ora_call(c("1001", "1002"))
    expect_identical(checksum(x, "HDO"), checksum(y, "HDO"))
    expect_identical(y@sources$version[y@sources$source == "HDO"], "unknown")
    annotation@gsid2gene <- annotation@gsid2gene[-1L, , drop = FALSE]
    z <- mouse_ora_call("9999", "9999")
    expect_false(identical(checksum(x, "HDO"), checksum(z, "HDO")))
})

test_that("mouse templates and empty size-filtered results retain species and audit", {
    annotation <- mouse_ora_gson()
    local_mocked_bindings(get_anno_data = function(ontology) annotation, .package = "DOSE")
    for (query in list(c("1001", "1002"), "1021", "9999")) {
        x <- mouse_ora_call(query, unique(c(as.character(1001:1021), query)),
                            explain = "template")
        expect_match(x@explanation$text[[1]], "Mouse input is projected to human HDO")
        expect_match(x@explanation$text[[1]], "not a diagnosis")
        expect_match(x@explanation$text[[1]], x@parameters$analysis_status, fixed = TRUE)
        expect_output(show(x), "mouse -> human")
    }
    x <- mouse_ora_call("1001", minGSSize = 1000, maxGSSize = 2000)
    expect_identical(x@parameters$analysis_status, "no_enriched_disease")
    expect_equal(nrow(x@evidence), 0L)
    expect_equal(nrow(x@parameters$mapping_audit), 20L)
    limited <- mouse_ora_call(c("1001", "1002"), top = 1)
    expect_equal(nrow(as.data.frame(limited)), 1L)
    expect_equal(nrow(limited@parameters$mapping_audit), 20L)
    expect_true(all(evidence(limited)$target_id %in% as.data.frame(limited)$target_id))
})

test_that("mouse ORA rejects non-scalar or invalid controls before mapping early-outs", {
    annotation <- mouse_ora_gson()
    local_mocked_bindings(get_anno_data = function(ontology) annotation, .package = "DOSE")
    # A vector cutoff can otherwise be recycled into an all-NA disease result.
    for (cutoff in list(c(0, 1), NA_real_, Inf, -0.1, 1.1, "0.5", NULL)) {
        for (name in c("pvalueCutoff", "qvalueCutoff")) {
            controls <- stats::setNames(list(cutoff), name)
            expect_error(do.call(mouse_ora_call, c(list(gene = "9999", universe = "9999"), controls)),
                         paste0(name, ".*one finite number"))
        }
    }
    for (size in list(c(1, 2), NA_real_, Inf, 0, 1.5, "1", NULL)) {
        for (name in c("minGSSize", "maxGSSize")) {
            controls <- stats::setNames(list(size), name)
            expect_error(do.call(mouse_ora_call, c(list(gene = "9999", universe = "9999"), controls)),
                         paste0(name, ".*one finite positive integer"))
        }
    }
    for (method in list(c("BH", "bonferroni"), NA_character_, "typo", NULL, 1)) {
        expect_error(mouse_ora_call("9999", "9999", pAdjustMethod = method),
                     "pAdjustMethod.*one supported")
    }
    expect_error(mouse_ora_call("9999", "9999", minGSSize = 10, maxGSSize = 1),
                 "minGSSize.*must not exceed")
})

test_that("malformed taxon IDs cannot silently remove a competing class member", {
    annotation <- mouse_ora_gson()
    local_mocked_bindings(get_anno_data = function(ontology) annotation, .package = "DOSE")
    path <- tempfile(fileext = ".rpt")
    report <- data.frame(class = c("1", "1", "1"),
                         taxon = c("10090", "9606", "bad"),
                         gene = c("10", "1", "2"))
    names(report) <- c("DB Class Key", "NCBI Taxon ID", "EntrezGene ID")
    write.table(report, path, sep = "\t", quote = FALSE, row.names = FALSE)
    tryCatch({
        expect_error(mouse_ora_call("10", "10", homology_file = path),
                     "invalid homology class or taxon IDs")
        # An unknown mouse partner in another class also invalidates uniqueness.
        report <- data.frame(class = c("1", "1", "2", "2"),
                             taxon = c("9606", "10090", "9606", "10090"),
                             gene = c("1", "", "1", "10"))
        names(report) <- c("DB Class Key", "NCBI Taxon ID", "EntrezGene ID")
        write.table(report, path, sep = "\t", quote = FALSE, row.names = FALSE)
        expect_error(mouse_ora_call("10", "10", homology_file = path),
                     "invalid Entrez IDs.*complete valid report")
    }, finally = unlink(path))
})

test_that("empty input is rejected as empty, not misread as phenotype input", {
    annotation <- mouse_ora_gson()
    local_mocked_bindings(get_anno_data = function(ontology) annotation, .package = "DOSE")
    expect_error(interpretDisease(character()), "at least one gene or phenotype ID")
    expect_error(mouse_ora_call(character(), "1001"), "at least one gene or phenotype ID")
    expect_error(mouse_ora_call("1001", character()), "universe")
})
