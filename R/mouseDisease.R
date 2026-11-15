# The first mouse-source path deliberately supports only unweighted gene ORA.
.validate_mouse_disease_request <- function(x, input, target, ontology, id_type,
                                             orthology, args) {
    if (input != "gene" || target != "disease") {
        stop("Mouse-source interpretation currently supports gene vectors with target = 'disease' only; ranked genes, gene-set lists and model targets are not yet enabled.", call. = FALSE)
    }
    if (length(ontology) != 1L || is.na(ontology) ||
        !ontology %in% c("auto", "HDO")) {
        stop("Mouse-source disease interpretation supports ontology = 'auto' or 'HDO' through explicit ortholog conversion only.", call. = FALSE)
    }
    if (length(id_type) != 1L || is.na(id_type) || !id_type %in% c("auto", "ENTREZID")) {
        stop("Mouse-source interpretation requires Entrez IDs (id_type = 'ENTREZID').", call. = FALSE)
    }
    if (!is.character(x) || !is.null(dim(x))) {
        stop("Mouse-source ORA requires a character gene vector of Entrez IDs, not a matrix or other object.", call. = FALSE)
    }
    .validate_entrez_ids(x)
    if (orthology != "one_to_one") {
        stop("Mouse-source interpretation currently supports orthology = 'one_to_one' only.", call. = FALSE)
    }
    if (is.null(args$universe) || !is.atomic(args$universe) ||
        !is.null(dim(args$universe))) {
        stop("Mouse-source ORA requires an explicit non-empty mouse Entrez `universe` vector.", call. = FALSE)
    }
    .validate_entrez_ids(args$universe, "universe")
    if (!all(x %in% as.character(args$universe))) {
        stop("Every mouse query gene must belong to the supplied mouse `universe`.", call. = FALSE)
    }
    path <- args$homology_file
    if (!is.character(path) || length(path) != 1L || is.na(path) ||
        !nzchar(path) || !file.exists(path) || dir.exists(path)) {
        stop("Mouse-source ORA requires an existing local `homology_file` in HOM_MouseHumanSequence.rpt format.", call. = FALSE)
    }
    allowed <- c("universe", "homology_file", "pvalueCutoff", "pAdjustMethod",
                 "minGSSize", "maxGSSize", "qvalueCutoff", "readable")
    if (is.null(names(args)) || any(!nzchar(names(args))) ||
        anyDuplicated(names(args)) || any(!names(args) %in% allowed)) {
        stop("Unsupported or duplicated mouse-source ORA arguments; use universe, homology_file and standard ORA cutoffs only.", call. = FALSE)
    }
    if (!is.null(args$readable) && !identical(args$readable, FALSE)) {
        stop("Mouse-source ORA requires readable = FALSE to preserve stable Entrez evidence IDs.", call. = FALSE)
    }
    for (name in intersect(names(args), c("pvalueCutoff", "qvalueCutoff"))) {
        value <- args[[name]]
        if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
            value < 0 || value > 1) {
            stop(sprintf("`%s` must be one finite number between 0 and 1.", name), call. = FALSE)
        }
    }
    for (name in intersect(names(args), c("minGSSize", "maxGSSize"))) {
        value <- args[[name]]
        if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
            value < 1 || value != floor(value)) {
            stop(sprintf("`%s` must be one finite positive integer.", name), call. = FALSE)
        }
    }
    min_size <- if (is.null(args$minGSSize)) 10 else args$minGSSize
    max_size <- if (is.null(args$maxGSSize)) 500 else args$maxGSSize
    if (min_size > max_size) stop("`minGSSize` must not exceed `maxGSSize`.", call. = FALSE)
    if ("pAdjustMethod" %in% names(args) &&
        (!is.character(args$pAdjustMethod) || length(args$pAdjustMethod) != 1L ||
         is.na(args$pAdjustMethod) || !args$pAdjustMethod %in% stats::p.adjust.methods)) {
        stop("`pAdjustMethod` must be one supported stats::p.adjust method.", call. = FALSE)
    }
    invisible(NULL)
}

.read_mouse_disease_orthologs <- function(path) {
    checksum <- unname(tools::md5sum(path))
    raw <- utils::read.delim(path, colClasses = "character", check.names = FALSE,
                            quote = "", comment.char = "", na.strings = character(),
                            fill = FALSE, stringsAsFactors = FALSE)
    required <- c("DB Class Key", "NCBI Taxon ID", "EntrezGene ID")
    if (anyDuplicated(names(raw)) || !all(required %in% names(raw))) {
        stop("`homology_file` is missing required MGI columns: DB Class Key, NCBI Taxon ID, EntrezGene ID.", call. = FALSE)
    }
    if (!identical(checksum, unname(tools::md5sum(path)))) {
        stop("`homology_file` changed while being read; retry with a frozen local file.", call. = FALSE)
    }
    x <- raw[required]
    names(x) <- c("homology_class_id", "taxon_id", "gene_id")
    x[] <- lapply(x, trimws)
    if (any(!grepl("^[1-9][0-9]*$", x$homology_class_id)) ||
        any(!grepl("^[1-9][0-9]*$", x$taxon_id))) {
        stop("`homology_file` contains invalid homology class or taxon IDs; use a complete valid report.", call. = FALSE)
    }
    x <- unique(x[x$taxon_id %in% c("10090", "9606"), , drop = FALSE])
    if (!nrow(x) || !all(c("10090", "9606") %in% x$taxon_id)) {
        stop("`homology_file` must contain both human and mouse records.", call. = FALSE)
    }
    valid_id <- !is.na(x$gene_id) & grepl("^[1-9][0-9]*$", x$gene_id)
    if (any(!valid_id)) {
        stop("`homology_file` contains invalid Entrez IDs in a human or mouse homology class; a complete valid report is required.", call. = FALSE)
    }
    mouse <- x[x$taxon_id == "10090", c("homology_class_id", "gene_id"), drop = FALSE]
    human <- x[x$taxon_id == "9606", c("homology_class_id", "gene_id"), drop = FALSE]
    names(mouse)[2L] <- "mouse_gene_id"
    names(human)[2L] <- "human_gene_id"
    pairs <- merge(mouse, human, by = "homology_class_id", all.x = TRUE, sort = TRUE)
    # Class cardinality AND global reciprocal uniqueness are checked before query filtering.
    mouse_n <- table(mouse$homology_class_id)
    human_n <- table(human$homology_class_id)
    pair_edges <- unique(pairs[!is.na(pairs$human_gene_id), c("mouse_gene_id", "human_gene_id"), drop = FALSE])
    mouse_degree <- table(pair_edges$mouse_gene_id)
    human_degree <- table(pair_edges$human_gene_id)
    eligible <- !is.na(pairs$human_gene_id) &
        mouse_n[pairs$homology_class_id] == 1L &
        human_n[pairs$homology_class_id] == 1L &
        mouse_degree[pairs$mouse_gene_id] == 1L &
        human_degree[pairs$human_gene_id] == 1L
    eligible[is.na(eligible)] <- FALSE
    bad_mouse <- unique(pairs$mouse_gene_id[!eligible & !is.na(pairs$human_gene_id)])
    pairs$status <- ifelse(pairs$mouse_gene_id %in% bad_mouse, "ambiguous",
                           ifelse(eligible, "one_to_one", "unmapped"))
    # A mouse gene repeated in an incomplete class is not a reliable bijection either.
    mixed_mouse <- intersect(pairs$mouse_gene_id[pairs$status == "one_to_one"],
                             pairs$mouse_gene_id[pairs$status != "one_to_one"])
    pairs$status[pairs$mouse_gene_id %in% mixed_mouse] <- "ambiguous"
    list(pairs = pairs, checksum = checksum)
}

.mouse_mapping_audit <- function(gene, universe, pairs) {
    audit <- merge(data.frame(mouse_gene_id = universe, stringsAsFactors = FALSE),
                   pairs, by = "mouse_gene_id", all.x = TRUE, sort = TRUE)
    audit$status[is.na(audit$status)] <- "unmapped"
    audit$in_query <- audit$mouse_gene_id %in% gene
    audit$in_universe <- TRUE
    audit
}

.mouse_annotation_checksum <- function(anno) {
    path <- tempfile("dose-annotation-", fileext = ".rds")
    on.exit(unlink(path), add = TRUE)
    # Hash the actual scoring tables, not the access date or an alleged raw-source release.
    saveRDS(list(gsid2gene = anno@gsid2gene, gsid2name = anno@gsid2name),
            path, version = 2, compress = FALSE)
    unname(tools::md5sum(path))
}

.mouse_mapping_summary <- function(audit, gene, universe, annotated) {
    do.call(rbind, lapply(c("query", "universe"), function(scope) {
        ids <- if (scope == "query") gene else universe
        rows <- audit[audit$mouse_gene_id %in% ids, , drop = FALSE]
        kept <- rows$status == "one_to_one"
        n_annotated <- length(unique(rows$mouse_gene_id[kept & rows$human_gene_id %in% annotated]))
        data.frame(scope = scope, input_count = length(ids),
                   mapped_count = length(unique(rows$mouse_gene_id[kept])),
                   ambiguous_count = length(unique(rows$mouse_gene_id[rows$status == "ambiguous"])),
                   unmapped_count = length(unique(rows$mouse_gene_id[rows$status == "unmapped"])),
                   annotated_count = n_annotated, effective_count = n_annotated,
                   stringsAsFactors = FALSE)
    }))
}

.attach_mouse_ortholog_evidence <- function(out, audit) {
    ev <- out@evidence
    if (!nrow(ev)) return(out)
    strict <- unique(audit[audit$status == "one_to_one" & audit$in_query,
                           c("mouse_gene_id", "human_gene_id", "homology_class_id"), drop = FALSE])
    # Repeated equivalent class records must not multiply a gene's score or evidence.
    strict <- strict[!duplicated(strict$human_gene_id), , drop = FALSE]
    matched <- strict[match(ev$feature_id, strict$human_gene_id), , drop = FALSE]
    ev$mouse_gene_id <- matched$mouse_gene_id
    ev$human_gene_id <- matched$human_gene_id
    ev$homology_class_id <- matched$homology_class_id
    ortholog <- ev
    ortholog$evidence_id <- paste0(ev$evidence_id, "::ortholog")
    ortholog$evidence_type <- "ortholog"
    ortholog$feature_id <- ev$mouse_gene_id
    ortholog$feature_name <- ev$mouse_gene_id
    ortholog$source <- "HOM_MouseHumanSequence"
    ortholog$source_record_id <- ev$homology_class_id
    ortholog$evidence_path_id <- paste(ev$query_id, ev$target_id, ev$mouse_gene_id,
                                      ev$human_gene_id, sep = "::")
    ortholog$derived_from_evidence_id <- NA_character_
    ortholog$note <- "Mouse-to-human mapping retained by global reciprocal one-to-one homology-class policy; this is not independent disease evidence."
    ev$derived_from_evidence_id <- ortholog$evidence_id
    ev$evidence_path_id <- ortholog$evidence_path_id
    ev$note <- "Mapped human gene overlaps HDO annotation; disease relevance, not a diagnosis or causal claim."
    out@evidence <- rbind(ortholog, ev)
    out@result$overlap_gene_count <- out@result$evidence_count
    out@result$evidence_count <- as.integer(table(factor(.result_key(out@evidence),
                                                       levels = .result_key(out@result))))
    out@result$source_count <- 2L
    out
}

.interpret_mouse_disease <- function(x, input, target, ontology, id_type,
                                     orthology, explain, top, args) {
    .validate_mouse_disease_request(x, input, target, ontology, id_type, orthology, args)
    gene <- unique(as.character(x))
    universe <- unique(as.character(args$universe))
    path <- normalizePath(args$homology_file, mustWork = TRUE)
    mapping <- .read_mouse_disease_orthologs(path)
    audit <- .mouse_mapping_audit(gene, universe, mapping$pairs)
    strict <- audit$status == "one_to_one"
    mapped_gene <- unique(audit$human_gene_id[strict & audit$in_query])
    mapped_universe <- unique(audit$human_gene_id[strict])
    anno <- get_anno_data("HDO")
    annotated <- unique(as.character(anno@gsid2gene$gene))
    effective_gene <- intersect(mapped_gene, annotated)
    effective_universe <- intersect(mapped_universe, annotated)
    audit$annotated <- audit$human_gene_id %in% annotated
    audit$in_effective <- strict & audit$annotated
    status <- if (!length(mapped_gene)) "no_mapping" else if (!length(effective_gene)) "no_annotation" else "no_enriched_disease"
    ora_args <- list(pvalueCutoff = 0.05, pAdjustMethod = "BH", minGSSize = 10,
                     maxGSSize = 500, qvalueCutoff = 0.2)
    supplied <- intersect(names(args), names(ora_args))
    ora_args[supplied] <- args[supplied]
    res <- NULL
    if (length(effective_gene)) {
        # The supplied GSON snapshot is exactly the one hashed below. Pre-intersection
        # also makes the result independent of enrichment_force_universe options.
        res <- do.call(enrichit::ora_gson, c(list(gene = effective_gene,
                        universe = effective_universe, gson = anno), ora_args))
    }
    out <- .enrich_result_to_interpret(res, input = "gene", organism = "mouse",
                                      ontology = "HDO", target = "disease",
                                      id_type = "ENTREZID", orthology = orthology,
                                      explain = explain, top = top)
    if (nrow(out@result)) status <- "ok"
    out <- .attach_mouse_ortholog_evidence(out, audit)
    out@result$query_gene_count <- rep.int(length(effective_gene), nrow(out@result))
    out@result$universe_gene_count <- rep.int(length(effective_universe), nrow(out@result))
    annotation_version <- as.character(anno@version)[1L]
    if (is.na(annotation_version) || !nzchar(annotation_version)) annotation_version <- "unknown"
    out@sources <- data.frame(
        source = c("HDO", "HOM_MouseHumanSequence"),
        version = c(annotation_version, "supplied_file"),
        checksum = c(.mouse_annotation_checksum(anno), mapping$checksum),
        checksum_algorithm = "md5",
        checksum_scope = c("RDS-v2 scoring tables: gsid2gene + gsid2name", "supplied file bytes"),
        stringsAsFactors = FALSE)
    out@parameters <- c(out@parameters, list(
        analysis_organism = "human", homology_file = path,
        mapping_policy = "complete-table class one-to-one and global reciprocal unique Entrez mapping",
        mapping_audit = audit,
        mapping_summary = .mouse_mapping_summary(audit, gene, universe, annotated),
        analysis_status = status, gene = gene, universe = universe,
        input_row_count = c(query = length(x), universe = length(args$universe)),
        duplicate_count = c(query = length(x) - length(gene), universe = length(args$universe) - length(universe)),
        mapped_gene = mapped_gene, mapped_universe = mapped_universe,
        effective_gene = effective_gene, effective_universe = effective_universe,
        ora_parameters = ora_args))
    methods::validObject(out)
    out
}
