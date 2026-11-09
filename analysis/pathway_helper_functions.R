`%||%` <- function(x, y) if (is.null(x)) y else x
database_spec <- function(database) {
  go <- tolower(database) %in% c("go", "go_bp", "gobp")
  list(key = if (go) "go" else "reactome", label = if (go) "GO-BP" else "Reactome",
    tag = if (go) "GO" else "Reactome", input_prefix = if (go) "go_bp" else "reactome",
    collection = if (go) "GO_BP" else "REACTOME", ontology = if (go) "BP" else "Reactome",
    root_id = if (go) "GO:0008150" else "REACTOME_ROOT",
    root_label = if (go) "biological process" else "All Reactome pathways",
    invalid_status = if (go) "invalid_or_non_bp" else "invalid_or_non_human_pathway",
    method = if (go) "Rel" else "StructuralLin",
    context_caption = if (go) "Solid is_a and dashed part_of edges retain every parent branch." else
      "Solid parent/subpathway edges and dashed structural-root edges retain every parent branch.",
    uninformative = if (go) c("GO:0008150", "GO:0009987", "GO:0065007") else "REACTOME_ROOT",
    edge_styles = if (go) c(is_a = "solid", part_of = "dashed") else
      c(has_subpathway = "solid", structural_root = "dashed"))
}
normalise_pathway_name <- function(x, db) {
  x <- toupper(iconv(as.character(x), to = "ASCII//TRANSLIT", sub = ""))
  prefix <- if (db$key == "go") "GOBP_" else "REACTOME_"
  x <- sub(paste0("^", prefix), "", x)
  paste0(prefix, gsub("^_+|_+$", "", gsub("[^A-Z0-9]+", "_", x)))
}
extract_ids <- function(x, db) {
  pattern <- if (db$key == "go") "GO:[0-9]{7}" else "R-HSA-[0-9]+"
  x <- as.character(x)
  hit <- !is.na(x) & grepl(pattern, x)
  out <- rep(NA_character_, length(x))
  out[hit] <- sub(paste0(".*?(", pattern, ").*"), "\\1", x[hit], perl = TRUE)
  out
}
schema_names <- function(x, db, export = FALSE) {
  from <- if (export) "ont" else db$key
  to <- if (export) db$key else "ont"
  x <- gsub(paste0("(^|_)", from, "_"), paste0("\\1", to, "_"), x)
  gsub(paste0("(^|_)", if (export) "ONT" else db$tag, "_"),
    paste0("\\1", if (export) db$tag else "ONT", "_"), x)
}
database_path <- function(..., db) {
  x <- file.path(...)
  file <- basename(x)
  file <- gsub("(^|_)ont_", paste0("\\1", db$key, "_"), file)
  file <- gsub("(^|_)ONT_", paste0("\\1", db$tag, "_"), file)
  file <- gsub("_ont([.]|$)", paste0("_", db$key, "\\1"), file)
  file.path(dirname(x), file)
}
database_io <- function(db) list(path = function(...) database_path(..., db = db),
  read = function(file, ...) {
    x <- readr::read_csv(file, ...)
    names(x) <- schema_names(names(x), db)
    x <- translate_labels(x, db)
    x
  },
  write = function(x, file, ...) {
    names(x) <- schema_names(names(x), db, TRUE)
    x <- translate_labels(x, db, TRUE)
    readr::write_csv(x, file, ...)
  })

translate_labels <- function(x, db, export = FALSE) {
  # Translate metadata tokens without changing cell labels, pathway labels or filesystem paths.
  columns <- intersect(names(x), c("metric", "parameter", "file", "files", "artifact", "source_tables",
    "mapping_method", "mapping_type", "mapping_types", "rollup_source", "rollup_sources",
    "source_type", "evidence_source", "meaning", "interpretation"))
  for (column in columns) x[[column]] <- schema_names(x[[column]], db, export)
  x
}
require_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required R packages: ", paste(missing, collapse = ", "))
}
find_snapshot <- function(directory, db, supplied = NA_character_) {
  if (!is.na(supplied)) return(supplied)
  candidates <- file.path(c(directory, file.path(dirname(dirname(directory)), "scopes", "whole_atlas")),
    if (db$key == "go") "ontology_snapshot.rds" else "reactome_hierarchy_snapshot.rds")
  found <- candidates[file.exists(candidates)]
  if (length(found)) found[[1L]] else NA_character_
}
load_hierarchy <- function(db, resources = NA_character_, snapshot = NA_character_, compute_ic = FALSE) {
  if (db$key == "reactome") {
    h <- load_reactome_hierarchy(resources, snapshot)
    names(h$terms) <- schema_names(names(h$terms), db)
    names(h$depths) <- schema_names(names(h$depths), db)
  } else if (!is.na(snapshot)) {
    h <- readRDS(snapshot)
    names(h$terms) <- schema_names(names(h$terms), db)
    h$root_id <- db$root_id
  } else {
    require_packages(c("GO.db", "AnnotationDbi"))
    metadata <- suppressMessages(AnnotationDbi::select(GO.db::GO.db,
      keys = AnnotationDbi::keys(GO.db::GO.db, keytype = "GOID"), keytype = "GOID",
      columns = c("TERM", "ONTOLOGY")))
    terms <- dplyr::distinct(dplyr::transmute(dplyr::filter(metadata, ONTOLOGY == "BP", !is.na(TERM)),
      ont_id = GOID, ont_term = TERM, ontology = ONTOLOGY))
    parents <- as.list(GO.db::GOBPPARENTS)
    edges <- dplyr::bind_rows(lapply(names(parents), function(child) {
      x <- parents[[child]]
      relation <- gsub("[^a-z]", "", tolower(names(x)))
      keep <- relation %in% c("isa", "partof") & !is.na(x)
      if (!any(keep)) return(NULL)
      data.frame(parent = unname(x[keep]), child = child,
        relationship = ifelse(relation[keep] == "isa", "is_a", "part_of"))
    }))
    h <- list(terms = terms, edges = edges, root_id = db$root_id,
      source = paste("GO.db", utils::packageVersion("GO.db")),
      metadata = AnnotationDbi::metadata(GO.db::GO.db), source_files = character())
  }
  if (!all(c("ont_id", "ont_term") %in% names(h$terms))) stop("Invalid hierarchy term schema")
  if (!"ontology" %in% names(h$terms)) h$terms$ontology <- db$ontology
  if (db$key == "go") h$edges <- dplyr::filter(h$edges, relationship %in% c("is_a", "part_of"))
  h$edges <- dplyr::distinct(dplyr::filter(h$edges, parent %in% h$terms$ont_id, child %in% h$terms$ont_id))
  h$parent_map <- split(h$edges$parent, h$edges$child)
  h$terms$pathway_key <- normalise_pathway_name(h$terms$ont_term, db)
  h$depths <- calculate_depths(h$terms, h$edges, db$root_id)
  h$source_files <- h$source_files %||% character()
  h$signature <- h$signature %||% if (!is.na(snapshot)) unname(tools::md5sum(snapshot)) else h$source
  if (compute_ic && db$key == "go") {
    require_packages(c("GOSemSim", "org.Hs.eg.db", "rrvgo"))
    h$semantic_data <- GOSemSim::godata("org.Hs.eg.db", ont = "BP", computeIC = TRUE, keytype = "ENTREZID")
    h$ic <- methods::slot(h$semantic_data, "IC")
  }
  h
}
save_hierarchy <- function(h, directory, db) {
  h$semantic_data <- NULL
  names(h$terms) <- schema_names(names(h$terms), db, TRUE)
  if (!is.null(h$depths)) names(h$depths) <- schema_names(names(h$depths), db, TRUE)
  file <- if (db$key == "go") "ontology_snapshot.rds" else "reactome_hierarchy_snapshot.rds"
  saveRDS(h, file.path(directory, file))
  io <- database_io(db)
  if (db$key == "reactome") io$write(h$edges, file.path(directory, "reactome_hierarchy_edges.csv"))
}
hierarchy_metadata <- function(h, db) {
  if (db$key == "go") return(tibble::as_tibble(h$metadata))
  tibble::tibble(name = c("source", "hierarchy_signature", "information_content_definition",
    "similarity_method", "clustering_method", "depth_convention"),
    value = c(h$source, h$signature, h$ic_definition, "Structural Lin; not GO semantic similarity",
      "complete linkage", "synthetic all-pathways root=0; biological top levels=1"))
}
similarity_matrix <- function(ids, h, config, db) {
  # GO uses annotation-based Rel similarity; Reactome uses hierarchy-derived Lin similarity.
  local_file <- file.path(config$output_dir, paste0("semantic_similarity_", config$semantic_method, ".rds"))
  candidates <- unique(stats::na.omit(c(config$shared_similarity_cache_file, local_file)))
  versions <- if (db$key == "go") list(go_db_version = as.character(utils::packageVersion("GO.db")),
    gosemsim_version = as.character(utils::packageVersion("GOSemSim")),
    org_db_version = as.character(utils::packageVersion("org.Hs.eg.db"))) else list(hierarchy_signature = h$signature)
  if (config$cache_similarity_matrix) for (file in candidates) {
    cached <- if (file.exists(file)) tryCatch(readRDS(file), error = function(e) NULL) else NULL
    valid <- is.list(cached) && identical(cached$method, config$semantic_method) &&
      all(vapply(names(versions), function(key) identical(cached[[key]], versions[[key]]), logical(1))) &&
      is.matrix(cached$similarity) && all(ids %in% rownames(cached$similarity)) &&
      all(ids %in% colnames(cached$similarity))
    if (valid) return(list(matrix = cached$similarity[ids, ids, drop = FALSE], file = file))
  }
  if (length(ids) == 1L) {
    similarity <- matrix(1, 1, 1, dimnames = list(ids, ids))
  } else if (db$key == "go") {
    similarity <- as.matrix(GOSemSim::mgoSim(ids, ids, semData = h$semantic_data,
      measure = config$semantic_method, combine = NULL))
  } else {
    lineages <- lapply(ids, function(id) unique(c(id, h$ancestors[[id]])))
    similarity <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
    for (i in seq_along(ids)) for (j in seq_len(i)) {
      shared <- intersect(lineages[[i]], lineages[[j]])
      denominator <- h$ic[[ids[[i]]]] + h$ic[[ids[[j]]]]
      value <- if (!length(shared) || !is.finite(denominator) || denominator <= 0) 0 else
        2 * max(h$ic[shared], na.rm = TRUE) / denominator
      similarity[i, j] <- similarity[j, i] <- max(0, min(1, value))
    }
  }
  similarity[!is.finite(similarity)] <- 0
  similarity <- pmin(pmax((similarity + t(similarity)) / 2, 0), 1)
  diag(similarity) <- 1
  file <- if (config$analysis_scope == "whole_atlas" && !is.na(config$shared_similarity_cache_file))
    config$shared_similarity_cache_file else local_file
  # Compartments reuse the atlas similarity matrix without replacing its superset cache.
  if (config$cache_similarity_matrix) {
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    saveRDS(c(list(ids = ids, method = config$semantic_method, similarity = similarity), versions), file, compress = FALSE)
  }
  list(matrix = similarity, file = if (config$cache_similarity_matrix) file else NA_character_)
}
reduce_similarity <- function(similarity, scores, threshold, db) {
  ids <- rownames(similarity)
  if (length(ids) == 1L) return(tibble::tibble(ont_id = ids, semantic_representative = ids))
  if (db$key == "go") {
    x <- rrvgo::reduceSimMatrix(similarity, scores = scores, threshold = threshold, orgdb = "org.Hs.eg.db")
    if (anyDuplicated(x$go) || !setequal(x$go, ids)) stop("Invalid rrvgo membership")
    return(tibble::tibble(ont_id = as.character(x$go), semantic_representative = as.character(x$parent)))
  }
  clusters <- stats::cutree(stats::hclust(stats::as.dist(1 - similarity), method = "complete"), h = 1 - threshold)
  lookup <- unlist(lapply(split(ids, clusters[ids]), function(group)
    stats::setNames(rep(group[order(-scores[group], group)][[1L]], length(group)), group)), use.names = TRUE)
  names(lookup) <- sub("^[^.]+[.]", "", names(lookup))
  tibble::tibble(ont_id = ids, semantic_representative = unname(lookup[ids]))
}
normalise_cell <- function(x) normalise_cell_type_key(x)
collapse_values <- function(x) paste(sort(unique(x[!is.na(x)])), collapse = ";")
collapse_manifest_values <- function(x) collapse_values(as.character(x[!is.na(x) & nzchar(as.character(x))]))
slug <- function(x) gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", tolower(iconv(x, to = "ASCII//TRANSLIT"))))
dag_scopes <- function(cells, selection = "all") {
  cells <- sort(unique(cells))
  keys <- normalise_cell(cells)
  if (anyDuplicated(keys)) stop("Ambiguous normalised cell labels")
  specs <- pathway_compartments()
  out <- lapply(names(specs), function(id) {
    spec <- specs[[id]]
    requested <- if (id == "whole_atlas") cells else spec$cell_types
    matched <- match(normalise_cell(requested), keys)
    list(id = id, label = spec$label, type = spec$type, cells = cells[matched[!is.na(matched)]],
      requested = requested, missing = requested[is.na(matched)],
      directory = if (id == "whole_atlas") id else file.path("compartments", id))
  })
  for (i in seq_along(cells)) out[[length(out) + 1L]] <- list(id = paste0("cell_", slug(cells[[i]])),
    label = cells[[i]], type = "cell_type", cells = cells[[i]], requested = cells[[i]], missing = character(),
    directory = file.path("cell_types", make.unique(slug(cells))[[i]]))
  if (selection != "all") out <- Filter(function(x) x$id %in% strsplit(selection, ",", fixed = TRUE)[[1L]], out)
  if (!length(out)) stop("No requested scopes found")
  out
}
write_dag_readme <- function(file, db) writeLines(c(paste(db$label, "significant-term DAGs"),
  "Nodes are original significant terms; no adaptive selection is applied.",
  "Colour is mean NES across significant cells; node area is the number of significant cell types.",
  "Depth is the longest root path in the complete hierarchy, not biological importance.",
  "Solid edges are direct; dashed edges cross omitted nonsignificant intermediate terms.",
  "All parent branches are retained; edges.csv records shortest witness paths.",
  "The grey root supplies structural context only. Missing NES is not zero.",
  "index.html links all atlas, compartment and cell-type graphs."), file)
workflow_defaults <- function() list(fdr_column = "q_value_within_collection_cell_type", fdr_threshold = 0.05,
  min_abs_nes = 1, min_leading_edge_genes = 3L, min_leading_edge_fraction = 0.05,
  semantic_threshold = 0.70, sensitivity_thresholds = c(0.60, 0.70, 0.80), max_terms_for_similarity = 4500L,
  min_shared_cell_types_for_correlation = 4L, min_shared_significant_cell_types_for_leading_edge = 2L,
  min_profile_correlation = 0.60, min_direction_concordance = 0.75,
  min_leading_edge_jaccard = 0.30, min_leading_edge_overlap = 0.50,
  final_granular_fdr = 0.01, final_granular_min_abs_nes = 1.50, final_granular_min_depth = 4,
  final_max_granular_per_cluster = 1L, min_rollup_depth = 2, target_rollup_depth = 3.5,
  target_rollup_information_content = 4, minimum_mapping_fraction = 0.90,
  max_plot_terms = 50L, cache_similarity_matrix = TRUE,
  max_overview_terms = 30L, max_graph_terms = 18L, graph_parent_hops = 2L,
  max_graph_nodes = 120L, max_dechaining_parents = 8L, max_descendants_per_parent = 6L,
  top_terms_per_cell = 12L, supplement_terms_per_page = 40L)
parse_workflow_options <- function(args) {
  defaults <- list(database = "both", project = path.expand(paste0("~/project-area/data/crohns_scrnaseq/",
    "10c_14n_analysis/pseudobulk_dea/pathway_enrichment")), scope = "all", input = NULL, output = NULL,
    all_results = NULL, mapping = NA_character_, resources = NULL, hierarchy_rds = NA_character_,
    config = NULL, fdr_column = "q_value_within_collection_cell_type", fdr = 0.05, label_top = 60L,
    include_root = TRUE, help = FALSE, self_test = FALSE, plan_only = FALSE)
  aliases <- c("ontology-rds" = "hierarchy_rds", "hierarchy-rds" = "hierarchy_rds")
  i <- 1L
  while (i <= length(args)) {
    flag <- sub("^--", "", args[[i]])
    if (flag %in% c("help", "h", "self-test", "plan-only", "no-root-anchor")) {
      key <- switch(flag, h = "help", "self-test" = "self_test", "plan-only" = "plan_only",
        "no-root-anchor" = "include_root", flag)
      defaults[[key]] <- flag != "no-root-anchor"
      i <- i + 1L
    } else {
      key <- if (flag %in% names(aliases)) aliases[[flag]] else gsub("-", "_", flag)
      if (!key %in% names(defaults) || i == length(args)) stop("Unknown option or missing value: ", args[[i]])
      defaults[[key]] <- args[[i + 1L]]
      i <- i + 2L
    }
  }
  defaults$fdr <- as.numeric(defaults$fdr)
  if (!is.finite(defaults$fdr) || defaults$fdr <= 0 || defaults$fdr > 1) stop("--fdr must be in (0,1]")
  defaults$label_top <- if (identical(tolower(as.character(defaults$label_top)), "all")) Inf else as.integer(defaults$label_top)
  if (is.na(defaults$label_top) || defaults$label_top < 0) stop("Invalid --label-top")
  for (key in c("project", "input", "output", "all_results", "mapping", "resources", "hierarchy_rds", "config")) {
    if (!is.null(defaults[[key]]) && !is.na(defaults[[key]])) defaults[[key]] <- path.expand(defaults[[key]])
  }
  defaults
}
pathway_cli <- function(stage, worker) {
  opt <- parse_workflow_options(commandArgs(trailingOnly = TRUE))
  if (opt$help) {
    cat("Options: --database GO|Reactome|both --project DIR --input FILE --output DIR\n",
      "--all-results FILE --mapping FILE --resources DIR --hierarchy-rds FILE\n",
      "--scope all|whole_atlas|COMPARTMENT --config FILE --fdr NUMBER --fdr-column NAME\n",
      "DAGs: --label-top N|all --no-root-anchor --self-test; roll-up: --plan-only\n")
    return(invisible(NULL))
  }
  if (opt$self_test) return(graph_self_test())
  packages <- c("readr", "dplyr", "tidyr", "purrr", "ggplot2", "igraph")
  if (stage == "plots") packages <- c(packages, "stringr", "scales", "ggrepel")
  if (stage == "dags") packages <- c(packages, "jsonlite", "svglite")
  require_packages(packages)
  suppressPackageStartupMessages(invisible(lapply(packages, library, character.only = TRUE)))
  choices <- tolower(opt$database)
  if (!choices %in% c("both", "go", "go_bp", "gobp", "reactome")) stop("Unknown --database")
  databases <- if (choices == "both") c("go", "reactome") else choices
  settings <- workflow_defaults()
  if (!is.null(opt$config)) settings <- utils::modifyList(settings, dget(opt$config))
  if ("--fdr" %in% commandArgs(trailingOnly = TRUE)) settings$fdr_threshold <- opt$fdr
  if ("--fdr-column" %in% commandArgs(trailingOnly = TRUE)) settings$fdr_column <- opt$fdr_column
  settings$scope <- opt$scope
  if (length(databases) > 1L && !is.null(opt$input) && stage != "plots")
    stop("Choose one --database when supplying an explicit --input file")
  for (database in databases) {
    db <- database_spec(database)
    cfg <- settings
    cfg$semantic_method <- db$method
    cfg$resources_dir <- opt$resources %||% file.path(opt$project, "resources", "reactome")
    cfg$ontology_rds <- opt$hierarchy_rds
    cfg$significant_file <- opt$input %||% file.path(opt$project, paste0(db$input_prefix, "_gsea_significant.csv"))
    cfg$all_results_file <- opt$all_results %||% file.path(opt$project, paste0(db$input_prefix, "_gsea_all_results.csv"))
    if (identical(cfg$all_results_file, "NA")) cfg$all_results_file <- NA_character_
    cfg$ont_id_mapping_file <- opt$mapping
    rollup_root <- file.path(opt$project, paste0(db$input_prefix, "_adaptive_summary_by_compartment_uniform"))
    output <- opt$output %||% if (stage == "rollup") rollup_root else if (stage == "plots")
      file.path(opt$input %||% rollup_root, "visualisations") else file.path(opt$project, paste0(db$input_prefix, "_significant_DAGs"))
    if (length(databases) > 1L && !is.null(opt$output)) output <- file.path(output, db$input_prefix)
    if (stage == "rollup") {
      run_rollup_scopes(cfg, db, output, opt$scope, opt$plan_only, worker)
    } else if (stage == "plots") {
      input <- opt$input %||% rollup_root
      if (length(databases) > 1L && !is.null(opt$input)) input <- file.path(input, db$input_prefix)
      dir.create(output, recursive = TRUE, showWarnings = FALSE)
      if (file.exists(database_path(input, "adaptive_ont_final_by_cell.csv", db = db))) {
        worker(input, output, db, cfg)
      } else plot_batch(input, output, db, cfg)
    } else {
      run_opt <- opt
      run_opt$input <- cfg$significant_file
      run_opt$output <- output
      run_opt$resources <- cfg$resources_dir
      run_opt$fdr <- cfg$fdr_threshold
      run_opt$fdr_column <- cfg$fdr_column
      worker(run_opt, db)
    }
  }
}
run_rollup_scopes <- function(config, db, output, selection, plan_only, worker) {
  # Scope restriction happens before recalculating evidence, clustering and pruning.
  significant <- readr::read_csv(config$significant_file, show_col_types = FALSE)
  complete <- if (!is.na(config$all_results_file) && file.exists(config$all_results_file))
    readr::read_csv(config$all_results_file, show_col_types = FALSE) else significant[0, ]
  cells <- sort(unique(c(significant$cell_type, complete$cell_type)))
  if (anyDuplicated(normalise_cell(cells))) stop("Ambiguous normalised cell labels")
  specs <- pathway_compartments()
  if (selection != "all") specs <- specs[strsplit(selection, ",", fixed = TRUE)[[1L]]]
  if (any(vapply(specs, is.null, logical(1)))) stop("Unknown --scope")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  membership <- list()
  manifest <- dplyr::bind_rows(lapply(names(specs), function(id) {
    spec <- specs[[id]]
    requested <- if (id == "whole_atlas") cells else spec$cell_types
    matched <- cells[match(normalise_cell(requested), normalise_cell(cells))]
    present <- !is.na(matched)
    membership[[id]] <<- data.frame(scope_id = id, scope_label = spec$label, scope_type = spec$type,
      requested_cell_type = requested, requested_match_key = normalise_cell(requested),
      matched_input_cell_type = matched, present_in_significant = matched %in% significant$cell_type,
      present_in_complete_results = matched %in% complete$cell_type,
      match_status = ifelse(present, "matched", "missing"))
    n_rows <- sum(significant$cell_type %in% matched[present])
    data.frame(scope_id = id, scope_label = spec$label, scope_type = spec$type,
      status = if (any(present) && n_rows > 0L) "pending" else "skipped",
      scope_completeness = if (all(present)) "complete" else "partial", status_reason = "",
      output_dir = file.path(output, "scopes", id), n_requested_cell_types = length(requested),
      n_matched_cell_types = sum(present), n_missing_cell_types = sum(!present),
      n_significant_input_rows = n_rows, matched_cell_types = collapse_values(matched[present]),
      missing_cell_types = collapse_values(requested[!present]), exit_status = NA_integer_, final_unique_terms = NA_integer_)
  }))
  readr::write_csv(dplyr::bind_rows(membership), file.path(output, "scope_cell_type_manifest.csv"))
  assigned <- unlist(lapply(pathway_compartments()[-1L], `[[`, "cell_types"), use.names = FALSE)
  readr::write_csv(data.frame(cell_type = cells[!normalise_cell(cells) %in% normalise_cell(assigned)]),
    file.path(output, "unassigned_atlas_cell_types.csv"))
  save_manifest <- function() readr::write_csv(manifest, file.path(output, "scope_run_manifest.csv"))
  save_manifest()
  if (plan_only) return(invisible(manifest))
  config$shared_similarity_cache_file <- file.path(output, "_shared_cache", paste0("semantic_similarity_", db$method, ".rds"))
  for (i in seq_len(nrow(manifest))) {
    if (manifest$status[[i]] == "skipped") next
    current <- config
    current$analysis_scope <- manifest$scope_id[[i]]
    current$output_dir <- manifest$output_dir[[i]]
    dir.create(current$output_dir, recursive = TRUE, showWarnings = FALSE)
    message("Roll-up: ", db$label, " / ", manifest$scope_label[[i]])
    error <- tryCatch({ worker(current, db); "" }, error = function(e) conditionMessage(e))
    manifest$exit_status[[i]] <- as.integer(nzchar(error))
    manifest$status[[i]] <- if (nzchar(error)) "failed" else paste0("completed",
      if (manifest$n_missing_cell_types[[i]] > 0L) "_partial" else "")
    manifest$status_reason[[i]] <- error
    final <- database_path(current$output_dir, "adaptive_ont_final_significant_terms.csv", db = db)
    if (!nzchar(error)) manifest$final_unique_terms[[i]] <- nrow(readr::read_csv(final, show_col_types = FALSE))
    save_manifest()
  }
  if (any(manifest$status == "failed")) stop("Scope failure: inspect scope_run_manifest.csv")
  invisible(manifest)
}
graph_self_test <- function() {
  require_packages("igraph")
  terms <- data.frame(ont_id = c("REACTOME_ROOT", "A", "B", "C", "D"))
  edges <- data.frame(parent = c("REACTOME_ROOT", "REACTOME_ROOT", "A", "B", "C"),
    child = c("A", "B", "C", "C", "D"), relationship = "is_a")
  depths <- calculate_depths(terms, edges, "REACTOME_ROOT")
  stopifnot(depths$depth_max[depths$ont_id == "D"] == 3L)
  x <- compress_ont_edges(c("REACTOME_ROOT", "A", "D"), edges, c("A", "D"))
  stopifnot(any(x$parent_ont_id == "A" & x$child_ont_id == "D" & x$line_style == "dashed"),
    any(x$parent_ont_id == "REACTOME_ROOT" & x$child_ont_id == "D"))
  message("DAG depth, multiple-parent and omitted-intermediate checks passed")
}
pathway_compartments <- function() list(whole_atlas = list(label = "Whole atlas", type = "atlas",
    cell_types = character()
  ), t_lymphocytes = list(label = "T-lymphocytes", type = "compartment", cell_types = c(
      "CD4 T cell", "CD8 T cell", "Naïve CD8 T cell", "Tfh", "NK T cell", "NK cell"
    )
  ), b_lymphocytes = list(label = "B-lymphocytes", type = "compartment",
    cell_types = c("B cells_cl_8", "B cells_cl_20", "B cells_cl_21")
  ), plasma_cells = list(label = "Plasma cells", type = "compartment",
    cell_types = c("Plasma cells_cl_4", "Plasma cells_cl_16")
  ), endothelial_pericytes = list(label = "Endothelial cells & related pericytes", type = "compartment",
    cell_types = c("Endothelial", "Pericyte")
  ), myofibroblasts_stromal = list(label = "Myofibroblasts & stromal cells", type = "compartment",
    cell_types = c("Myofibroblast", "Mesenchymal", "ADAMDEC1+ stromal_cl_17",
      "ADAMDEC1+ stromal_cl_19", "NPY+ Stromal", "Transitional Stromal C3+"
    )
  ), macrophages_monocytes = list(label = "Macrophages & monocytes", type = "compartment", cell_types = c(
      "Macrophages_cl_34", "Macrophages_cl_14", "Macrophages_cl_2",
      "Macrophages_cl_3", "Mast cell", "Monocytes"
    )
  )
)
normalise_cell_type_key <- function(x) {
  x <- enc2utf8(as.character(x))
  x <- gsub("\u00a0", " ", x, fixed = TRUE)
  x <- gsub("[\u2018\u2019\u201a\u201b\u201c\u201d\u201e\u201f]", "", x, perl = TRUE
  )
  transliterated <- iconv(x, from = "", to = "ASCII//TRANSLIT", sub = "")
  transliterated[is.na(transliterated)] <- x[is.na(transliterated)]
  transliterated <- gsub("[[:space:]]+", " ", transliterated)
  tolower(trimws(transliterated))
}
load_reactome_hierarchy <- function(resources_dir = NA_character_, snapshot_file = NA_character_) {
  if (!requireNamespace("igraph", quietly = TRUE)) stop("Install the R package igraph.")
  snapshot <- !is.na(snapshot_file) && nzchar(snapshot_file)
  if (snapshot) {
    if (!file.exists(snapshot_file)) stop("Hierarchy snapshot not found: ", snapshot_file)
    h <- readRDS(snapshot_file)
    if (!is.list(h) || !all(c("terms", "edges", "source") %in% names(h))) {
      stop("Invalid Reactome snapshot: expected terms, edges and source.")
    }
    if (!all(c("reactome_id", "reactome_term") %in% names(h$terms))) {
      stop("Snapshot is not a Reactome hierarchy exported by these scripts.")
    }
    source_files <- if (!is.null(h$source_files)) h$source_files else character()
    signature <- if (!is.null(h$signature)) h$signature else unname(tools::md5sum(snapshot_file))
  } else {
    if (is.na(resources_dir)) stop("An offline Reactome resources directory is required.")
    paths <- file.path(path.expand(resources_dir),
      c("ReactomePathways.txt", "ReactomePathwaysRelation.txt"))
    if (any(!file.exists(paths))) stop(
      "Missing offline Reactome hierarchy file(s): ", paste(paths[!file.exists(paths)], collapse = ", "),
      "\nDownload the two files on a networked machine and transfer them to this directory."
    )
    table <- utils::read.delim(paths[[1]], header = FALSE, sep = "\t", quote = "",
      comment.char = "", stringsAsFactors = FALSE, check.names = FALSE, fill = TRUE)
    if (ncol(table) < 3L) stop("ReactomePathways.txt must have ID, name and species columns.")
    names(table)[1:3] <- c("reactome_id", "reactome_term", "species")
    terms <- unique(table[grepl("^R-HSA-[0-9]+$", table$reactome_id) &
      table$species == "Homo sapiens", c("reactome_id", "reactome_term", "species")])
    if (!nrow(terms)) stop("No human stable pathway IDs found in ReactomePathways.txt.")
    if (anyDuplicated(terms$reactome_id)) stop("Human Reactome IDs have conflicting names.")
    relation <- utils::read.delim(paths[[2]], header = FALSE, sep = "\t", quote = "",
      comment.char = "", stringsAsFactors = FALSE, check.names = FALSE)
    if (ncol(relation) != 2L) stop("ReactomePathwaysRelation.txt must have two columns: parent, child.")
    names(relation) <- c("parent", "child")
    edges <- unique(relation[relation$parent %in% terms$reactome_id &
      relation$child %in% terms$reactome_id, ])
    edges$relationship <- "has_subpathway"
    version_file <- file.path(resources_dir, "reactome_release.txt")
    release <- if (file.exists(version_file)) paste(readLines(version_file, warn = FALSE), collapse = " ") else "unspecified release"
    source_files <- stats::setNames(paths, basename(paths))
    signature <- paste(unname(tools::md5sum(paths)), collapse = ":")
    h <- list(terms = terms, edges = edges,
      source = paste("Offline Reactome human pathway hierarchy;", release))
  }
  root <- "REACTOME_ROOT"
  terms <- as.data.frame(h$terms, stringsAsFactors = FALSE)
  terms <- terms[terms$reactome_id != root, , drop = FALSE]
  if (!"species" %in% names(terms)) terms$species <- "Homo sapiens"
  terms <- terms[grepl("^R-HSA-[0-9]+$", terms$reactome_id),
    c("reactome_id", "reactome_term", "species"), drop = FALSE]
  edges <- as.data.frame(h$edges, stringsAsFactors = FALSE)
  if (!all(c("parent", "child") %in% names(edges))) stop("Hierarchy edge columns missing.")
  edges <- unique(edges[edges$parent %in% terms$reactome_id &
    edges$child %in% terms$reactome_id, c("parent", "child"), drop = FALSE])
  edges$relationship <- rep("has_subpathway", nrow(edges))
  top_ids <- setdiff(terms$reactome_id, edges$child)
  terms <- rbind(data.frame(reactome_id = root, reactome_term = "Reactome human pathways",
    species = "Homo sapiens"), terms)
  edges <- rbind(data.frame(parent = rep(root, length(top_ids)), child = top_ids,
    relationship = rep("structural_root", length(top_ids))), edges)
  edges <- unique(edges[order(edges$child, edges$parent), ])
  g <- igraph::graph_from_data_frame(edges[, c("parent", "child")], directed = TRUE,
    vertices = data.frame(name = terms$reactome_id))
  if (!igraph::is_dag(g)) stop("Reactome pathway/subpathway hierarchy contains a cycle.")
  parent_map <- split(edges$parent, edges$child)
  min_depth <- max_depth <- stats::setNames(rep(NA_integer_, nrow(terms)), terms$reactome_id)
  min_depth[[root]] <- max_depth[[root]] <- 0L
  ancestors <- stats::setNames(vector("list", nrow(terms)), terms$reactome_id)
  for (id in igraph::as_ids(igraph::topo_sort(g, mode = "out"))) {
    parents <- unique(parent_map[[id]])
    ancestors[[id]] <- unique(c(parents, unlist(ancestors[parents], use.names = FALSE)))
    if (id == root) next
    min_depth[[id]] <- min(min_depth[parents]) + 1L
    max_depth[[id]] <- max(max_depth[parents]) + 1L
  }
  real_ids <- setdiff(terms$reactome_id, root)
  counts <- table(unlist(lapply(real_ids, function(id) c(id, ancestors[[id]])), use.names = FALSE))
  descendant_count <- as.numeric(counts[terms$reactome_id])
  descendant_count[!is.finite(descendant_count)] <- 1
  ic <- stats::setNames(-log(pmin(descendant_count / length(real_ids), 1)), terms$reactome_id)
  ic[[root]] <- 0
  terms$ontology <- "Reactome"
  terms$pathway_key <- normalise_pathway_name(terms$reactome_term, database_spec("reactome"))
  list(schema_version = "reactome_hierarchy_v1", terms = terms, edges = edges,
    root_id = root, top_level_ids = top_ids, parent_map = parent_map, ancestors = ancestors,
    depths = data.frame(reactome_id = terms$reactome_id, min_depth = unname(min_depth[terms$reactome_id]),
      max_depth = unname(max_depth[terms$reactome_id])),
    ic = ic, source = h$source, source_files = source_files, signature = signature,
    ic_definition = "-ln(number of real descendant pathways including self / all real human pathways)")
}
calculate_depths <- function(terms, edges, root = "REACTOME_ROOT") {
  graph <- igraph::graph_from_data_frame(edges[, c("parent", "child")], directed = TRUE,
    vertices = data.frame(name = terms$ont_id)
  )
  if (!igraph::is_dag(graph)) stop("The parent-subpathway ontology contains a cycle.")
  if (!root %in% terms$ont_id) stop("pathway root is missing from ontology.")
  parent_map <- split(edges$parent, edges$child)
  min_depth <- max_depth <- stats::setNames(rep(NA_integer_, nrow(terms)), terms$ont_id)
  min_depth[[root]] <- max_depth[[root]] <- 0L
  for (id in igraph::as_ids(igraph::topo_sort(graph, mode = "out"))) {
    if (id == root) next
    parents <- unique(parent_map[[id]])
    valid <- parents[is.finite(min_depth[parents]) & is.finite(max_depth[parents])]
    if (length(valid)) {
      min_depth[[id]] <- min(min_depth[valid]) + 1L
      max_depth[[id]] <- max(max_depth[valid]) + 1L
    }
  }
  data.frame(ont_id = terms$ont_id, depth_min = unname(min_depth[terms$ont_id]),
    depth_max = unname(max_depth[terms$ont_id]))
}
# Stop each upward branch at its first visible ancestor; retain omitted-term witness paths.
compress_ont_edges <- function(visible_ids, ontology_edges, significant_ids) {
  visible_ids <- unique(visible_ids)
  parent_rows <- split(ontology_edges, ontology_edges$child)
  memo <- new.env(parent = emptyenv())
  visiting <- new.env(parent = emptyenv())
  choose_route <- function(routes, key, proposed) {
    existing <- routes[[key]]
    if (is.null(existing) || length(proposed$ids) < length(existing$ids) ||
        (length(proposed$ids) == length(existing$ids) &&
         paste(proposed$ids, collapse = ";") < paste(existing$ids, collapse = ";"))) {
      routes[[key]] <- proposed
    }
    routes
  }
  frontier <- function(id) {
    if (id %in% visible_ids) {
      return(stats::setNames(list(list(ids = id, relations = character())), id))
    }
    if (exists(id, memo, inherits = FALSE)) return(get(id, memo))
    if (exists(id, visiting, inherits = FALSE)) stop("Cycle during ancestor traversal.")
    assign(id, TRUE, visiting)
    answer <- list()
    rows <- parent_rows[[id]]
    if (!is.null(rows)) for (j in seq_len(nrow(rows))) {
      routes <- frontier(rows$parent[[j]])
      for (ancestor in names(routes)) {
        route <- routes[[ancestor]]
        answer <- choose_route(answer, ancestor, list(ids = c(route$ids, id),
          relations = c(route$relations, rows$relationship[[j]])
        ))
      }
    }
    rm(list = id, envir = visiting)
    assign(id, answer, memo)
    answer
  }
  records <- list()
  index <- 0L
  for (child in visible_ids) {
    routes <- list()
    rows <- parent_rows[[child]]
    if (!is.null(rows)) for (j in seq_len(nrow(rows))) {
      candidates <- frontier(rows$parent[[j]])
      for (ancestor in names(candidates)) {
        route <- candidates[[ancestor]]
        routes <- choose_route(routes, ancestor, list(ids = c(route$ids, child),
          relations = c(route$relations, rows$relationship[[j]])
        ))
      }
    }
    for (parent in names(routes)) {
      route <- routes[[parent]]
      hops <- length(route$ids) - 1L
      hidden <- if (hops > 1L) route$ids[2L:hops] else character()
      if (any(hidden %in% visible_ids)) stop("A compressed edge crosses a visible term.")
      index <- index + 1L
      records[[index]] <- data.frame(parent_ont_id = parent, child_ont_id = child,
        edge_type = if (hops == 1L) "direct" else "via_nonsignificant_ancestors",
        line_style = if (hops == 1L && parent %in% significant_ids &&
          child %in% significant_ids) "solid" else "dashed",
        ontology_hops = hops, n_hidden_intermediates = length(hidden),
        hidden_ont_ids = paste(hidden, collapse = ";"),
        one_shortest_path_ont_ids = paste(route$ids, collapse = ";"),
        one_shortest_path_relationships = paste(route$relations, collapse = ";"),
        structural_root_link = !parent %in% significant_ids, stringsAsFactors = FALSE
      )
    }
  }
  if (!length(records)) return(data.frame(
    parent_ont_id = character(), child_ont_id = character(), edge_type = character(),
    line_style = character(), ontology_hops = integer(), n_hidden_intermediates = integer(),
    hidden_ont_ids = character(), one_shortest_path_ont_ids = character(),
    one_shortest_path_relationships = character(), structural_root_link = logical()
  ))
  do.call(rbind, records)
}
write_dag_html <- function(nodes, edges, file, title, colour_limit, size_limit, scope_note
) {
  payload <- list(title = title, note = scope_note, colourLimit = colour_limit,
    sizeLimit = size_limit, nodes = nodes, edges = edges
  )
  payload_json <- jsonlite::toJSON(payload, dataframe = "rows", auto_unbox = TRUE, na = "null",
    null = "null", digits = 12
  )
  payload_json <- gsub("<", "\\u003c", payload_json, fixed = TRUE)
  template <- r"---(<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>pathway significant-term DAG</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f6f8fb;color:#172536;font:14px system-ui,-apple-system,sans-serif}header{padding:17px 22px 12px;background:white;border-bottom:1px solid #dce2eb}h1{font-size:21px;margin:0 0 5px;line-height:1.25}#note{color:#526176;font-size:12px;max-width:1350px;white-space:pre-wrap}.toolbar{display:flex;flex-wrap:wrap;gap:7px;align-items:center;padding:11px 18px;background:#fff;border-bottom:1px solid #dce2eb}input{width:min(370px,65vw);padding:8px;border:1px solid #bbc7d4;border-radius:5px;font:inherit}button{border:1px solid #bbc7d4;border-radius:5px;background:#fff;padding:8px 11px;color:#21364e;cursor:pointer}button:hover{background:#edf3fa}button:focus-visible,input:focus-visible{outline:2px solid #3b79b4;outline-offset:2px}.layout{display:grid;grid-template-columns:minmax(0,1fr) 320px;height:calc(100vh - 182px);min-height:470px}#view{position:relative;overflow:hidden;background:white;touch-action:none}canvas{display:block;width:100%;height:100%;cursor:grab}canvas.dragging{cursor:grabbing}aside{padding:15px 16px;border-left:1px solid #dce2eb;overflow:auto;background:#fcfdff}h2{font-size:15px;margin:0 0 10px}#details{font-size:12px;white-space:pre-wrap;line-height:1.5;overflow-wrap:anywhere;margin-bottom:20px}.legend{font-size:12px;line-height:1.5;color:#445268}.gradient{height:13px;border:1px solid #ccd4df;background:linear-gradient(to right,#2166ac,#fff,#b2182b);margin-top:7px}.range{display:flex;justify-content:space-between;font-size:11px}.linekey{display:inline-block;width:31px;border-top:2px solid #68798c;margin-right:8px;vertical-align:middle}.dashed{border-top-style:dashed}.rootkey{display:inline-block;background:#b8c1cb;width:9px;height:9px;margin-right:9px}.hint{position:absolute;bottom:10px;left:12px;padding:5px 8px;background:#ffffffdc;color:#4c5d72;border-radius:4px;font-size:11px;pointer-events:none}#tooltip{position:absolute;display:none;max-width:330px;pointer-events:none;white-space:pre-wrap;background:#12283eef;color:white;border-radius:5px;padding:9px 11px;font-size:12px;line-height:1.4;box-shadow:0 3px 15px #0003}#status{font-size:12px;color:#526176;margin-left:6px}#sizes{display:flex;align-items:end;gap:17px;min-height:42px;margin:8px 0}.sizeitem{display:flex;flex-direction:column;align-items:center;gap:2px;font-size:10px}.circlekey{display:block;border-radius:100%;border:1px solid #4d637a;background:#d6e3f1}p{margin:8px 0}.small{font-size:11px;color:#607086}@media(max-width:850px){.layout{grid-template-columns:minmax(0,1fr);height:auto}#view{height:65vh;min-height:430px}aside{border-left:0;border-top:1px solid #dce2eb}.toolbar{padding:9px}.hint{max-width:70%}}
</style></head><body>
<header><h1 id="title"></h1><div id="note"></div></header>
<div class="toolbar"><input id="search" type="search" placeholder="Find pathway ID or term name" aria-label="Find pathway ID or term name"><button id="find">Find</button><button id="fit">Fit all</button><button id="plus" aria-label="Zoom in">+</button><button id="minus" aria-label="Zoom out">−</button><button id="clear">Clear selection</button><button id="labels" aria-pressed="false">Labels: auto</button><button id="download">Download PNG view</button><span id="status" role="status"></span></div>
<div class="layout"><div id="view"><canvas id="graph" tabindex="0" aria-label="pathway hierarchy graph; use search to select terms, arrow keys to pan and plus or minus to zoom"></canvas><div id="tooltip"></div><div class="hint">Scroll to zoom · drag to pan · click a term or link · double-click to fit · arrows show broader → narrower</div></div>
<aside><h2>Selection</h2><div id="details">Choose a node or link to inspect its evidence or ontology path.</div><div class="legend"><h2>How to read this graph</h2><div>Node colour: mean NES</div><div class="gradient"></div><div class="range"><span id="low"></span><span>0</span><span id="high"></span></div><p>Mean NES includes significant cell populations only. Positive and negative values can cancel; inspect their counts in the selection panel.</p><p>Node area: number of significant cell populations</p><div id="sizes"></div><p>All significant nodes have count 1 in a single-cell-type graph.</p><p><span class="linekey"></span>Direct parent/subpathway connection</p><p><span class="linekey dashed"></span>Connection through hidden non-significant ancestors, or a structural root connection</p><p><span class="rootkey"></span>Grey square: synthetic all-pathway root used only as an ontology anchor if it is not significant.</p><p>Layers use the longest root-to-term path in the full ontology. Root depth = 0. Terms can have several parents.</p><p class="small">Every significant mapped term is present. Search and zoom expose dense regions. This file is self-contained and works offline.</p></div></aside></div>
<script id="dag-data" type="application/json">__DAG_PAYLOAD__</script>
<script>
(() => {
'use strict';
const D=JSON.parse(document.getElementById('dag-data').textContent), nodes=D.nodes||[], rawEdges=D.edges||[];
document.getElementById('title').textContent=D.title;document.title=D.title;
document.getElementById('note').textContent=D.note;
const cv=document.getElementById('graph'),view=document.getElementById('view'),ctx=cv.getContext('2d'),tooltip=document.getElementById('tooltip'),detail=document.getElementById('details'),status=document.getElementById('status');
const lim=Math.max(1e-8,+D.colourLimit||1),sizeLim=Math.max(1,+D.sizeLimit||1);
document.getElementById('low').textContent=String(-lim.toFixed(2));document.getElementById('high').textContent=lim.toFixed(2);
const legendCounts=[...new Set([1,Math.max(1,Math.round(sizeLim/2)),sizeLim])];
legendCounts.forEach(n=>{const item=document.createElement('div');item.className='sizeitem';const dot=document.createElement('span');dot.className='circlekey';const diam=24*Math.sqrt(n/sizeLim);dot.style.width=diam+'px';dot.style.height=diam+'px';const lab=document.createElement('span');lab.textContent=String(n);item.append(dot,lab);document.getElementById('sizes').append(item);});
const byId=new Map(nodes.map(n=>[n.ont_id,n]));
const depthCounts=new Map();nodes.forEach(n=>depthCounts.set(+n.depth_max,(depthCounts.get(+n.depth_max)||0)+1));
const xs=nodes.map(n=>+n.x||0),ys=nodes.map(n=>+n.y||0),minX=Math.min(...xs,0),maxX=Math.max(...xs,1),maxY=Math.max(...ys,0),minY=Math.min(...ys,0);
const worldWidth=Math.max(1700,Math.max(1,...depthCounts.values())*24),worldHeight=Math.max(550,(maxY-minY)*105);
nodes.forEach(n=>{n.wx=80+((+n.x||0)-minX)/Math.max(1,maxX-minX)*worldWidth;n.wy=65+(maxY-(+n.y||0))/Math.max(1,maxY-minY)*worldHeight;});
const edges=rawEdges.map(e=>({...e,a:byId.get(e.parent_ont_id),b:byId.get(e.child_ont_id)})).filter(e=>e.a&&e.b);
const adjacent=new Map(nodes.map(n=>[n.ont_id,new Set()]));edges.forEach(e=>{adjacent.get(e.a.ont_id).add(e.b.ont_id);adjacent.get(e.b.ont_id).add(e.a.ont_id);});
const sigCount=nodes.filter(n=>n.is_significant).length;
let width=1,height=1,k=1,tx=0,ty=0,selected=null,selectedEdge=null,hover=null,searchMatches=new Set(),allLabels=false,drag=null,needsDraw=false;
function num(v,d=3){return v==null||!Number.isFinite(+v)?'NA':(+v).toPrecision(d);}
function nesColour(v){if(v==null||!Number.isFinite(+v))return '#b8c1cb';const z=Math.max(-1,Math.min(1,+v/lim)),t=Math.abs(z),a=[255,255,255],b=z<0?[33,102,172]:[178,24,43];return 'rgb('+a.map((x,i)=>Math.round(x+(b[i]-x)*t)).join(',')+')';}
function radius(n){return n.is_significant?12*Math.sqrt(Math.max(0,+n.n_significant_cell_types)/sizeLim)*Math.max(.35,Math.min(2.5,k)):3*Math.max(.65,Math.min(2,k));}
function screen(n){return [n.wx*k+tx,n.wy*k+ty];}
function schedule(){if(!needsDraw){needsDraw=true;requestAnimationFrame(()=>{needsDraw=false;draw();});}}
function fit(targetNodes=nodes){if(!targetNodes.length)return;const x=targetNodes.map(n=>n.wx),y=targetNodes.map(n=>n.wy),loX=Math.min(...x),hiX=Math.max(...x),loY=Math.min(...y),hiY=Math.max(...y);k=Math.min((width-95)/Math.max(160,hiX-loX),(height-75)/Math.max(160,hiY-loY),3);k=Math.max(.015,k);tx=width/2-(hiX+loX)/2*k;ty=height/2-(hiY+loY)/2*k;schedule();}
function zoom(f,cx=width/2,cy=height/2){const next=Math.max(.012,Math.min(9,k*f));tx=cx-(cx-tx)*next/k;ty=cy-(cy-ty)*next/k;k=next;schedule();}
function neighbours(){const s=new Set();if(selected){s.add(selected.ont_id);adjacent.get(selected.ont_id).forEach(id=>s.add(id));}return s;}
function edgePath(e){const [ax,ay]=screen(e.a),[bx,by]=screen(e.b);return {ax,ay,bx,by};}
function draw(){
 ctx.clearRect(0,0,width,height);ctx.fillStyle='#fff';ctx.fillRect(0,0,width,height);
 const near=neighbours(),active=!!selected||!!selectedEdge;
 ctx.font='10px system-ui';ctx.textAlign='left';
 const layers=new Map();nodes.forEach(n=>{if(!layers.has(+n.depth_max))layers.set(+n.depth_max,n);});
 [...layers].sort((a,b)=>a[0]-b[0]).forEach(([depth,n])=>{const y=screen(n)[1];if(y<0||y>height)return;ctx.strokeStyle='#edf0f5';ctx.lineWidth=1;ctx.setLineDash([]);ctx.beginPath();ctx.moveTo(0,y);ctx.lineTo(width,y);ctx.stroke();ctx.fillStyle='#6c7d92';ctx.fillText('Depth '+depth,7,Math.max(11,y-5));});
 for(const e of edges){const p=edgePath(e);if(Math.max(p.ax,p.bx)<0||Math.min(p.ax,p.bx)>width||Math.max(p.ay,p.by)<0||Math.min(p.ay,p.by)>height)continue;const isActive=e===selectedEdge||(selected&&(e.a===selected||e.b===selected));ctx.globalAlpha=active?(isActive?.85:.045):.22;ctx.strokeStyle=isActive?'#263e59':'#6f8094';ctx.lineWidth=isActive?1.8:.65;ctx.setLineDash(e.line_style==='dashed'?[5,4]:[]);ctx.beginPath();ctx.moveTo(p.ax,p.ay);ctx.lineTo(p.bx,p.by);ctx.stroke();if(isActive||k>.65){const dx=p.bx-p.ax,dy=p.by-p.ay,len=Math.hypot(dx,dy);if(len>13){const r=radius(e.b)+2,bx=p.bx-dx/len*r,by=p.by-dy/len*r;ctx.setLineDash([]);ctx.fillStyle=ctx.strokeStyle;ctx.beginPath();ctx.moveTo(bx,by);ctx.lineTo(bx-dx/len*6-dy/len*3,by-dy/len*6+dx/len*3);ctx.lineTo(bx-dx/len*6+dy/len*3,by-dy/len*6-dx/len*3);ctx.closePath();ctx.fill();}}}
 ctx.setLineDash([]);
 for(const n of nodes){const [x,y]=screen(n),r=radius(n);if(x<-30||x>width+30||y<-30||y>height+30)continue;ctx.globalAlpha=active?(selectedEdge?(n===selectedEdge.a||n===selectedEdge.b?1:.19):(near.has(n.ont_id)?1:.19)):1;ctx.fillStyle=nesColour(n.mean_NES);ctx.strokeStyle=searchMatches.has(n.ont_id)?'#00a67d':n===selected?'#071c35':'#364e67';ctx.lineWidth=searchMatches.has(n.ont_id)||n===selected?2.3:.65;ctx.beginPath();if(n.is_significant)ctx.arc(x,y,Math.max(.15,r),0,Math.PI*2);else ctx.rect(x-r,y-r,r*2,r*2);ctx.fill();ctx.stroke();if(allLabels||n===selected||searchMatches.has(n.ont_id)||(k>1.3&&nodes.length<450)){ctx.font=(n===selected?'bold ':'')+'11px system-ui';ctx.fillStyle='#1b3048';ctx.textAlign='left';const label=n.ont_id+' '+n.ont_term;ctx.fillText(label.length>95?label.slice(0,92)+'…':label,x+r+4,y+3);}}
 ctx.globalAlpha=1;status.textContent=sigCount.toLocaleString()+' significant nodes · '+edges.length.toLocaleString()+' links · '+Math.round(k*100)+'% zoom'+(searchMatches.size?' · '+searchMatches.size+' matches':'');
}
function nodeAt(x,y){let best=null,dist=Infinity;for(const n of nodes){const [sx,sy]=screen(n),d=Math.hypot(x-sx,y-sy);if(d<=Math.max(5,radius(n)+2)&&d<dist){best=n;dist=d;}}return best;}
function edgeAt(x,y){let best=null,dist=6;for(const e of edges){const p=edgePath(e),dx=p.bx-p.ax,dy=p.by-p.ay,ll=dx*dx+dy*dy;if(ll===0)continue;const t=Math.max(0,Math.min(1,((x-p.ax)*dx+(y-p.ay)*dy)/ll));if(t<.025||t>.975)continue;const d=Math.hypot(x-p.ax-t*dx,y-p.ay-t*dy);if(d<dist){dist=d;best=e;}}return best;}
function nodeText(n){if(!n.is_significant)return n.ont_id+' — '+n.ont_term+'\nStructural root anchor; no significance or NES assigned.\nFull-ontology depth: '+n.depth_max;return n.ont_id+' — '+n.ont_term+'\n\nMean NES: '+num(n.mean_NES)+'\nSignificant cell populations: '+n.n_significant_cell_types+'\nPositive / negative NES cells: '+n.n_positive_cells+' / '+n.n_negative_cells+'\nMean |NES|: '+num(n.mean_abs_NES)+'\nNES range: '+num(n.min_NES)+' to '+num(n.max_NES)+'\nBest source FDR: '+num(n.best_q)+'\nOntology depth min / max: '+n.depth_min+' / '+n.depth_max+'\n\nSignificant populations:\n'+String(n.significant_cell_types||'').split(';').join('\n');}
function edgeText(e){return (e.line_style==='solid'?'Solid direct ontology link':'Dashed ontology connection')+'\n'+e.a.ont_id+' → '+e.b.ont_id+'\n\nOntology edges in witness path: '+e.ontology_hops+'\nPath (broader → narrower):\n'+String(e.one_shortest_path_ont_ids).split(';').join(' → ')+'\n\nRelationships in path:\n'+String(e.one_shortest_path_relationships).split(';').join(' → ')+(e.hidden_ont_ids?'\n\nHidden, non-significant intermediate terms:\n'+String(e.hidden_ont_ids).split(';').join('\n'):'')+(e.structural_root_link?'\n\nThe parent is a structural root anchor.':'')+'\n\nThe exported edge table retains one shortest valid witness path per endpoint pair.';}
function choose(n,e){selected=n||null;selectedEdge=e||null;detail.textContent=n?nodeText(n):e?edgeText(e):'Choose a node or link to inspect its evidence or ontology path.';schedule();}
cv.addEventListener('pointerdown',ev=>{const r=cv.getBoundingClientRect();drag={x:ev.clientX-r.left,y:ev.clientY-r.top,tx,ty,moved:false};cv.setPointerCapture(ev.pointerId);cv.classList.add('dragging');tooltip.style.display='none';});
cv.addEventListener('pointermove',ev=>{const r=cv.getBoundingClientRect(),x=ev.clientX-r.left,y=ev.clientY-r.top;if(drag){if(Math.hypot(x-drag.x,y-drag.y)>3)drag.moved=true;tx=drag.tx+x-drag.x;ty=drag.ty+y-drag.y;schedule();return;}const n=nodeAt(x,y),e=n?null:edgeAt(x,y);hover=n||e;if(!hover){tooltip.style.display='none';return;}tooltip.textContent=n?(n.ont_id+' — '+n.ont_term+'\n'+(n.is_significant?'Mean NES '+num(n.mean_NES)+' · '+n.n_significant_cell_types+' significant cell populations':'Structural pathway root anchor')+'\nClick for details'):(e.line_style==='solid'?'Direct pathway edge':'Dashed connection')+' · '+e.ontology_hops+' ontology edges\n'+e.a.ont_id+' → '+e.b.ont_id+'\nClick for hidden path';tooltip.style.display='block';tooltip.style.left=Math.min(x+12,Math.max(5,width-345))+'px';tooltip.style.top=Math.min(y+12,height-tooltip.offsetHeight-8)+'px';});
cv.addEventListener('pointerup',ev=>{if(drag&&!drag.moved){const r=cv.getBoundingClientRect(),x=ev.clientX-r.left,y=ev.clientY-r.top,n=nodeAt(x,y);choose(n,n?null:edgeAt(x,y));}drag=null;cv.classList.remove('dragging');});
cv.addEventListener('pointercancel',()=>{drag=null;cv.classList.remove('dragging');});
cv.addEventListener('pointerleave',()=>{tooltip.style.display='none';});
cv.addEventListener('wheel',ev=>{ev.preventDefault();const r=cv.getBoundingClientRect();zoom(Math.exp(-ev.deltaY*.0015),ev.clientX-r.left,ev.clientY-r.top);},{passive:false});
cv.addEventListener('dblclick',()=>fit());
cv.addEventListener('keydown',ev=>{if(['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','+','-','=','Escape'].includes(ev.key))ev.preventDefault();if(ev.key==='ArrowLeft')tx+=45;if(ev.key==='ArrowRight')tx-=45;if(ev.key==='ArrowUp')ty+=45;if(ev.key==='ArrowDown')ty-=45;if(ev.key==='+'||ev.key==='=')zoom(1.35);if(ev.key==='-')zoom(1/1.35);if(ev.key==='Escape')choose(null,null);schedule();});
function find(){const q=document.getElementById('search').value.trim().toLowerCase();searchMatches=new Set();if(!q){choose(null,null);schedule();return;}const matches=nodes.filter(n=>(n.ont_id+' '+n.ont_term).toLowerCase().includes(q));matches.forEach(n=>searchMatches.add(n.ont_id));if(matches.length===1){choose(matches[0],null);fit([matches[0],...[...adjacent.get(matches[0].ont_id)].map(id=>byId.get(id))]);}else if(matches.length){choose(null,null);fit(matches);detail.textContent=matches.length+' matching terms.\n\n'+matches.slice(0,80).map(n=>n.ont_id+' — '+n.ont_term).join('\n')+(matches.length>80?'\n…':'');}else{detail.textContent='No matching pathway ID or term name.';}schedule();}
document.getElementById('find').onclick=find;document.getElementById('search').addEventListener('keydown',ev=>{if(ev.key==='Enter')find();});
document.getElementById('fit').onclick=()=>fit();document.getElementById('plus').onclick=()=>zoom(1.4);document.getElementById('minus').onclick=()=>zoom(1/1.4);
document.getElementById('clear').onclick=()=>{searchMatches.clear();document.getElementById('search').value='';choose(null,null);};
document.getElementById('labels').onclick=ev=>{allLabels=!allLabels;ev.currentTarget.textContent=allLabels?'Labels: all':'Labels: auto';ev.currentTarget.setAttribute('aria-pressed',String(allLabels));schedule();};
document.getElementById('download').onclick=()=>{draw();const a=document.createElement('a');a.download='ONT_DAG_view.png';a.href=cv.toDataURL('image/png');a.click();};
function resize(){const bounds=view.getBoundingClientRect();width=Math.max(1,bounds.width);height=Math.max(1,bounds.height);const ratio=window.devicePixelRatio||1;cv.width=Math.round(width*ratio);cv.height=Math.round(height*ratio);ctx.setTransform(ratio,0,0,ratio,0,0);schedule();}
new ResizeObserver(resize).observe(view);resize();fit();
})();
</script></body></html>)---"
  marker <- "__DAG_PAYLOAD__"
  marker_position <- regexpr(marker, template, fixed = TRUE)[[1]]
  before <- substr(template, 1L, marker_position - 1L)
  after <- substr(template, marker_position + nchar(marker), nchar(template))
  writeLines(paste0(before, payload_json, after), con = file, useBytes = TRUE)
  invisible(file)
}
map_dag_pathways <- function(input, ontology, mapping_file, db) {
io <- database_io(db)
path <- io$path
read_csv <- io$read
write_csv <- io$write
extract_ont <- function(x) extract_ids(x, db)
normalise_ont_name <- function(x) normalise_pathway_name(x, db)
  pathways <- sort(unique(input$pathway))
  exact <- data.frame(pathway = character(), ont_id = character())
  input_id_columns <- intersect(c("ont_id", "REACTOME_ID", "gs_exact_source"), names(input))
  if (length(input_id_columns)) for (column in input_id_columns) {
    exact <- dplyr::bind_rows(exact, data.frame(
      pathway = input$pathway, ont_id = extract_ont(input[[column]])
    ))
  }
  embedded <- split(exact$ont_id, exact$pathway)
  supplied <- list()
  if (!is.na(mapping_file)) {
    if (!file.exists(mapping_file)) stop("Mapping file does not exist: ", mapping_file)
    table <- read_csv(mapping_file, show_col_types = FALSE, progress = FALSE)
    path_col <- intersect(c("pathway", "gs_name"), names(table))[1L]
    id_col <- intersect(c("ont_id", "gs_exact_source", "REACTOME_ID"), names(table))[1L]
    if (is.na(path_col) || is.na(id_col)) {
      stop("Mapping file needs pathway/gs_name and ont_id/gs_exact_source columns.")
    }
    map_ids <- extract_ont(table[[id_col]])
    if ("matched_ont_ids" %in% names(table)) {
      problematic <- if ("n_ont_matches" %in% names(table)) {
        !is.na(table$n_ont_matches) & table$n_ont_matches > 1L
      } else rep(FALSE, nrow(table))
      for (i in which(problematic)) {
        ids <- unlist(strsplit(as.character(table$matched_ont_ids[[i]]), ";", fixed = TRUE))
        exact <- dplyr::bind_rows(exact, data.frame(
          pathway = as.character(table[[path_col]][[i]]), ont_id = extract_ont(ids)
        ))
      }
    }
    supplied <- split(map_ids, as.character(table[[path_col]]))
  }
  name_lookup <- split(ontology$terms$ont_id, normalise_ont_name(ontology$terms$ont_term))
  records <- lapply(pathways, function(pathway) {
    embedded_ids <- unique(stats::na.omit(c(embedded[[pathway]], exact$ont_id[exact$pathway == pathway])))
    supplied_ids <- unique(stats::na.omit(supplied[[pathway]]))
    literal_id <- extract_ont(pathway)
    if (!is.na(literal_id)) embedded_ids <- unique(c(embedded_ids, literal_id))
    if (length(embedded_ids)) {
      ids <- embedded_ids
      method <- "embedded_or_literal_ONT_ID"
    } else if (length(supplied_ids)) {
      ids <- supplied_ids
      method <- "supplied_mapping"
    } else {
      ids <- unique(name_lookup[[pathway]])
      if (!length(ids)) ids <- unique(name_lookup[[normalise_ont_name(pathway)]])
      method <- "normalised_ONT_db_term_name"
    }
    ids <- sort(unique(ids[!is.na(ids)]))
    status <- if (!length(ids)) "unmapped" else if (length(ids) > 1L) {
      "ambiguous"
    } else if (!ids %in% ontology$terms$ont_id) "invalid_or_non_human_pathway" else "mapped"
    data.frame(pathway = pathway, ont_id = if (length(ids) == 1L) ids else NA_character_,
      n_ont_matches = length(ids), matched_ont_ids = paste(ids, collapse = ";"),
      mapping_method = method, mapping_status = status)
  })
  dplyr::bind_rows(records) |>
    dplyr::left_join(ontology$terms, by = "ont_id") |>
    dplyr::left_join(ontology$depths, by = "ont_id") |>
    dplyr::mutate(mapping_status = dplyr::if_else(mapping_status == "mapped" & !is.finite(depth_max),
      "unreachable_from_ONT_root", mapping_status
    ))
}
summarise_nodes <- function(evidence, ontology, scope) {
  evidence |>
    dplyr::group_by(ont_id) |>
    dplyr::summarise(mean_NES = mean(NES), mean_abs_NES = mean(abs(NES)),
      min_NES = min(NES), max_NES = max(NES), sd_NES = if (dplyr::n() > 1L) stats::sd(NES) else NA_real_,
      n_significant_cell_types = dplyr::n_distinct(cell_type),
      n_positive_cells = sum(NES > 0), n_negative_cells = sum(NES < 0), best_q = min(evidence_q),
      significant_cell_types = collapse_values(cell_type),
      significant_pathway_labels = collapse_values(pathway), .groups = "drop"
    ) |>
    dplyr::mutate(positive_fraction = n_positive_cells / n_significant_cell_types,
      mixed_direction = n_positive_cells > 0L & n_negative_cells > 0L, is_significant = TRUE,
      scope_id = scope$id, scope_label = scope$label, scope_type = scope$type,
      n_scope_cell_types_in_significant_input = length(scope$cells)
    ) |>
    dplyr::left_join(ontology$terms, by = "ont_id") |>
    dplyr::left_join(ontology$depths, by = "ont_id") |>
    dplyr::arrange(ont_id)
}
layout_nodes <- function(nodes, edges) {
  if (!nrow(nodes)) return(nodes)
  graph <- igraph::graph_from_data_frame(edges[, c("parent_ont_id", "child_ont_id")], directed = TRUE,
    vertices = data.frame(name = nodes$ont_id)
  )
  if (!igraph::is_dag(graph)) stop("Compressed display graph is not a DAG.")
  if (nrow(edges)) {
    parent_depth <- nodes$depth_max[match(edges$parent_ont_id, nodes$ont_id)]
    child_depth <- nodes$depth_max[match(edges$child_ont_id, nodes$ont_id)]
    if (any(parent_depth >= child_depth)) stop("An ontology edge violates maximum-depth ordering.")
  }
  if (nrow(nodes) < 2L || nrow(edges) == 0L) {
    nodes$x <- seq_len(nrow(nodes))
  } else {
    positions <- tryCatch(
      igraph::layout_with_sugiyama(graph, layers = nodes$depth_max, maxiter = 60L)$layout,
      error = function(e) {
        warning("Sugiyama ordering failed; using deterministic per-depth ordering: ", conditionMessage(e))
        NULL
      }
    )
    nodes$x <- if (is.null(positions)) {
      ave(seq_len(nrow(nodes)), nodes$depth_max, FUN = seq_along)
    } else positions[, 1L]
  }
  nodes$y <- -nodes$depth_max
  nodes
}
write_static_dag <- function(nodes, edges, directory, title, colour_limit,
                             size_limit, label_top, scope_note) {
  plot_edges <- edges |>
    dplyr::left_join(nodes |> dplyr::select(parent_ont_id = ont_id, x, y), by = "parent_ont_id") |>
    dplyr::left_join(nodes |> dplyr::select(child_ont_id = ont_id, xend = x, yend = y), by = "child_ont_id")
  labelled <- nodes |>
    dplyr::filter(is_significant) |>
    dplyr::arrange(best_q, dplyr::desc(n_significant_cell_types), dplyr::desc(abs(mean_NES)))
  labelled <- if (is.infinite(label_top)) labelled else utils::head(labelled, label_top)
  labelled$plot_label <- paste0(labelled$ont_id, " ",
    vapply(labelled$ont_term, function(x) paste(strwrap(x, 32), collapse = "\n"), character(1)))
  depths <- seq.int(min(nodes$depth_max), max(nodes$depth_max))
  p <- ggplot2::ggplot() + ggplot2::geom_hline(yintercept = -depths, colour = "#e7e9ec", linewidth = 0.25) +
    ggplot2::geom_segment(data = plot_edges,
      ggplot2::aes(x = x, y = y, xend = xend, yend = yend, linetype = line_style),
      colour = "#667585", alpha = 0.24, linewidth = 0.23,
      arrow = grid::arrow(length = grid::unit(0.035, "inches"), type = "closed")) +
    ggplot2::geom_point(data = nodes |> dplyr::filter(is_significant),
      ggplot2::aes(x = x, y = y, fill = mean_NES, size = n_significant_cell_types),
      shape = 21, colour = "#303945", stroke = 0.16, alpha = 0.94) +
    ggplot2::geom_point(data = nodes |> dplyr::filter(!is_significant),
      ggplot2::aes(x = x, y = y), shape = 22, size = 2.6, fill = "#c6ccd3", colour = "#536171") +
    ggplot2::geom_text(data = labelled, ggplot2::aes(x = x, y = y, label = plot_label),
      size = 1.6, vjust = -0.7, lineheight = 0.9, check_overlap = TRUE) +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "#FFFFFF", high = "#B2182B",
      midpoint = 0, limits = c(-colour_limit, colour_limit), name = "Mean NES\n(significant cells)") +
    ggplot2::scale_size_area(max_size = 6.5, limits = c(0, size_limit),
      breaks = unique(c(1, pretty(c(1, size_limit), n = 4))), name = "Significant\ncell types") +
    ggplot2::scale_linetype_manual(values = c(solid = "solid", dashed = "dashed"),
      breaks = c("solid", "dashed"), labels = c("Direct pathway edge", "Hidden ancestors / root link"),
      name = "Connection") + ggplot2::scale_y_continuous(breaks = -depths, labels = depths,
      expand = ggplot2::expansion(mult = c(0.05, 0.08))) +
    ggplot2::scale_x_continuous(breaks = NULL, expand = ggplot2::expansion(mult = 0.025)) +
    ggplot2::labs(title = title,
      subtitle = sprintf("%s significant pathway terms; %s displayed connections. %s",
        sum(nodes$is_significant), nrow(edges), scope_note),
      x = NULL, y = "Full pathway depth (longest root path)", caption = paste(
        "All mapped significant terms are plotted; static labels are limited for legibility.",
        "Use DAG.html to search, zoom and inspect every term and connection.",
        "Arrows run broader to narrower. Grey square: structural pathway root; no NES assigned.",
        "White can reflect opposing NES values across cells; inspect positive/negative counts."
      )) + ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold"),
      plot.caption = ggplot2::element_text(size = 7, hjust = 0),
      axis.text.y = ggplot2::element_text(size = 8), legend.position = "bottom")
  width <- 25
  height <- max(12, min(23, 5 + length(depths) * 0.58))
  ggplot2::ggsave(file.path(directory, "DAG.pdf"), plot = p,
    device = grDevices::pdf, width = width, height = height, limitsize = FALSE,
    bg = "white", useDingbats = FALSE)
  ggplot2::ggsave(file.path(directory, "DAG.svg"), plot = p,
    device = svglite::svglite, width = width, height = height, limitsize = FALSE, bg = "white")
  invisible(p)
}
write_graph_index <- function(manifest, output_root) {
  escape_html <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    gsub('"', "&quot;", x, fixed = TRUE)
  }
  rows <- vapply(seq_len(nrow(manifest)), function(i) {
    row <- manifest[i, ]
    relative <- substring(row$html, nchar(output_root) + 2L)
    label <- escape_html(row$scope_label)
    if (grepl("^completed", row$status)) {
      label <- paste0('<a href="', escape_html(relative), '">', label, '</a>')
    }
    paste0("<tr><td>", escape_html(row$comparison), "</td><td>",
      escape_html(row$scope_type), "</td><td>", label, "</td><td>",
      row$n_significant_ONT_terms, "</td><td>", escape_html(row$status),
      "</td><td>", escape_html(row$missing_cell_types_in_significant_input), "</td></tr>")
  }, character(1))
  writeLines(c(
    '<!doctype html><html lang="en"><meta charset="utf-8"><title>Significant pathway DAGs</title>',
    '<style>body{font:14px system-ui;color:#243447;max-width:1500px;margin:35px auto;padding:0 22px}table{border-collapse:collapse;width:100%}td,th{text-align:left;padding:9px;border-bottom:1px solid #dce3e9}th{background:#eef3f7}a{color:#17639b}p{line-height:1.6}</style>',
    '<h1>Significant pathway Biological Process DAGs</h1>',
    '<p>Open a scope below. Every mapped significant term is included. Colour is mean NES across significant cell populations; node area is their count. Layers show maximum full-ontology depth. Dashed links pass through hidden ancestors or join the structural pathway root. The viewers work offline.</p>',
    '<table><thead><tr><th>Comparison</th><th>Scope</th><th>Graph</th><th>Significant pathway terms</th><th>Status</th><th>Requested populations absent from significant input</th></tr></thead><tbody>',
    rows, '</tbody></table><p>See README.txt and scope_run_manifest.csv for interpretation and audit details.</p></html>'
  ), file.path(output_root, "index.html"), useBytes = TRUE)
}
