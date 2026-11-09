#!/usr/bin/env Rscript
script <- if (sys.nframe() > 0L) sys.frame(1)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(normalizePath(script)), "pathway_helpers.R"))

rollup_scope <- function(config, db) {
  safe_min <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0) NA_real_ else min(x)
  }
  safe_max <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0) NA_real_ else max(x)
  }
  safe_median <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0) NA_real_ else median(x)
  }
  collapse_unique_text <- function(x, separator = ";") {
    x <- as.character(x)
    x <- trimws(x[!is.na(x) & nzchar(trimws(x))])
    x <- sort(unique(x))
    if (length(x) == 0) NA_character_ else paste(x, collapse = separator)
  }
  split_delimited_values <- function(x, separator = ";") {
    x <- as.character(x)
    x <- x[!is.na(x) & nzchar(trimws(x))]
    if (length(x) == 0) return(character())
    values <- unlist(strsplit(x, separator, fixed = TRUE), use.names = FALSE
    )
    values <- trimws(values)
    sort(unique(values[nzchar(values)]))
  }
  collapse_delimited_values <- function(x, separator = ";") {
    values <- split_delimited_values(x, separator = separator)
    if (length(values) == 0) NA_character_ else paste(values, collapse = separator)
  }
  rescale_01 <- function(x) {
    out <- rep(0, length(x))
    ok <- is.finite(x)
    if (!any(ok)) return(out)
    limits <- range(x[ok])
    if (diff(limits) == 0) {
      out[ok] <- 1
    } else {
      out[ok] <- (x[ok] - limits[[1]]) / diff(limits)
    }
    out
  }
  split_gene_string <- function(x) {
    if (length(x) == 0 || is.na(x) || !nzchar(x)) return(character())
    unique(trimws(Filter(nzchar, strsplit(x, ";", fixed = TRUE)[[1]])))
  }
  gene_jaccard <- function(a, b) {
    a <- unique(a)
    b <- unique(b)
    union_n <- length(union(a, b))
    if (union_n == 0) return(NA_real_)
    length(intersect(a, b)) / union_n
  }
  gene_overlap_coefficient <- function(a, b) {
    a <- unique(a)
    b <- unique(b)
    denominator <- min(length(a), length(b))
    if (denominator == 0) return(NA_real_)
    length(intersect(a, b)) / denominator
  }
  first_existing_column <- function(columns, candidates) {
    hit <- candidates[candidates %in% columns]
    if (length(hit) == 0) NA_character_ else hit[[1]]
  }
  one_or_na <- function(x) {
    x <- unique(x[!is.na(x) & nzchar(x)])
    if (length(x) == 1) x else NA_character_
  }
  read_gsea_results <- function(path, label) {
    if (is.na(path) || !file.exists(path)) {
      stop(label, " file does not exist: ", path)
    }
    x <- read_csv(path, show_col_types = FALSE, progress = FALSE, na = c("", "NA", "NaN")
    )
    required <- c("pathway", "collection", "pval", "ES", "NES", "size", "cell_type",
      "case", "reference", "comparison", "leading_edge", config$fdr_column
    )
    missing <- setdiff(required, names(x))
    if (length(missing) > 0) {
      stop(label, " is missing columns: ", paste(missing, collapse = ", "))
    }
    numeric_columns <- intersect(unique(c(
        "pval", "q_value_within_collection_cell_type", "log2err", "ES", "NES",
        "size", "n_ranked_genes", "n_mapped_genes",
        "n_duplicate_symbols_removed", "q_value_across_collections_cell_type",
        "q_value_global", config$fdr_column
      )), names(x)
    )
    x <- x |>
      mutate(across(all_of(numeric_columns), ~ suppressWarnings(as.numeric(.x))),
        leading_edge = ifelse(is.na(leading_edge), "", leading_edge), leading_edge_n = vapply(leading_edge,
          function(z) length(split_gene_string(z)), integer(1)
        ), leading_edge_fraction = ifelse(is.finite(size) & size > 0, leading_edge_n / size, NA_real_
        ), evidence_q = .data[[config$fdr_column]], evidence_pass_row = is.finite(evidence_q) &
          evidence_q <= config$fdr_threshold & is.finite(NES),
        granular_evidence_pass_row = evidence_pass_row & abs(NES) >= config$min_abs_nes &
          leading_edge_n >= config$min_leading_edge_genes & is.finite(leading_edge_fraction) &
          leading_edge_fraction >= config$min_leading_edge_fraction
      )
    identity_columns <- c("pathway", "collection", "cell_type", "case", "reference", "comparison"
    )
    if (any(vapply(x[identity_columns], function(z) any(is.na(z) | trimws(as.character(z)) == ""), logical(1)
    ))) {
      stop(label, " contains missing values in required identity columns")
    }
    duplicate_keys <- x |>
      count(pathway, cell_type, case, reference, comparison, name = "n") |>
      filter(n > 1)
    if (nrow(duplicate_keys) > 0) {
      write_csv(duplicate_keys, path(config$output_dir, paste0(label, "_duplicate_keys.csv"))
      )
      stop(label, " contains duplicate pathway/cell-type/comparison keys")
    }
    x
  }
  io <- database_io(db)
  path <- io$path
  read_csv <- io$read
  write_csv <- io$write
  dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)
  scope_definitions <- pathway_compartments()
  config$analysis_scope_label <- scope_definitions[[config$analysis_scope]]$label
  config$analysis_scope_type <- scope_definitions[[config$analysis_scope]]$type
  uninformative_parent_ids <- db$uninformative
  normalise_msigdb_name <- function(x) normalise_pathway_name(x, db)
  extract_ont_id <- function(x) extract_ids(x, db)
  message("Reading significant pathway results...")
  significant_input <- read_gsea_results(config$significant_file, "significant_results")
  have_full_results <- !is.na(config$all_results_file) && file.exists(config$all_results_file)
  if (have_full_results) {
    message("Reading complete pathway results for full cell-type profiles...")
    all_results <- read_gsea_results(config$all_results_file, "all_results")
    profile_source <- "complete_results"
  } else {
    warning("Complete results were not found. Cell-type profiles will contain only ",
      "significant rows; parent evidence and correlations may be incomplete."
    )
    all_results <- significant_input
    profile_source <- "significant_results_only"
  }
  if (any(is.na(significant_input$collection) |
          toupper(significant_input$collection) != db$collection)) {
    stop("The significant input must contain REACTOME results only")
  }
  if (any(is.na(all_results$collection) | toupper(all_results$collection) != db$collection)) {
    stop("The complete-results input must contain REACTOME results only")
  }
  available_cell_types <- sort(unique(c(as.character(significant_input$cell_type),
    as.character(all_results$cell_type)
  )))
  available_keys <- normalise_cell_type_key(available_cell_types)
  collision_table <- split(available_cell_types, available_keys)
  collision_table <- collision_table[
    vapply(collision_table, function(z) length(unique(z)) > 1L, logical(1))
  ]
  if (length(collision_table) > 0L) {
    stop("Cell-type normalisation is ambiguous for: ", paste(names(collision_table), collapse = ", ")
    )
  }
  available_lookup <- stats::setNames(available_cell_types, available_keys)
  requested_cell_types <- if (identical(config$analysis_scope, "whole_atlas")) {
    available_cell_types
  } else {
    scope_definitions[[config$analysis_scope]]$cell_types
  }
  requested_keys <- normalise_cell_type_key(requested_cell_types)
  matched_cell_types <- unname(available_lookup[requested_keys])
  matched_flags <- !is.na(matched_cell_types)
  included_cell_types <- sort(unique(matched_cell_types[matched_flags]))
  missing_cell_types <- requested_cell_types[!matched_flags]
  if (length(included_cell_types) == 0L) {
    stop("No requested cell populations were found for scope ",
      config$analysis_scope, " (", config$analysis_scope_label, ")"
    )
  }
  scope_membership_audit <- tibble(scope_id = config$analysis_scope,
    scope_label = config$analysis_scope_label, scope_type = config$analysis_scope_type,
    requested_cell_type = requested_cell_types, requested_match_key = requested_keys,
    matched_input_cell_type = ifelse(matched_flags, matched_cell_types, NA_character_
    ), present_in_significant = ifelse(matched_flags,
      matched_cell_types %in% unique(significant_input$cell_type), FALSE
    ), present_in_complete_results = ifelse(matched_flags,
      matched_cell_types %in% unique(all_results$cell_type), FALSE
    ), match_status = ifelse(matched_flags, "matched", "missing")
  )
  write_csv(scope_membership_audit, path(config$output_dir, "scope_cell_type_audit.csv")
  )
  significant_input <- significant_input |>
    filter(normalise_cell_type_key(cell_type) %in%
             normalise_cell_type_key(included_cell_types))
  all_results <- all_results |>
    filter(normalise_cell_type_key(cell_type) %in%
             normalise_cell_type_key(included_cell_types))
  if (nrow(significant_input) == 0L) {
    stop("The scope contains no significant input rows: ",
      config$analysis_scope, " (", config$analysis_scope_label, ")"
    )
  }
  if (nrow(all_results) == 0L) {
    stop("The scope contains no complete-result rows: ",
      config$analysis_scope, " (", config$analysis_scope_label, ")"
    )
  }
  if (length(missing_cell_types) > 0L) {
    warning("Scope ", config$analysis_scope_label,
      " is partial. Requested populations not present in the input: ",
      paste(missing_cell_types, collapse = ", ")
    )
  }
  config$requested_cell_types <- requested_cell_types
  config$included_cell_types <- included_cell_types
  config$missing_cell_types <- missing_cell_types
  config$scope_completeness <- if (length(missing_cell_types) == 0L
  ) "complete" else "partial"
  write_scope_metadata <- function(status, n_candidate_pathways = NA_integer_,
    n_final_unique_terms = NA_integer_, n_final_by_cell_rows = NA_integer_
  ) {
    metadata <- tibble(scope_id = config$analysis_scope, scope_label = config$analysis_scope_label,
      scope_type = config$analysis_scope_type, scope_completeness = config$scope_completeness,
      status = status, requested_cell_types = collapse_manifest_values(config$requested_cell_types
      ), included_cell_types = collapse_manifest_values(config$included_cell_types
      ), missing_cell_types = collapse_manifest_values(config$missing_cell_types
      ), n_requested_cell_types = length(config$requested_cell_types),
      n_included_cell_types = length(config$included_cell_types),
      n_missing_cell_types = length(config$missing_cell_types),
      n_significant_input_rows = nrow(significant_input), n_complete_result_rows = nrow(all_results),
      n_candidate_pathways = n_candidate_pathways, n_final_unique_terms = n_final_unique_terms,
      n_final_by_cell_rows = n_final_by_cell_rows, min_shared_cell_types_for_correlation =
        config$min_shared_cell_types_for_correlation
    )
    write_csv(metadata, path(config$output_dir, "run_scope_metadata.csv")
    )
    invisible(metadata)
  }
  write_scope_metadata("running")
  message("Analysis scope: ", config$analysis_scope_label, " [", config$analysis_scope, "]",
    "\nIncluded cell populations (", length(included_cell_types), "): ",
    paste(included_cell_types, collapse = ", ")
  )
  contrast_table <- bind_rows(significant_input |>
      distinct(case, reference, comparison) |>
      mutate(input = "significant"), all_results |>
      distinct(case, reference, comparison) |>
      mutate(input = "complete")
  ) |>
    distinct(case, reference, comparison)
  if (nrow(contrast_table) != 1) {
    stop("This script expects one case/reference comparison per run, but found ", nrow(contrast_table),
      ". Split the input by comparison and run each comparison separately."
    )
  }
  candidate_pathways <- significant_input |>
    filter(is.finite(evidence_q), evidence_q <= config$fdr_threshold, is.finite(NES)
    ) |>
    distinct(pathway) |>
    pull(pathway)
  if (length(candidate_pathways) == 0) {
    stop("No candidate pathways pass the configured evidence threshold")
  }
  missing_from_complete <- setdiff(candidate_pathways, unique(all_results$pathway))
  if (length(missing_from_complete) > 0) {
    stop(length(missing_from_complete), " candidate pathways are absent from the complete-results file. ",
      "Use matching result files from the same run."
    )
  }
  hierarchy <- load_hierarchy(db, config$resources_dir, config$ontology_rds, compute_ic = TRUE)
  ont_meta <- as_tibble(hierarchy$terms)
  if (db$key != "go") ont_meta <- filter(ont_meta, ont_id != hierarchy$root_id)
  save_hierarchy(hierarchy, config$output_dir, db)
  all_pathways <- tibble(pathway = sort(unique(all_results$pathway)))
  embedded_mapping <- if ("ont_id" %in% names(all_results)) {
    all_results |> transmute(pathway, input_stable_id = extract_ont_id(ont_id)) |> distinct()
  } else {
    all_pathways |> mutate(input_stable_id = NA_character_)
  }
  if (!is.na(config$ont_id_mapping_file) && file.exists(config$ont_id_mapping_file)) {
    message("Using supplied pathway-to-pathway-ID mapping...")
    supplied_map <- read_csv(config$ont_id_mapping_file, show_col_types = FALSE, progress = FALSE
    )
    pathway_column <- first_existing_column(names(supplied_map), c("pathway", "gs_name")
    )
    id_column <- first_existing_column(names(supplied_map), c("ont_id", "gs_exact_source")
    )
    if (is.na(pathway_column) || is.na(id_column)) {
      stop("pathway mapping file must contain pathway/gs_name and ont_id/gs_exact_source"
      )
    }
    raw_mapping <- supplied_map |>
      transmute(pathway = .data[[pathway_column]], ont_id = extract_ont_id(as.character(.data[[id_column]]))
      ) |>
      filter(!is.na(pathway)) |>
      distinct()
    mapping_method <- "supplied_ont_id"
  } else {
    message("No explicit mapping supplied; matching stable IDs and offline pathway names..."
    )
    raw_mapping <- all_pathways |>
      mutate(pathway_key = normalise_msigdb_name(pathway), embedded_id = extract_ont_id(pathway)) |>
      left_join(ont_meta |> select(pathway_key, ont_id), by = "pathway_key") |>
      left_join(embedded_mapping, by = "pathway") |>
      mutate(ont_id = coalesce(input_stable_id, embedded_id, ont_id)) |>
      select(pathway, ont_id)
    mapping_method <- "normalised_term_name"
  }
  pathway_mapping <- all_pathways |>
    left_join(raw_mapping, by = "pathway") |>
    group_by(pathway) |>
    summarise(n_ont_matches = n_distinct(ont_id[!is.na(ont_id)]),
      matched_ont_ids = paste(sort(unique(ont_id[!is.na(ont_id)])), collapse = ";"),
      ont_id = one_or_na(ont_id), .groups = "drop"
    ) |>
    mutate(provisional_mapping_status = case_when(n_ont_matches == 0 ~ "unmapped",
        n_ont_matches == 1 ~ "mapped", TRUE ~ "ambiguous"
      ), mapping_method = mapping_method
    ) |>
    left_join(ont_meta |> select(ont_id, ont_term, ontology), by = "ont_id") |>
    mutate(mapping_status = case_when(provisional_mapping_status == "unmapped" ~ "unmapped",
        provisional_mapping_status == "ambiguous" ~ "ambiguous",
        is.na(ont_term) | is.na(ontology) | ontology != db$ontology ~
          db$invalid_status, TRUE ~ "mapped"
      )
    ) |>
    select(-provisional_mapping_status)
  if (nrow(pathway_mapping) != nrow(all_pathways) || anyDuplicated(pathway_mapping$pathway)
  ) {
    stop("pathway-ID mapping must contain exactly one audit row per pathway")
  }
  write_csv(pathway_mapping, path(config$output_dir, "ont_id_mapping_qc.csv")
  )
  write_csv(pathway_mapping |> filter(mapping_status != "mapped"),
    path(config$output_dir, "unmapped_or_ambiguous_terms.csv")
  )
  candidate_mapping <- pathway_mapping |>
    filter(pathway %in% candidate_pathways)
  mapping_fraction <- mean(candidate_mapping$mapping_status == "mapped")
  omitted_candidate_pathways <- sum(candidate_mapping$mapping_status != "mapped")
  write_csv(candidate_mapping |> filter(mapping_status != "mapped"),
    path(config$output_dir, "candidate_mapping_failures.csv")
  )
  message(sprintf("Mapped %.1f%% of candidate pathways (%d/%d)", 100 * mapping_fraction,
      sum(candidate_mapping$mapping_status == "mapped"), nrow(candidate_mapping)
    )
  )
  if (!is.finite(mapping_fraction) ||
      mapping_fraction < config$minimum_mapping_fraction) {
    stop("pathway-ID mapping coverage is below ", 100 * config$minimum_mapping_fraction,
      "%. Inspect ont_id_mapping_qc.csv and supply an exact mapping containing ",
      "gs_exact_source/pathway IDs from the matching MSigDB release."
    )
  }
  if (omitted_candidate_pathways > 0) {
    warning(omitted_candidate_pathways,
      " significant candidate pathways were excluded because their pathway-ID ",
      "mapping was not unique and current. See candidate_mapping_failures.csv."
    )
  }
  all_results <- all_results |>
    select(-any_of(c("ont_id", "ont_term", "mapping_status", "mapping_method")))
  significant_input <- significant_input |>
    select(-any_of(c("ont_id", "ont_term", "mapping_status", "mapping_method")))
  all_results_mapped <- all_results |>
    left_join(pathway_mapping |>
        select(pathway, ont_id, ont_term, mapping_status, mapping_method), by = "pathway"
    )
  significant_mapped <- significant_input |>
    left_join(pathway_mapping |>
        select(pathway, ont_id, ont_term, mapping_status, mapping_method), by = "pathway"
    )
  candidate_ids <- candidate_mapping |>
    filter(mapping_status == "mapped") |>
    pull(ont_id) |>
    unique() |>
    sort()
  if (length(candidate_ids) > config$max_terms_for_similarity) {
    stop("There are ", length(candidate_ids), " candidate pathway IDs, exceeding max_terms_for_similarity=",
      config$max_terms_for_similarity,
      ". Tighten the evidence filter or increase the limit after checking memory."
    )
  }
  message("Building the pathway parent graph...")
  parent_map <- hierarchy$parent_map
  root_ont_id <- hierarchy$root_id
  ancestor_cache <- new.env(parent = emptyenv())
  depth_cache <- new.env(parent = emptyenv())
  get_ancestors <- function(ont_id, trail = character()) {
    if (exists(ont_id, envir = ancestor_cache, inherits = FALSE)) {
      return(get(ont_id, envir = ancestor_cache, inherits = FALSE))
    }
    if (ont_id %in% trail) {
      stop("Cycle detected in filtered pathway graph at ", ont_id)
    }
    parents <- parent_map[[ont_id]]
    parents <- unique(parents[!is.na(parents)])
    if (length(parents) == 0) {
      answer <- character()
    } else {
      answer <- unique(c(parents, unlist(lapply(parents, get_ancestors, trail = c(trail, ont_id)),
          use.names = FALSE
        )
      ))
    }
    assign(ont_id, answer, envir = ancestor_cache)
    answer
  }
  # Parent removal uses full reachability, not depth or a single parent.
  get_hierarchy_pruning_flags <- function(ont_ids) {
    ids <- sort(unique(ont_ids[!is.na(ont_ids) & nzchar(ont_ids)]))
    if (length(ids) == 0) {
      return(tibble(display_ont_id = character(), hierarchy_parent_removed = logical(),
        retained_descendant_ont_ids = character()
      ))
    }
    strict_descendants <- setNames(
      lapply(ids, function(parent_id) {
        setdiff(ids, parent_id)[
          vapply(setdiff(ids, parent_id), function(child_id) parent_id %in% get_ancestors(child_id),
            logical(1)
          )
        ]
      }), ids
    )
    hierarchy_parent_removed <- lengths(strict_descendants) > 0
    retained_ids <- ids[!hierarchy_parent_removed]
    retained_descendants <- lapply(ids, function(parent_id) {
      retained_ids[
        vapply(retained_ids,
          function(child_id) {
            !identical(parent_id, child_id) & parent_id %in% get_ancestors(child_id)
          }, logical(1)
        )
      ]
    })
    tibble(display_ont_id = ids, hierarchy_parent_removed = unname(hierarchy_parent_removed),
      retained_descendant_ont_ids = vapply(retained_descendants, collapse_unique_text, character(1)
      )
    )
  }
  get_depth_range <- function(ont_id, trail = character()) {
    if (exists(ont_id, envir = depth_cache, inherits = FALSE)) {
      return(get(ont_id, envir = depth_cache, inherits = FALSE))
    }
    if (identical(ont_id, root_ont_id)) {
      answer <- c(min_depth = 0, max_depth = 0)
      assign(ont_id, answer, envir = depth_cache)
      return(answer)
    }
    if (ont_id %in% trail) {
      stop("Cycle detected while calculating pathway depth at ", ont_id)
    }
    parents <- parent_map[[ont_id]]
    parents <- unique(parents[!is.na(parents)])
    if (length(parents) == 0) {
      answer <- c(min_depth = NA_real_, max_depth = NA_real_)
    } else {
      parent_depths <- do.call(rbind, lapply(parents, get_depth_range, trail = c(trail, ont_id))
      )
      valid <- is.finite(parent_depths[, "min_depth"]) & is.finite(parent_depths[, "max_depth"])
      if (!any(valid)) {
        answer <- c(min_depth = NA_real_, max_depth = NA_real_)
      } else {
        answer <- c(min_depth = 1 + min(parent_depths[valid, "min_depth"]),
          max_depth = 1 + max(parent_depths[valid, "max_depth"])
        )
      }
    }
    assign(ont_id, answer, envir = depth_cache)
    answer
  }
  candidate_ancestors <- setNames(lapply(candidate_ids, get_ancestors), candidate_ids
  )
  message("Using hierarchy-derived structural information content...")
  ic_vector <- hierarchy$ic
  candidate_depths <- do.call(rbind, lapply(candidate_ids, get_depth_range))
  candidate_depths <- tibble(ont_id = candidate_ids, min_depth = candidate_depths[, "min_depth"],
    max_depth = candidate_depths[, "max_depth"]
  )
  evidence_rows <- all_results_mapped |>
    filter(ont_id %in% candidate_ids, evidence_pass_row, evidence_q <= config$fdr_threshold
    )
  term_metrics <- all_results_mapped |>
    filter(ont_id %in% candidate_ids) |>
    group_by(ont_id) |>
    summarise(pathway = first(pathway), ont_term = first(ont_term),
      best_q = safe_min(evidence_q[evidence_pass_row]), max_abs_nes = safe_max(abs(NES[evidence_pass_row])),
      median_abs_nes = safe_median(abs(NES[evidence_pass_row])),
      n_tested_cell_types = n_distinct(cell_type[is.finite(NES)]), n_significant_cell_types = n_distinct(
        cell_type[evidence_pass_row & evidence_q <= config$fdr_threshold]
      ), n_positive_significant = n_distinct(
        cell_type[evidence_pass_row & evidence_q <= config$fdr_threshold & NES > 0]
      ), n_negative_significant = n_distinct(
        cell_type[evidence_pass_row & evidence_q <= config$fdr_threshold & NES < 0]
      ), n_granular_evidence_cell_types = n_distinct(cell_type[granular_evidence_pass_row]
      ), max_leading_edge_n = safe_max(leading_edge_n[evidence_pass_row & evidence_q <= config$fdr_threshold]
      ), max_leading_edge_fraction = safe_max(leading_edge_fraction[
          evidence_pass_row & evidence_q <= config$fdr_threshold
        ]
      ), .groups = "drop"
    ) |>
    mutate(dominant_direction = case_when(n_positive_significant > 0 & n_negative_significant > 0 ~ "mixed",
        n_positive_significant > 0 ~ "positive", n_negative_significant > 0 ~ "negative", TRUE ~ "none"
      ), direction_consistency = ifelse(n_positive_significant + n_negative_significant > 0,
        pmax(n_positive_significant, n_negative_significant) /
          (n_positive_significant + n_negative_significant), NA_real_
      ), evidence_pass = n_granular_evidence_cell_types > 0
    ) |>
    left_join(candidate_depths, by = "ont_id") |>
    mutate(information_content = unname(ic_vector[ont_id]), information_content = ifelse(
        is.finite(information_content), information_content, NA_real_
      )
    )
  if (!setequal(candidate_ids, term_metrics$ont_id)) {
    stop("Candidate pathway IDs and term-metric pathway IDs differ; check that the two input ",
      "files and pathway mapping come from matching releases."
    )
  }
  leading_edge_long <- evidence_rows |>
    select(ont_id, cell_type, leading_edge) |>
    tidyr::separate_rows(leading_edge, sep = ";") |>
    mutate(leading_edge = trimws(leading_edge)) |>
    filter(!is.na(leading_edge), leading_edge != "") |>
    distinct(ont_id, cell_type, leading_edge)
  leading_edge_metrics <- leading_edge_long |>
    count(ont_id, leading_edge, name = "n_cell_types") |>
    group_by(ont_id) |>
    summarise(leading_edge_union = paste(sort(unique(leading_edge)), collapse = ";"),
      n_leading_edge_union = n_distinct(leading_edge), recurrent_leading_edge = paste(
        sort(unique(leading_edge[n_cell_types >= 2])), collapse = ";"
      ), n_recurrent_leading_edge = n_distinct(leading_edge[n_cell_types >= 2]), .groups = "drop"
    )
  term_metrics <- term_metrics |>
    left_join(leading_edge_metrics, by = "ont_id") |>
    mutate(leading_edge_union = ifelse(is.na(leading_edge_union), "", leading_edge_union
      ), recurrent_leading_edge = ifelse(is.na(recurrent_leading_edge), "", recurrent_leading_edge
      ), n_leading_edge_union = ifelse(is.na(n_leading_edge_union), 0L, n_leading_edge_union
      ), n_recurrent_leading_edge = ifelse(is.na(n_recurrent_leading_edge), 0L, n_recurrent_leading_edge
      )
    )
  term_metrics <- term_metrics |>
    mutate(capped_log_q = pmin(-log10(pmax(best_q, 1e-300)), 20), presentation_score =
        0.40 * rescale_01(capped_log_q) + 0.25 * rescale_01(pmin(max_abs_nes, 3)) +
        0.15 * rescale_01(log1p(n_significant_cell_types)) + 0.20 * rescale_01(information_content)
    )
  similarity <- similarity_matrix(candidate_ids, hierarchy, config, db)
  semantic_similarity <- similarity$matrix
  cache_source_file <- similarity$file
  representative_scores <- setNames(term_metrics$presentation_score, term_metrics$ont_id
  )
  representative_scores[!is.finite(representative_scores)] <- 0
  reduce_at_threshold <- function(threshold) {
    reduce_similarity(semantic_similarity, representative_scores, threshold, db)
  }
  threshold_labels <- gsub("\\.", "_", as.character(config$sensitivity_thresholds))
  cluster_tables <- map(config$sensitivity_thresholds, reduce_at_threshold
  )
  semantic_clusters <- term_metrics |> select(ont_id)
  for (i in seq_along(cluster_tables)) {
    column_name <- paste0("representative_t", threshold_labels[[i]])
    semantic_clusters <- semantic_clusters |>
      left_join(cluster_tables[[i]] |>
          rename(!!column_name := semantic_representative), by = "ont_id"
      )
  }
  main_threshold_label <- paste0(
    "representative_t", gsub("\\.", "_", as.character(config$semantic_threshold))
  )
  if (!main_threshold_label %in% names(semantic_clusters)) {
    stop("semantic_threshold must be included in sensitivity_thresholds")
  }
  representative_columns <- grep("^representative_t", names(semantic_clusters), value = TRUE
  )
  semantic_clusters$representative_stable <- apply(semantic_clusters[, representative_columns, drop = FALSE],
    1,
    function(z) {
      z <- unique(z[!is.na(z)])
      length(z) == 1
    }
  )
  semantic_clusters$semantic_representative <-
    semantic_clusters[[main_threshold_label]]
  if (any(is.na(semantic_clusters$semantic_representative))) {
    stop("Structural clustering returned missing representatives for one or more candidate terms")
  }
  semantic_clusters <- semantic_clusters |>
    rename(structural_cluster_representative = semantic_representative) |>
    left_join(term_metrics |>
        select(ont_id, cluster_direction = dominant_direction, presentation_score
        ), by = "ont_id"
    ) |>
    group_by(structural_cluster_representative, cluster_direction) |>
    arrange(desc(presentation_score), ont_id, .by_group = TRUE) |>
    mutate(semantic_representative = first(ont_id)) |>
    ungroup() |>
    select(-cluster_direction, -presentation_score)
  cell_types <- sort(unique(all_results_mapped$cell_type))
  profile_rows <- all_results_mapped |>
    filter(ont_id %in% candidate_ids) |>
    arrange(ont_id, cell_type, is.na(evidence_q), evidence_q) |>
    group_by(ont_id, cell_type) |>
    slice(1) |>
    ungroup() |>
    select(ont_id, cell_type, NES)
  nes_matrix <- matrix(NA_real_, nrow = length(candidate_ids), ncol = length(cell_types),
    dimnames = list(candidate_ids, cell_types)
  )
  row_index <- match(profile_rows$ont_id, rownames(nes_matrix))
  column_index <- match(profile_rows$cell_type, colnames(nes_matrix))
  nes_matrix[cbind(row_index, column_index)] <- profile_rows$NES
  evidence_rows_sorted <- evidence_rows |> arrange(ont_id, cell_type)
  evidence_by_term <- split(evidence_rows_sorted, evidence_rows_sorted$ont_id)
  leading_edge_by_term_cell <- lapply(evidence_by_term, function(df) {
    by_cell <- split(df$leading_edge, df$cell_type)
    lapply(by_cell, function(strings) {
      unique(unlist(lapply(strings, split_gene_string), use.names = FALSE))
    })
  })
  pair_profile_metrics <- function(ont_id, representative) {
    if (is.na(representative) || !ont_id %in% rownames(nes_matrix) ||
        !representative %in% rownames(nes_matrix)) {
      return(c(shared_cell_types = 0, profile_correlation = NA_real_, direction_concordance = NA_real_
      ))
    }
    a <- nes_matrix[ont_id, ]
    b <- nes_matrix[representative, ]
    ok <- is.finite(a) & is.finite(b)
    n_shared <- sum(ok)
    correlation <- NA_real_
    if (n_shared >= config$min_shared_cell_types_for_correlation &&
        stats::sd(a[ok]) > 0 && stats::sd(b[ok]) > 0) {
      correlation <- suppressWarnings(stats::cor(a[ok], b[ok], method = "spearman")
      )
    }
    direction_ok <- ok & a != 0 & b != 0
    direction_concordance <- if (any(direction_ok)) {
      mean(sign(a[direction_ok]) == sign(b[direction_ok]))
    } else {
      NA_real_
    }
    c(shared_cell_types = n_shared, profile_correlation = correlation,
      direction_concordance = direction_concordance
    )
  }
  pair_leading_edge_metrics <- function(ont_id, representative) {
    a <- leading_edge_by_term_cell[[ont_id]]
    b <- leading_edge_by_term_cell[[representative]]
    if (is.null(a) || is.null(b)) {
      return(c(shared_significant_cell_types = 0, median_leading_edge_jaccard = NA_real_,
        median_leading_edge_overlap = NA_real_, union_leading_edge_jaccard = NA_real_
      ))
    }
    shared <- intersect(names(a), names(b))
    per_cell_jaccard <- vapply(shared, function(cell) gene_jaccard(a[[cell]], b[[cell]]), numeric(1)
    )
    per_cell_overlap <- vapply(shared, function(cell) gene_overlap_coefficient(a[[cell]], b[[cell]]),
      numeric(1)
    )
    c(shared_significant_cell_types = length(shared),
      median_leading_edge_jaccard = safe_median(per_cell_jaccard),
      median_leading_edge_overlap = safe_median(per_cell_overlap), union_leading_edge_jaccard = gene_jaccard(
        unique(unlist(a, use.names = FALSE)), unique(unlist(b, use.names = FALSE))
      )
    )
  }
  semantic_clusters <- semantic_clusters |>
    mutate(semantic_similarity_to_representative = map2_dbl(ont_id, semantic_representative,
        function(id, parent) {
          if (is.na(parent) || !id %in% rownames(semantic_similarity) ||
              !parent %in% colnames(semantic_similarity)) {
            return(NA_real_)
          }
          semantic_similarity[id, parent]
        }
      )
    )
  profile_pair_table <- map2_dfr(semantic_clusters$ont_id, semantic_clusters$semantic_representative,
    function(id, representative) {
      values <- pair_profile_metrics(id, representative)
      tibble(ont_id = id, shared_cell_types = unname(values[["shared_cell_types"]]),
        profile_correlation = unname(values[["profile_correlation"]]),
        direction_concordance_to_representative = unname(values[["direction_concordance"]]
        )
      )
    }
  )
  leading_edge_pair_table <- map2_dfr(semantic_clusters$ont_id, semantic_clusters$semantic_representative,
    function(id, representative) {
      values <- pair_leading_edge_metrics(id, representative)
      tibble(ont_id = id, shared_significant_cell_types = unname(values[["shared_significant_cell_types"]]
        ), median_leading_edge_jaccard = unname(values[["median_leading_edge_jaccard"]]
        ), median_leading_edge_overlap = unname(values[["median_leading_edge_overlap"]]
        ), union_leading_edge_jaccard = unname(values[["union_leading_edge_jaccard"]]
        )
      )
    }
  )
  term_metrics <- term_metrics |>
    left_join(semantic_clusters, by = "ont_id") |>
    left_join(profile_pair_table, by = "ont_id") |>
    left_join(leading_edge_pair_table, by = "ont_id") |>
    mutate(profile_similarity_available = shared_cell_types >= config$min_shared_cell_types_for_correlation &
        is.finite(profile_correlation) & is.finite(direction_concordance_to_representative),
      leading_edge_similarity_available = shared_significant_cell_types >=
          config$min_shared_significant_cell_types_for_leading_edge & (
          is.finite(median_leading_edge_jaccard) | is.finite(median_leading_edge_overlap)
        ), profile_concordant = profile_similarity_available &
        profile_correlation >= config$min_profile_correlation & direction_concordance_to_representative >=
          config$min_direction_concordance, leading_edge_concordant = leading_edge_similarity_available & (
          coalesce(median_leading_edge_jaccard >= config$min_leading_edge_jaccard, FALSE
          ) | coalesce(median_leading_edge_overlap >= config$min_leading_edge_overlap, FALSE
          )
        ), redundancy_supported = coalesce(
          semantic_similarity_to_representative >= config$semantic_threshold, FALSE
        ) & (coalesce(profile_concordant, FALSE) | coalesce(leading_edge_concordant, FALSE)),
      similarity_uncertain = !profile_similarity_available & !leading_edge_similarity_available,
      signal_distinct_from_representative = (profile_similarity_available & !profile_concordant) |
        (leading_edge_similarity_available & !leading_edge_concordant), direction_stratum = dominant_direction
    ) |>
    mutate(keep_granular = evidence_pass & (ont_id == semantic_representative |
          signal_distinct_from_representative | similarity_uncertain | !redundancy_supported
        )
    ) |>
    ungroup()
  choose_common_ancestor <- function(member_ids) {
    member_ids <- unique(member_ids)
    if (length(member_ids) == 0L) return(NA_character_)
    lineages <- lapply(member_ids, get_ancestors)
    common <- Reduce(intersect, lineages)
    common <- setdiff(common, uninformative_parent_ids)
    if (length(common) == 0) return(NA_character_)
    candidate_table <- map_dfr(common, function(id) {
      depth <- get_depth_range(id)
      tibble(ont_id = id, min_depth = depth[["min_depth"]], max_depth = depth[["max_depth"]],
        depth_midpoint = mean(depth, na.rm = TRUE), information_content = unname(ic_vector[id])
      )
    }) |>
      filter(is.finite(depth_midpoint), min_depth >= config$min_rollup_depth
      ) |>
      mutate(information_content = ifelse(is.finite(information_content), information_content, NA_real_
        ), depth_distance = abs(depth_midpoint - config$target_rollup_depth), ic_distance = abs(
          information_content - config$target_rollup_information_content
        ), ancestor_selection_score = depth_distance + 0.25 * ifelse(is.finite(ic_distance), ic_distance, 4
        )
      ) |>
      arrange(ancestor_selection_score, depth_distance, ic_distance, desc(information_content), ont_id
      )
    if (nrow(candidate_table) == 0) NA_character_ else candidate_table$ont_id[[1]]
  }
  cluster_ancestors <- term_metrics |>
    filter(!keep_granular) |>
    group_by(semantic_representative, direction_stratum) |>
    summarise(cluster_common_ancestor = choose_common_ancestor(ont_id), n_cluster_terms = n_distinct(ont_id),
      .groups = "drop"
    )
  fallback_cluster_ancestors <- term_metrics |>
    group_by(semantic_representative, direction_stratum) |>
    summarise(fallback_common_ancestor = choose_common_ancestor(ont_id), .groups = "drop"
    )
  individual_rollup_ancestors <- tibble(ont_id = term_metrics$ont_id, individual_rollup_ancestor = vapply(
      term_metrics$ont_id, function(id) choose_common_ancestor(id), character(1)
    )
  )
  term_metrics <- term_metrics |>
    left_join(cluster_ancestors, by = c("semantic_representative", "direction_stratum")
    ) |>
    left_join(fallback_cluster_ancestors, by = c("semantic_representative", "direction_stratum")
    ) |>
    left_join(individual_rollup_ancestors, by = "ont_id"
    )
  display_mapping <- term_metrics |>
    mutate(display_ont_id = case_when(keep_granular ~ ont_id,
        !is.na(cluster_common_ancestor) ~ cluster_common_ancestor, TRUE ~ semantic_representative
      ), mapping_type = case_when(keep_granular ~ "granular_self",
        !is.na(cluster_common_ancestor) ~ "ontology_ancestor", TRUE ~ "semantic_representative"
      ), granularity = ifelse(keep_granular, "granular", "high_level"
      ), coarse_display_ont_id = case_when(!is.na(fallback_common_ancestor) ~ fallback_common_ancestor,
        !is.na(individual_rollup_ancestor) ~ individual_rollup_ancestor, TRUE ~ semantic_representative
      ), coarse_mapping_type = case_when(!is.na(fallback_common_ancestor) ~ "ontology_ancestor",
        !is.na(individual_rollup_ancestor) ~ "ontology_ancestor", TRUE ~ "semantic_representative"
      ), coarse_rollup_source = case_when(!is.na(fallback_common_ancestor) ~ "cluster_common_ancestor",
        !is.na(individual_rollup_ancestor) ~ "individual_ancestor", TRUE ~ "semantic_representative"
      ), coarse_is_strict_ancestor = map2_lgl(ont_id, coarse_display_ont_id,
        function(member_id, coarse_id) {
          !is.na(coarse_id) & coarse_id %in% get_ancestors(member_id)
        }
      ), rollup_basis = case_when(keep_granular ~ "distinct_or_uncertain_retention",
        !evidence_pass ~ "low_granular_evidence", redundancy_supported ~ "redundancy_supported",
        TRUE ~ "review_required"
      ), decision_reason = case_when(keep_granular & ont_id == semantic_representative ~
          "evidence-supported representative retained as a granular candidate",
        keep_granular & similarity_uncertain ~
          "term retained because redundancy evidence was insufficient", keep_granular ~
          "term retained because its NES or leading-edge pattern differed",
        !evidence_pass & !is.na(cluster_common_ancestor) ~
          paste("term with low granular evidence moved to a strict",
            "pathway ancestor; this is a presentation roll-up, not redundancy evidence"
          ), !is.na(cluster_common_ancestor) ~
          "semantic cluster collapsed to a verified common pathway ancestor", !evidence_pass ~
          paste("low-granular-evidence term grouped by semantic label;",
            "review because no informative strict common ancestor was available"
          ), TRUE ~
          "no informative common pathway ancestor; semantic representative used"
      )
    ) |>
    left_join(ont_meta |> select(display_ont_id = ont_id, display_term = ont_term), by = "display_ont_id"
    ) |>
    left_join(ont_meta |>
        select(coarse_display_ont_id = ont_id, coarse_display_term = ont_term), by = "coarse_display_ont_id"
    ) |>
    mutate(display_term = ifelse(is.na(display_term),
        paste0("Semantic group represented by ", semantic_representative), display_term
      ), coarse_display_term = ifelse(is.na(coarse_display_term),
        paste0("Semantic group represented by ", coarse_display_ont_id), coarse_display_term
      ), display_key = paste(mapping_type, direction_stratum, semantic_representative, display_ont_id,
        sep = "|"
      )
    )
  ancestry_check <- pmap_lgl(display_mapping |>
      select(ont_id, display_ont_id, mapping_type),
    function(ont_id, display_ont_id, mapping_type) {
      if (mapping_type != "ontology_ancestor") {
        return(TRUE)
      }
      display_ont_id %in% get_ancestors(ont_id)
    }
  )
  if (!all(ancestry_check)) {
    write_csv(display_mapping[!ancestry_check, ], path(config$output_dir, "failed_ancestry_assertions.csv")
    )
    stop("At least one claimed ontology roll-up failed the ancestry assertion")
  }
  if (nrow(display_mapping) != length(candidate_ids) || anyDuplicated(display_mapping$ont_id)
  ) {
    stop("Display mapping must contain exactly one row per candidate pathway term")
  }
  tested_ont_ids <- all_results_mapped |>
    filter(!is.na(ont_id), is.finite(NES)) |>
    distinct(ont_id) |>
    pull(ont_id)
  # Every display row uses one fixed tested source for both NES and FDR.
  display_sources <- display_mapping |>
    group_by(display_key, display_ont_id, display_term, mapping_type, direction_stratum
    ) |>
    arrange(desc(n_tested_cell_types), desc(presentation_score), ont_id, .by_group = TRUE
    ) |>
    summarise(source_ont_id = if (first(display_ont_id) %in% ont_id &&
                         first(display_ont_id) %in% tested_ont_ids) {
        first(display_ont_id)
      } else {
        first(ont_id)
      }, source_type = ifelse(first(display_ont_id) %in% ont_id & first(display_ont_id) %in% tested_ont_ids,
        "display_term", "representative_member"
      ), n_collapsed_terms = n_distinct(ont_id), .groups = "drop"
    ) |>
    left_join(ont_meta |> select(source_ont_id = ont_id, source_term = ont_term), by = "source_ont_id"
    ) |>
    left_join(term_metrics |>
        select(source_ont_id = ont_id, source_n_tested_cell_types = n_tested_cell_types
        ), by = "source_ont_id"
    )
  if (anyDuplicated(display_sources$display_key)) {
    stop("Each display key must have exactly one fixed source term")
  }
  display_mapping <- display_mapping |>
    left_join(display_sources |>
        select(display_key, source_ont_id, source_term, source_type,
          source_n_tested_cell_types, n_collapsed_terms
        ), by = "display_key"
    )
  write_csv(term_metrics |> arrange(best_q, desc(presentation_score), ont_id),
    path(config$output_dir, "ont_term_metrics.csv")
  )
  write_csv(semantic_clusters |> arrange(semantic_representative, ont_id),
    path(config$output_dir, "semantic_cluster_membership.csv")
  )
  mapping_output <- display_mapping |>
    select(pathway, ont_id, ont_term, min_depth, max_depth, information_content,
      dominant_direction, direction_consistency, direction_stratum, n_granular_evidence_cell_types,
      structural_cluster_representative, semantic_representative, semantic_similarity_to_representative,
      representative_stable, profile_correlation, direction_concordance_to_representative,
      median_leading_edge_jaccard, median_leading_edge_overlap,
      profile_similarity_available, leading_edge_similarity_available,
      profile_concordant, leading_edge_concordant, redundancy_supported,
      similarity_uncertain, signal_distinct_from_representative,
      evidence_pass, presentation_score, keep_granular, display_key, display_ont_id, display_term,
      mapping_type, granularity, rollup_basis, decision_reason,
      cluster_common_ancestor, fallback_common_ancestor, individual_rollup_ancestor,
      coarse_display_ont_id, coarse_display_term, coarse_mapping_type,
      coarse_rollup_source, coarse_is_strict_ancestor, source_ont_id, source_term,
      source_type, source_n_tested_cell_types, n_collapsed_terms
    )
  if (anyDuplicated(mapping_output$ont_id)) {
    stop("The exported member-to-display mapping has duplicate pathway IDs")
  }
  write_csv(mapping_output |> arrange(display_term, ont_term),
    path(config$output_dir, "adaptive_display_mapping.csv")
  )
  annotated_results <- all_results_mapped |>
    left_join(mapping_output |>
        select(ont_id, direction_stratum, display_key,
          display_ont_id, display_term, mapping_type, granularity,
          rollup_basis, decision_reason, source_ont_id, source_term, source_type,
          n_collapsed_terms, keep_granular,
          min_depth, max_depth, information_content, semantic_representative, presentation_score,
          signal_distinct_from_representative,
          coarse_display_ont_id, coarse_display_term, coarse_mapping_type,
          coarse_rollup_source, coarse_is_strict_ancestor
        ), by = "ont_id"
    )
  if (nrow(annotated_results) != nrow(all_results_mapped)) {
    stop("Annotating results changed the number of GSEA rows")
  }
  write_csv(annotated_results, path(config$output_dir, "ont_results_annotated.csv")
  )
  member_by_cell <- annotated_results |>
    filter(!is.na(display_key), evidence_pass_row) |>
    group_by(display_key, cell_type) |>
    summarise(best_member_q = safe_min(evidence_q), largest_member_abs_NES = safe_max(abs(NES)),
      n_significant_members = n_distinct(ont_id[evidence_q <= config$fdr_threshold]
      ), n_positive_members = n_distinct(ont_id[evidence_q <= config$fdr_threshold & NES > 0]
      ), n_negative_members = n_distinct(ont_id[evidence_q <= config$fdr_threshold & NES < 0]
      ), .groups = "drop"
    )
  if (anyDuplicated(member_by_cell[c("display_key", "cell_type")])) {
    stop("Grouped member evidence is not unique by display key and cell type")
  }
  source_results <- all_results_mapped |>
    filter(!is.na(ont_id)) |>
    inner_join(display_sources |>
        select(display_key, source_ont_id, source_type), by = c("ont_id" = "source_ont_id")
    ) |>
    arrange(display_key, cell_type, is.na(evidence_q), evidence_q) |>
    group_by(display_key, cell_type) |>
    slice(1) |>
    ungroup() |>
    transmute(display_key, cell_type, source_pathway = pathway, source_NES = NES, source_ES = ES,
      source_p_value = pval, source_q_value = evidence_q, source_leading_edge = leading_edge
    )
  if (anyDuplicated(source_results[c("display_key", "cell_type")])) {
    stop("Source results are not unique by display key and cell type")
  }
  summary_grid <- tidyr::crossing(display_key = display_sources$display_key, cell_type = cell_types
  )
  adaptive_summary <- summary_grid |>
    left_join(display_sources, by = "display_key") |>
    left_join(source_results, by = c("display_key", "cell_type")) |>
    left_join(member_by_cell, by = c("display_key", "cell_type")) |>
    mutate(case = contrast_table$case[[1]], reference = contrast_table$reference[[1]],
      comparison = contrast_table$comparison[[1]], source_direction = case_when(source_NES > 0 ~ "positive",
        source_NES < 0 ~ "negative", TRUE ~ NA_character_
      ), source_significant = is.finite(source_q_value) & source_q_value <= config$fdr_threshold,
      member_evidence_present = is.finite(best_member_q) & best_member_q <= config$fdr_threshold,
      member_evidence_without_source_significance = member_evidence_present & !source_significant
    )
  expected_summary_rows <- nrow(display_sources) * length(cell_types)
  if (nrow(adaptive_summary) != expected_summary_rows ||
      anyDuplicated(adaptive_summary[c("display_key", "cell_type")])
  ) {
    stop("Adaptive summary is not one row per display key and cell type")
  }
  write_csv(adaptive_summary, path(config$output_dir, "adaptive_ont_summary_long.csv")
  )
  final_member_rows_raw <- annotated_results |>
    filter(!is.na(ont_id), !is.na(display_key), evidence_pass_row, is.finite(evidence_q),
      evidence_q <= config$fdr_threshold, is.finite(NES)
    )
  final_member_evidence <- final_member_rows_raw |>
    arrange(ont_id, cell_type, comparison, evidence_q, desc(abs(NES)), desc(leading_edge_fraction), pathway
    ) |>
    distinct(ont_id, cell_type, comparison, .keep_all = TRUE) |>
    mutate(member_direction = case_when(NES > 0 ~ "positive", NES < 0 ~ "negative", TRUE ~ "zero"
      ), granular_candidate_here = granular_evidence_pass_row & is.finite(min_depth) &
        min_depth >= config$final_granular_min_depth & coalesce(keep_granular, FALSE) &
        evidence_q <= config$final_granular_fdr & abs(NES) >= config$final_granular_min_abs_nes & (
          ont_id == semantic_representative | coalesce(signal_distinct_from_representative, FALSE)
        )
    )
  global_granular_selection <- final_member_evidence |>
    filter(granular_candidate_here) |>
    group_by(member_direction, semantic_representative, ont_id, ont_term
    ) |>
    summarise(selection_max_depth = safe_max(max_depth),
      selection_information_content = safe_max(information_content),
      selection_presentation_score = safe_max(presentation_score),
      n_candidate_cell_types = n_distinct(cell_type), best_candidate_q_value = safe_min(evidence_q),
      largest_candidate_abs_NES = safe_max(abs(NES)), .groups = "drop"
    ) |>
    group_by(member_direction, semantic_representative) |>
    arrange(desc(selection_max_depth), desc(selection_information_content), desc(n_candidate_cell_types),
      desc(selection_presentation_score), best_candidate_q_value, desc(largest_candidate_abs_NES), ont_id,
      .by_group = TRUE
    ) |>
    mutate(global_granular_rank = row_number(),
      global_granular_limit = config$final_max_granular_per_cluster, global_granular_selected =
        global_granular_rank <= global_granular_limit
    ) |>
    ungroup()
  write_csv(global_granular_selection |>
      arrange(member_direction, semantic_representative, global_granular_rank, ont_id
      ), path(config$output_dir, "adaptive_ont_global_granular_selection.csv"
    )
  )
  final_member_rows <- final_member_evidence |>
    left_join(global_granular_selection |>
        select(member_direction, semantic_representative, ont_id, global_granular_rank,
          global_granular_limit, global_granular_selected, n_candidate_cell_types, best_candidate_q_value,
          largest_candidate_abs_NES
        ), by = c("member_direction", "semantic_representative", "ont_id"
      )
    ) |>
    mutate(global_granular_selected = coalesce(global_granular_selected, FALSE
      ), granular_display_here = granular_candidate_here & global_granular_selected
    ) |>
    group_by(cell_type, member_direction, semantic_representative) |>
    mutate(cluster_has_granular_display = any(granular_display_here),
      cluster_ont_ids = collapse_unique_text(ont_id), cluster_terms = collapse_unique_text(ont_term)
    ) |>
    ungroup() |>
    filter(granular_display_here | !cluster_has_granular_display) |>
    mutate(final_display_ont_id = case_when(granular_display_here ~ ont_id,
        !is.na(coarse_display_ont_id) ~ coarse_display_ont_id, TRUE ~ display_ont_id
      ), direct_display_evidence = ont_id == final_display_ont_id, final_mapping_type = case_when(
        granular_display_here ~ "granular_self", direct_display_evidence ~ "direct_self",
        !is.na(coarse_mapping_type) ~ coarse_mapping_type, TRUE ~ mapping_type
      ), final_rollup_source = case_when(granular_display_here ~ "direct_granular_evidence",
        direct_display_evidence ~ "direct_tested_term", !is.na(coarse_rollup_source) ~ coarse_rollup_source,
        TRUE ~ "existing_display_mapping"
      ), final_is_strict_ontology_rollup =
        !direct_display_evidence & coalesce(coarse_is_strict_ancestor, FALSE)
    ) |>
    filter(!final_display_ont_id %in% uninformative_parent_ids) |>
    left_join(ont_meta |>
        select(final_display_ont_id = ont_id, final_display_term = ont_term), by = "final_display_ont_id"
    ) |>
    mutate(final_display_term = ifelse(is.na(final_display_term),
        paste0("Semantic group represented by ", final_display_ont_id), final_display_term
      )
    )
  if (nrow(final_member_rows) == 0) {
    stop("No mapped significant member rows were available for the final list")
  }
  best_cell_evidence <- final_member_rows |>
    arrange(cell_type, final_display_ont_id, desc(direct_display_evidence), evidence_q, desc(abs(NES)),
      desc(leading_edge_fraction), ont_id
    ) |>
    group_by(cell_type, final_display_ont_id) |>
    slice_head(n = 1) |>
    ungroup() |>
    transmute(cell_type, display_ont_id = final_display_ont_id, evidence_source = ifelse(
        direct_display_evidence, "display_term", "supporting_member"
      ), evidence_ont_id = ont_id, evidence_term = ont_term, evidence_pathway = pathway, evidence_NES = NES,
      evidence_ES = ES, evidence_p_value = pval, evidence_q_value = evidence_q,
      evidence_leading_edge_n = leading_edge_n, evidence_leading_edge_fraction = leading_edge_fraction,
      evidence_leading_edge = leading_edge
    )
  cell_term_summary <- final_member_rows |>
    group_by(cell_type, final_display_ont_id, final_display_term) |>
    summarise(case = one_or_na(case), reference = one_or_na(reference), comparison = one_or_na(comparison),
      n_significant_supporting_terms = n_distinct(ont_id), n_granular_supporting_terms = n_distinct(
        ont_id[granular_display_here]
      ), n_positive_supporting_terms = n_distinct(ont_id[member_direction == "positive"]
      ), n_negative_supporting_terms = n_distinct(ont_id[member_direction == "negative"]
      ), best_member_q_value = safe_min(evidence_q), largest_member_abs_NES = safe_max(abs(NES)),
      supporting_ont_ids = collapse_unique_text(ont_id), supporting_terms = collapse_unique_text(ont_term),
      cluster_ont_ids = collapse_delimited_values(cluster_ont_ids),
      cluster_terms = collapse_delimited_values(cluster_terms),
      semantic_cluster_ids = collapse_unique_text(semantic_representative),
      selected_granular_ont_ids = collapse_unique_text(ont_id[granular_display_here]
      ), mapping_types = collapse_unique_text(final_mapping_type),
      rollup_sources = collapse_unique_text(final_rollup_source),
      has_direct_display_evidence = any(direct_display_evidence), has_granular_display_evidence = any(
        granular_display_here & direct_display_evidence
      ), all_rollups_are_strict_ancestors = all(granular_display_here | direct_display_evidence |
          final_is_strict_ontology_rollup | final_mapping_type == "semantic_representative"
      ), uses_semantic_fallback = any(final_mapping_type == "semantic_representative"
      ), .groups = "drop"
    ) |>
    rename(display_ont_id = final_display_ont_id, display_term = final_display_term
    ) |>
    mutate(n_cluster_significant_terms = vapply(cluster_ont_ids,
        function(x) length(split_delimited_values(x)), integer(1)
      ), direction = case_when(n_positive_supporting_terms > 0 & n_negative_supporting_terms > 0 ~
          "mixed", n_positive_supporting_terms > 0 ~ "positive", n_negative_supporting_terms > 0 ~ "negative",
        TRUE ~ "zero"
      ), resolution = case_when(has_granular_display_evidence ~ "granular",
        has_direct_display_evidence ~ "direct", uses_semantic_fallback ~ "semantic_group",
        TRUE ~ "ontology_rollup"
      )
    ) |>
    left_join(best_cell_evidence, by = c("cell_type", "display_ont_id")
    )
  cell_displayed_id_sets <- cell_term_summary |>
    group_by(cell_type) |>
    summarise(all_displayed_ont_ids_in_cell = collapse_unique_text(display_ont_id), .groups = "drop"
    )
  cell_term_summary <- cell_term_summary |>
    left_join(cell_displayed_id_sets, by = "cell_type") |>
    mutate(n_cluster_terms_not_displayed = map2_int(cluster_ont_ids, all_displayed_ont_ids_in_cell,
        function(cluster_ids, displayed_ids) {
          length(setdiff(split_delimited_values(cluster_ids), split_delimited_values(displayed_ids)
          ))
        }
      )
    ) |>
    select(-all_displayed_ont_ids_in_cell)
  display_depth_table <- map_dfr(sort(unique(cell_term_summary$display_ont_id)),
    function(id) {
      depth <- get_depth_range(id)
      tibble(display_ont_id = id, display_min_depth = unname(depth[["min_depth"]]),
        display_max_depth = unname(depth[["max_depth"]]), display_information_content = unname(ic_vector[id])
      )
    }
  ) |>
    mutate(display_information_content = ifelse(is.finite(display_information_content),
        display_information_content, NA_real_
      )
    )
  cell_term_summary <- cell_term_summary |>
    left_join(display_depth_table, by = "display_ont_id")
  if (anyDuplicated(cell_term_summary[c("cell_type", "display_ont_id")]) ||
      any(!cell_term_summary$all_rollups_are_strict_ancestors) ||
      any(cell_term_summary$display_ont_id %in% uninformative_parent_ids)
  ) {
    stop("Compact pathway rows failed uniqueness, ancestry or informative-label checks"
    )
  }
  cell_hierarchy_flags <- cell_term_summary |>
    group_split(cell_type, .keep = TRUE) |>
    map_dfr(function(x) {
      get_hierarchy_pruning_flags(x$display_ont_id) |>
        mutate(cell_type = x$cell_type[[1]], .before = 1)
    })
  cell_term_summary_all <- cell_term_summary |>
    left_join(cell_hierarchy_flags, by = c("cell_type", "display_ont_id")
    )
  final_by_cell <- cell_term_summary_all |>
    filter(!hierarchy_parent_removed) |>
    mutate(scope_id = config$analysis_scope, scope_label = config$analysis_scope_label,
      scope_completeness = config$scope_completeness, .before = 1
    ) |>
    arrange(cell_type, desc(resolution == "granular"), evidence_q_value, desc(largest_member_abs_NES),
      display_ont_id
    )
  if (anyDuplicated(final_by_cell[c("cell_type", "display_ont_id")]) ||
      any(!is.finite(final_by_cell$best_member_q_value)) ||
      any(final_by_cell$best_member_q_value > config$fdr_threshold)
  ) {
    stop("Final by-cell pathway list failed uniqueness or significance checks")
  }
  remaining_cell_parent_flags <- final_by_cell |>
    group_split(cell_type, .keep = TRUE) |>
    map_lgl(function(x) {
      any(get_hierarchy_pruning_flags(x$display_ont_id
      )$hierarchy_parent_removed)
    })
  if (any(remaining_cell_parent_flags)) {
    stop("A parent-child pair remains in the final by-cell pathway list")
  }
  write_csv(final_by_cell |>
      select(-hierarchy_parent_removed, -retained_descendant_ont_ids),
    path(config$output_dir, "adaptive_ont_final_by_cell.csv")
  )
  final_by_cell <- final_by_cell |>
    mutate(cell_evidence = sprintf("%s[%s,q=%.4g,NES=%.4g]", cell_type, direction, evidence_q_value,
        evidence_NES
      )
    )
  representative_global_evidence <- final_by_cell |>
    arrange(display_ont_id, desc(evidence_source == "display_term"), evidence_q_value,
      desc(abs(evidence_NES)), cell_type
    ) |>
    group_by(display_ont_id) |>
    slice_head(n = 1) |>
    ungroup() |>
    transmute(display_ont_id, representative_evidence_cell_type = cell_type,
      representative_evidence_source = evidence_source, representative_evidence_ont_id = evidence_ont_id,
      representative_evidence_term = evidence_term, representative_evidence_pathway = evidence_pathway,
      representative_evidence_NES = evidence_NES, representative_evidence_ES = evidence_ES,
      representative_evidence_p_value = evidence_p_value, representative_evidence_q_value = evidence_q_value,
      representative_evidence_leading_edge_n = evidence_leading_edge_n,
      representative_evidence_leading_edge_fraction = evidence_leading_edge_fraction,
      representative_evidence_leading_edge = evidence_leading_edge
    )
  global_term_summary <- final_by_cell |>
    group_by(display_ont_id, display_term) |>
    summarise(case = one_or_na(case), reference = one_or_na(reference), comparison = one_or_na(comparison),
      resolution = case_when(any(resolution == "granular") ~ "granular",
        any(resolution == "direct") ~ "direct", any(resolution == "semantic_group") ~ "semantic_group",
        TRUE ~ "ontology_rollup"
      ), display_min_depth = first(display_min_depth), display_max_depth = first(display_max_depth),
      display_information_content = first(display_information_content), overall_direction = case_when(
        any(n_positive_supporting_terms > 0) & any(n_negative_supporting_terms > 0) ~ "mixed",
        any(n_positive_supporting_terms > 0) ~ "positive", any(n_negative_supporting_terms > 0) ~ "negative",
        TRUE ~ "zero"
      ), n_significant_cell_types = n_distinct(cell_type),
      significant_cell_types = collapse_unique_text(cell_type), positive_cell_types = collapse_unique_text(
        cell_type[n_positive_supporting_terms > 0]
      ), negative_cell_types = collapse_unique_text(cell_type[n_negative_supporting_terms > 0]
      ), mixed_direction_cell_types = collapse_unique_text(cell_type[direction == "mixed"]
      ), n_significant_member_cell_results = sum(n_significant_supporting_terms),
      supporting_ont_ids = collapse_delimited_values(supporting_ont_ids),
      supporting_terms = collapse_delimited_values(supporting_terms),
      cluster_ont_ids = collapse_delimited_values(cluster_ont_ids),
      cluster_terms = collapse_delimited_values(cluster_terms),
      semantic_cluster_ids = collapse_delimited_values(semantic_cluster_ids),
      selected_granular_ont_ids = collapse_delimited_values(selected_granular_ont_ids
      ), mapping_types = collapse_delimited_values(mapping_types),
      rollup_sources = collapse_delimited_values(rollup_sources),
      best_member_q_value = safe_min(best_member_q_value),
      largest_member_abs_NES = safe_max(largest_member_abs_NES),
      cell_type_evidence = paste(sort(cell_evidence), collapse = ";"), .groups = "drop"
    ) |>
    mutate(n_unique_supporting_ont_terms = vapply(supporting_ont_ids,
        function(x) length(split_delimited_values(x)), integer(1)
      ), n_unique_cluster_ont_terms = vapply(cluster_ont_ids, function(x) length(split_delimited_values(x)),
        integer(1)
      )
    ) |>
    left_join(representative_global_evidence, by = "display_ont_id")
  global_hierarchy_flags <- get_hierarchy_pruning_flags(global_term_summary$display_ont_id
  )
  global_term_summary_all <- global_term_summary |>
    left_join(global_hierarchy_flags, by = "display_ont_id")
  final_significant_terms <- global_term_summary_all |>
    filter(!hierarchy_parent_removed) |>
    select(-hierarchy_parent_removed, -retained_descendant_ont_ids) |>
    mutate(scope_id = config$analysis_scope, scope_label = config$analysis_scope_label,
      scope_completeness = config$scope_completeness, .before = 1
    ) |>
    arrange(desc(resolution == "granular"), best_member_q_value, desc(largest_member_abs_NES), display_ont_id
    )
  if (anyDuplicated(final_significant_terms$display_ont_id) || any(get_hierarchy_pruning_flags(
        final_significant_terms$display_ont_id
      )$hierarchy_parent_removed) || any(final_significant_terms$n_significant_cell_types < 1L)
  ) {
    stop("Final unique pathway list failed uniqueness, hierarchy or evidence checks")
  }
  write_csv(final_significant_terms, path(config$output_dir, "adaptive_ont_final_significant_terms.csv")
  )
  cell_pruning_audit <- cell_term_summary_all |>
    filter(hierarchy_parent_removed) |>
    transmute(pruning_scope = "within_cell_type", context = cell_type, removed_ont_id = display_ont_id,
      removed_term = display_term, retained_descendant_ont_ids, removal_reason = paste(
        "A more specific significant display term connected by strict pathway",
        "ancestry was retained in the same cell population"
      ), n_significant_cell_types = 1L, significant_cell_types = cell_type, direction, supporting_ont_ids,
      cell_type_evidence = NA_character_, best_member_q_value, largest_member_abs_NES
    )
  global_pruning_audit <- global_term_summary_all |>
    filter(hierarchy_parent_removed) |>
    transmute(pruning_scope = "global_unique_list", context = config$analysis_scope,
      removed_ont_id = display_ont_id, removed_term = display_term, retained_descendant_ont_ids,
      removal_reason = paste("A more specific significant display term connected by strict pathway",
        "ancestry was retained in the final scope-wide list"
      ), n_significant_cell_types, significant_cell_types, direction = overall_direction, supporting_ont_ids,
      cell_type_evidence, best_member_q_value, largest_member_abs_NES
    )
  hierarchy_pruning_audit <- bind_rows(cell_pruning_audit, global_pruning_audit
  ) |>
    arrange(pruning_scope, context, removed_term, removed_ont_id)
  write_csv(hierarchy_pruning_audit, path(config$output_dir, "adaptive_ont_hierarchy_pruning_audit.csv")
  )
  nes_matrix_output <- adaptive_summary |>
    mutate(display_label = paste0(display_term, " (", display_ont_id, ")",
        " {", direction_stratum, "}"
      )
    ) |>
    select(display_key, display_ont_id, display_term, mapping_type,
      direction_stratum, source_ont_id, source_type, display_label, cell_type, source_NES
    ) |>
    tidyr::pivot_wider(names_from = cell_type, values_from = source_NES)
  write_csv(nes_matrix_output, path(config$output_dir, "adaptive_ONT_NES_matrix.csv")
  )
  source_q_matrix_output <- adaptive_summary |>
    select(display_key, display_ont_id, display_term, mapping_type,
      direction_stratum, source_ont_id, source_type, cell_type, source_q_value
    ) |>
    tidyr::pivot_wider(names_from = cell_type, values_from = source_q_value)
  write_csv(source_q_matrix_output, path(config$output_dir, "adaptive_ONT_source_FDR_matrix.csv")
  )
  collapse_qc <- mapping_output |>
    group_by(display_key, display_ont_id, display_term, mapping_type,
      direction_stratum, source_ont_id, source_term, source_type
    ) |>
    summarise(n_terms = n_distinct(ont_id), median_semantic_similarity = safe_median(
        semantic_similarity_to_representative[
          ont_id != semantic_representative
        ]
      ), median_profile_correlation = safe_median(profile_correlation[ont_id != semantic_representative]
      ), median_direction_concordance = safe_median(direction_concordance_to_representative[
          ont_id != semantic_representative
        ]
      ), group_median_leading_edge_jaccard = safe_median(
        median_leading_edge_jaccard[ont_id != semantic_representative]
      ), group_median_leading_edge_overlap = safe_median(
        median_leading_edge_overlap[ont_id != semantic_representative]
      ), n_similarity_uncertain = sum(similarity_uncertain, na.rm = TRUE),
      n_mixed_direction_terms = sum(dominant_direction == "mixed", na.rm = TRUE),
      all_representatives_stable = all(representative_stable %in% TRUE), .groups = "drop"
    ) |>
    mutate(review_flag = mapping_type == "semantic_representative" | (!is.na(median_semantic_similarity) &
           median_semantic_similarity < config$semantic_threshold) | (!is.na(median_profile_correlation) &
           median_profile_correlation < config$min_profile_correlation) |
        (!is.na(median_direction_concordance) &
           median_direction_concordance < config$min_direction_concordance) |
        (!is.na(group_median_leading_edge_jaccard) & group_median_leading_edge_jaccard <
             config$min_leading_edge_jaccard) | (!is.na(group_median_leading_edge_overlap) &
           group_median_leading_edge_overlap <
             config$min_leading_edge_overlap) | n_similarity_uncertain > 0 | n_mixed_direction_terms > 0 |
        !all_representatives_stable
    )
  write_csv(collapse_qc, path(config$output_dir, "collapse_qc.csv")
  )
  reduction_counts <- tibble(metric = c("significant_input_rows", "candidate_pathways",
      "mapped_candidate_pathways", "omitted_candidate_pathways_mapping", "mapped_candidate_ont_ids",
      "granular_terms_retained_in_display_mapping", "terms_rolled_up", "display_groups",
      "adaptive_summary_grid_rows", "display_groups_flagged_for_review", "mapped_significant_input_rows",
      "unique_significant_ont_cell_rows", "significant_ont_alias_rows_removed",
      "global_granular_ont_direction_selections", "compact_member_rows_after_cluster_selection",
      "cell_term_rows_before_parent_pruning", "cell_parent_rows_removed",
      "cell_term_rows_after_parent_pruning", "unique_terms_before_global_parent_pruning",
      "global_parent_terms_removed", "final_unique_significant_terms", "final_parent_child_pairs"
    ), value = c(nrow(significant_input), length(candidate_pathways),
      sum(candidate_mapping$mapping_status == "mapped"), omitted_candidate_pathways, length(candidate_ids),
      sum(display_mapping$keep_granular, na.rm = TRUE), sum(!display_mapping$keep_granular, na.rm = TRUE),
      nrow(display_sources), nrow(adaptive_summary), sum(collapse_qc$review_flag, na.rm = TRUE),
      nrow(final_member_rows_raw), nrow(final_member_evidence),
      nrow(final_member_rows_raw) - nrow(final_member_evidence),
      sum(global_granular_selection$global_granular_selected, na.rm = TRUE), nrow(final_member_rows),
      nrow(cell_term_summary_all), sum(cell_term_summary_all$hierarchy_parent_removed, na.rm = TRUE),
      nrow(final_by_cell), nrow(global_term_summary_all),
      sum(global_term_summary_all$hierarchy_parent_removed, na.rm = TRUE), nrow(final_significant_terms), sum(
        get_hierarchy_pruning_flags(final_significant_terms$display_ont_id
        )$hierarchy_parent_removed, na.rm = TRUE
      )
    )
  )
  write_csv(reduction_counts, path(config$output_dir, "reduction_counts.csv")
  )
  output_dictionary <- tibble(file = c("adaptive_ont_final_significant_terms.csv",
      "adaptive_ont_final_by_cell.csv", "adaptive_ont_global_granular_selection.csv",
      "adaptive_ont_hierarchy_pruning_audit.csv", "ont_id_mapping_qc.csv", "unmapped_or_ambiguous_terms.csv",
      "candidate_mapping_failures.csv", "ont_term_metrics.csv", "semantic_cluster_membership.csv",
      "adaptive_display_mapping.csv", "ont_results_annotated.csv", "adaptive_ont_summary_long.csv",
      "adaptive_ONT_NES_matrix.csv", "adaptive_ONT_source_FDR_matrix.csv", "collapse_qc.csv",
      "reduction_counts.csv", "adaptive_ONT_dotplot.png"
    ), meaning = c(paste("Primary reporting output: one row per unique significant displayed pathway",
        "term across the analysis. Exact duplicates and strict parent/subpathway",
        "ancestor-descendant pairs are removed; granular semantic siblings are",
        "capped scope-wide. Cell populations and directions are aggregated."
      ), paste("Cell-specific significant pathway frontier: one row per cell type and pathway",
        "ID, with mixed directions combined and no within-cell strict pathway/",
        "pathway ancestor pairs. evidence_* columns identify the tested source."
      ), paste("Scope-wide ranking within each semantic cluster and direction, showing",
        "which evidence-supported granular pathway terms passed the cluster cap."
      ), paste("Terms removed for strict parent/subpathway hierarchy redundancy, with the",
        "retained descendant IDs and the removed term's evidence provenance."
      ), "Pathway-to-pathway-ID mapping and mapping status for every tested pathway.",
      "Terms that need mapping review; no such term enters the summary.",
      "Significant candidate pathways omitted because mapping was not usable.",
      "Depth range, IC, evidence, direction and redundancy metrics by pathway term.",
      "Hierarchy-similarity sensitivity clusters and direction-specific representatives.",
      "Auditable member-to-display mapping and the reason for each decision.",
      "Complete original GSEA table with mapping and display annotations.", paste(
        "Complete display-group x cell-type audit grid, including",
        "non-significant combinations. source_* values belong to one fixed",
        "tested term; this is not the primary final result."
      ), "Cell-type matrix of the fixed source term's NES; no synthetic parent NES.",
      "Cell-type matrix of the same fixed source term's within-cell-type FDR.",
      "Group-level similarity checks and review flags.", "Counts before and after adaptive summarisation.",
      paste("Dot plot in which colour, size and alpha use one fixed tested source",
        "term; nonsignificant source results are faint. FDR is within pathway", "and cell type."
      )
    )
  )
  write_csv(output_dictionary, path(config$output_dir, "output_dictionary.csv")
  )
  plot_selection <- adaptive_summary |>
    group_by(display_key, display_ont_id, display_term, direction_stratum, mapping_type
    ) |>
    summarise(best_source_q = safe_min(source_q_value),
      n_source_significant_cell_types = sum(source_significant, na.rm = TRUE), .groups = "drop"
    ) |>
    filter(is.finite(best_source_q)) |>
    arrange(best_source_q, desc(n_source_significant_cell_types)
    ) |>
    slice_head(n = config$max_plot_terms)
  plot_label_table <- plot_selection |>
    mutate(display_label = paste0(display_term, " (", display_ont_id, ")",
        " {", direction_stratum, "}", " <", mapping_type, ">"
      ), display_label = vapply(display_label, function(x) paste(strwrap(x, width = 55), collapse = "\n"),
        character(1)
      )
    )
  plot_data <- adaptive_summary |>
    filter(display_key %in% plot_selection$display_key, is.finite(source_NES), is.finite(source_q_value)
    ) |>
    left_join(plot_label_table |> select(display_key, display_label), by = "display_key"
    ) |>
    mutate(significance_size = pmin(-log10(pmax(source_q_value, 1e-300)), 20)
    )
  if (nrow(plot_data) > 0) {
    plot_data$display_key <- factor(plot_data$display_key, levels = rev(plot_label_table$display_key)
    )
    display_labels <- setNames(plot_label_table$display_label, plot_label_table$display_key
    )
    adaptive_plot <- ggplot(plot_data, aes(x = cell_type, y = display_key, colour = source_NES,
        size = significance_size, shape = source_type, alpha = source_significant
      )
    ) + geom_point() + scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0
      ) + scale_y_discrete(labels = display_labels) + scale_shape_manual(
        values = c(display_term = 16, representative_member = 17)
      ) + scale_alpha_manual(values = c(`TRUE` = 0.95, `FALSE` = 0.20),
        name = "Within-cell-type\npathway FDR < 0.05"
      ) + scale_size_continuous(range = c(1, 6)) + labs(x = "Cell population", y = NULL,
        colour = "Source NES", size = "-log10(within-cell-type\npathway FDR)", shape = "Statistic source",
        caption = paste("Colour, size and alpha use the same fixed tested source term.",
          "FDR is within pathway x cell type; grouped-member evidence is",
          "descriptive and reported separately."
        )
      ) + theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.minor = element_blank()
      )
    ggsave(path(config$output_dir, "adaptive_ONT_dotplot.png"), adaptive_plot, width = 15,
      height = max(8, 0.28 * n_distinct(plot_data$display_key) + 2), dpi = 300, limitsize = FALSE
    )
  }
  parameter_table <- tibble(parameter = c("significant_file", "all_results_file", "profile_source",
      "ont_id_mapping_file", "fdr_column", "fdr_threshold", "min_abs_nes", "min_leading_edge_genes",
      "min_leading_edge_fraction", "semantic_method", "semantic_threshold",
      "sensitivity_thresholds", "min_shared_cell_types_for_correlation",
      "min_shared_significant_cell_types_for_leading_edge", "min_profile_correlation",
      "min_direction_concordance", "min_leading_edge_jaccard", "min_leading_edge_overlap", "min_rollup_depth",
      "target_rollup_depth", "target_rollup_information_content",
      "final_granular_fdr", "final_granular_min_abs_nes",
      "final_granular_min_depth", "final_max_granular_per_cluster", "minimum_mapping_fraction",
      "mapping_fraction"
    ), value = as.character(c(config$significant_file,
      ifelse(is.na(config$all_results_file), "NA", config$all_results_file), profile_source,
      ifelse(is.na(config$ont_id_mapping_file), "NA", config$ont_id_mapping_file), config$fdr_column,
      config$fdr_threshold, config$min_abs_nes, config$min_leading_edge_genes,
      config$min_leading_edge_fraction, config$semantic_method, config$semantic_threshold,
      paste(config$sensitivity_thresholds, collapse = ";"), config$min_shared_cell_types_for_correlation,
      config$min_shared_significant_cell_types_for_leading_edge, config$min_profile_correlation,
      config$min_direction_concordance, config$min_leading_edge_jaccard, config$min_leading_edge_overlap,
      config$min_rollup_depth, config$target_rollup_depth, config$target_rollup_information_content,
      config$final_granular_fdr, config$final_granular_min_abs_nes, config$final_granular_min_depth,
      config$final_max_granular_per_cluster, config$minimum_mapping_fraction, mapping_fraction
    ))
  )
  parameter_table <- bind_rows(parameter_table, tibble(parameter = c(
        "analysis_scope", "analysis_scope_label", "analysis_scope_type",
        "scope_completeness", "requested_cell_types", "included_cell_types",
        "missing_cell_types", "n_requested_cell_types", "n_included_cell_types", "n_missing_cell_types",
        "n_scope_significant_rows", "n_scope_complete_result_rows",
        "shared_similarity_cache_file", "semantic_similarity_cache_source"
      ), value = as.character(c(config$analysis_scope, config$analysis_scope_label,
        config$analysis_scope_type, config$scope_completeness,
        collapse_manifest_values(config$requested_cell_types),
        collapse_manifest_values(config$included_cell_types),
        collapse_manifest_values(config$missing_cell_types), length(config$requested_cell_types),
        length(config$included_cell_types), length(config$missing_cell_types), nrow(significant_input),
        nrow(all_results), ifelse(is.na(config$shared_similarity_cache_file), "NA",
          config$shared_similarity_cache_file
        ), ifelse(is.na(cache_source_file), "not_cached", cache_source_file)
      ))
    )
  )
  write_csv(parameter_table, path(config$output_dir, "run_parameters.csv")
  )
  input_files <- unique(c(unname(hierarchy$source_files), config$significant_file,
    if (have_full_results) config$all_results_file else character(),
    if (!is.na(config$ont_id_mapping_file) && file.exists(config$ont_id_mapping_file)) {
      config$ont_id_mapping_file
    } else character()
  ))
  checksum_table <- tibble(file = input_files, md5 = unname(tools::md5sum(input_files))
  )
  write_csv(checksum_table, path(config$output_dir, "input_checksums.csv")
  )
  write_csv(hierarchy_metadata(hierarchy, db),
    path(config$output_dir, if (db$key == "go") "GO_db_metadata.csv" else "Reactome_hierarchy_metadata.csv"))
  writeLines(capture.output(sessionInfo()), path(config$output_dir, "sessionInfo.txt")
  )
  write_scope_metadata(status = if (identical(config$scope_completeness, "complete")
    ) "completed" else "completed_partial", n_candidate_pathways = length(candidate_pathways),
    n_final_unique_terms = nrow(final_significant_terms), n_final_by_cell_rows = nrow(final_by_cell)
  )
  message("Adaptive pathway summary complete for ", config$analysis_scope_label, ": ", config$output_dir,
    "\nPrimary compact output: adaptive_ont_final_significant_terms.csv",
    " (", nrow(final_significant_terms), " unique pathway terms)",
    "\nCell-specific output: adaptive_ont_final_by_cell.csv",
    if (length(config$missing_cell_types) > 0L) {
      paste0("\nPartial scope; missing requested populations: ",
        paste(config$missing_cell_types, collapse = ", ")
      )
    } else {
      ""
    }
  )
}

if (sys.nframe() == 0L) pathway_cli("rollup", rollup_scope)
