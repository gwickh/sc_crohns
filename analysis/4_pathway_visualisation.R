#!/usr/bin/env Rscript
script <- if (sys.nframe() > 0L) sys.frame(1)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(normalizePath(script)), "pathway_helpers.R"))

significant_dags <- function(opt, db) {
io <- database_io(db)
path <- io$path
read_csv <- io$read
write_csv <- io$write
make_scopes <- function(cells) dag_scopes(cells, opt$scope)
  if (!file.exists(opt$input)) stop("Input CSV does not exist: ", opt$input)
  dir.create(opt$output, recursive = TRUE, showWarnings = FALSE)
  opt$output <- normalizePath(opt$output, mustWork = TRUE)
  write_dag_readme(path(opt$output, "README.txt"), db)
  input <- read_csv(opt$input, show_col_types = FALSE, progress = FALSE)
  required <- c("pathway", "cell_type", "NES", "case", "reference", opt$fdr_column)
  missing <- setdiff(required, names(input))
  if (length(missing)) stop("Input is missing: ", paste(missing, collapse = ", "))
  if ("collection" %in% names(input)) {
    wrong <- !is.na(input$collection) & toupper(input$collection) != db$collection
    if (any(wrong)) stop("Input contains non-pathway collections. Supply pathway results only.")
  }
  for (column in c("pathway", "cell_type", "case", "reference")) {
    if (any(is.na(input[[column]]) | !nzchar(trimws(as.character(input[[column]]))))) {
      stop("Missing identity values in column: ", column)
    }
  }
  input$NES <- suppressWarnings(as.numeric(input$NES))
  input$evidence_q <- suppressWarnings(as.numeric(input[[opt$fdr_column]]))
  if (any(is.finite(input$evidence_q) & (input$evidence_q < 0 | input$evidence_q > 1))) {
    stop("FDR values must be between zero and one.")
  }
  if (!"comparison" %in% names(input)) {
    input$comparison <- paste(input$case, "vs", input$reference)
  }
  if (any(is.na(input$comparison) | !nzchar(trimws(input$comparison)))) {
    stop("The comparison column contains missing labels.")
  }
  contrasts <- input |>
    dplyr::distinct(case, reference, comparison) |>
    dplyr::arrange(case, reference, comparison) |>
    dplyr::mutate(contrast_id = sprintf("c%02d_%s", dplyr::row_number(),
      slug(paste(case, "vs", reference))))
  input <- input |>
    dplyr::left_join(contrasts, by = c("case", "reference", "comparison")) |>
    dplyr::mutate(input_row = dplyr::row_number(),
      passes_input_filter = is.finite(NES) & is.finite(evidence_q) & evidence_q <= opt$fdr)
  filtered <- input |> dplyr::filter(passes_input_filter)
  if (!nrow(filtered)) stop("No finite significant rows pass the chosen FDR threshold.")
  write_csv(contrasts |>
    dplyr::filter(!contrast_id %in% filtered$contrast_id),
    path(opt$output, "comparisons_without_significant_rows.csv"))
  contrasts <- contrasts |> dplyr::filter(contrast_id %in% filtered$contrast_id)
  message("Loading the offline pathway ontology...")
  ontology <- load_hierarchy(db, opt$resources, opt$hierarchy_rds)
  if (db$key == "go") ontology$terms <- ontology$terms |> dplyr::select(ont_id, ont_term)
  save_hierarchy(ontology, opt$output, db)
  write_csv(ontology$edges, path(opt$output, "ontology_edges.csv"))
  write_csv(ontology$terms |> dplyr::left_join(ontology$depths, by = "ont_id"),
    path(opt$output, "ontology_depths.csv"))
  mapping <- map_dag_pathways(filtered, ontology, opt$mapping, db)
  write_csv(mapping, path(opt$output, "ont_id_mapping_audit.csv"))
  write_csv(mapping |> dplyr::filter(mapping_status != "mapped"),
    path(opt$output, "unmapped_or_ambiguous_terms.csv"))
  map_columns <- mapping |> dplyr::select(pathway, mapped_ont_id = ont_id, mapping_status, mapping_method)
  annotated <- input |> dplyr::left_join(map_columns, by = "pathway")
  omitted <- annotated |>
    dplyr::filter(!passes_input_filter | is.na(mapping_status) | mapping_status != "mapped") |>
    dplyr::mutate(omission_reason = dplyr::case_when(
      !passes_input_filter ~ "nonfinite_NES_or_FDR_or_did_not_pass_threshold", TRUE ~ mapping_status
    ))
  write_csv(omitted, path(opt$output, "omitted_input_rows.csv"))
  evidence <- annotated |>
    dplyr::filter(passes_input_filter, mapping_status == "mapped") |>
    dplyr::mutate(ont_id = mapped_ont_id) |>
    dplyr::select(-mapped_ont_id)
  if (!nrow(evidence)) stop("No significant rows have usable current human pathway IDs.")
  n_omitted_terms <- sum(mapping$mapping_status != "mapped")
  if (n_omitted_terms) warning(n_omitted_terms,
    " pathway labels have no unique, reachable human pathway mapping; see mapping audit.")
  aliases <- evidence |>
    dplyr::group_by(contrast_id, ont_id, cell_type) |>
    dplyr::summarise(n_rows = dplyr::n(), NES_range = max(NES) - min(NES),
      pathway_labels = collapse_values(pathway), .groups = "drop") |>
    dplyr::filter(n_rows > 1L)
  write_csv(aliases, path(opt$output, "duplicate_ONT_cell_audit.csv"))
  if (any(aliases$NES_range > 1e-8)) stop(
    "Different NES values map to the same pathway ID/cell/contrast. Resolve conflicting ",
    "aliases before averaging; see duplicate_ONT_cell_audit.csv."
  )
  evidence <- evidence |>
    dplyr::arrange(evidence_q, pathway, input_row) |>
    dplyr::distinct(contrast_id, ont_id, cell_type, .keep_all = TRUE)
  colour_limit <- max(abs(evidence$NES))
  if (!is.finite(colour_limit) || colour_limit <= 0) colour_limit <- 1
  size_limit <- evidence |>
    dplyr::count(contrast_id, ont_id) |>
    dplyr::summarise(n = max(n)) |>
    dplyr::pull(n)
  manifest_rows <- membership_rows <- list()
  run_index <- membership_index <- 0L
  for (contrast_index in seq_len(nrow(contrasts))) {
    contrast <- contrasts[contrast_index, ]
    contrast_input <- filtered |> dplyr::filter(contrast_id == contrast$contrast_id)
    contrast_evidence <- evidence |> dplyr::filter(contrast_id == contrast$contrast_id)
    scopes <- make_scopes(contrast_input$cell_type)
    for (scope in scopes) {
      directory <- path(opt$output, contrast$contrast_id, scope$directory)
      dir.create(directory, recursive = TRUE, showWarnings = FALSE)
      matched <- scope$cells[match(normalise_cell(scope$requested), normalise_cell(scope$cells))]
      membership_index <- membership_index + 1L
      membership_rows[[membership_index]] <- data.frame(
        contrast_id = contrast$contrast_id, scope_id = scope$id, scope_label = scope$label,
        scope_type = scope$type, requested_cell_type = scope$requested,
        matched_cell_type = matched, present = !is.na(matched)
      )
      scoped <- contrast_evidence |> dplyr::filter(cell_type %in% scope$cells)
      nodes <- if (nrow(scoped)) {
        summarise_nodes(scoped, ontology, scope)
      } else data.frame(ont_id = character())
      n_significant_nodes <- nrow(nodes)
      scope_note <- if (length(scope$missing)) {
        paste0("Partial scope: ", length(scope$cells), "/", length(scope$requested),
          " requested populations present in the significant input.")
      } else paste0(length(scope$cells), " cell populations in this scope.")
      scope_metadata <- data.frame(contrast_id = contrast$contrast_id, comparison = contrast$comparison,
        case = contrast$case, reference = contrast$reference,
        scope_id = scope$id, scope_label = scope$label, scope_type = scope$type,
        n_requested_cell_types = length(scope$requested),
        n_matched_cell_types_in_significant_input = length(scope$cells),
        requested_cell_types = collapse_values(scope$requested),
        matched_cell_types = collapse_values(scope$cells),
        missing_cell_types_in_significant_input = collapse_values(scope$missing),
        scope_note = scope_note, symmetric_NES_colour_limit = colour_limit,
        node_count_size_limit = size_limit, mean_NES_population = "significant cells only",
        depth_definition = "maximum root path in full parent/subpathway hierarchy",
        ontology_source = as.character(ontology$source)
      )
      write_csv(scope_metadata, path(directory, "scope_metadata.csv"))
      status <- "skipped_no_mapped_significant_terms"
      error_message <- ""
      n_edges <- n_dashed <- 0L
      if (n_significant_nodes) {
        message("Building DAG: ", contrast$comparison, " / ", scope$label,
          " (", n_significant_nodes, " significant terms)")
        if (opt$include_root && !db$root_id %in% nodes$ont_id) {
          root <- data.frame(ont_id = db$root_id, ont_term = db$root_label,
            mean_NES = NA_real_, mean_abs_NES = NA_real_, min_NES = NA_real_,
            max_NES = NA_real_, sd_NES = NA_real_, n_significant_cell_types = 0L,
            n_positive_cells = 0L, n_negative_cells = 0L, best_q = NA_real_,
            significant_cell_types = "", significant_pathway_labels = "",
            positive_fraction = NA_real_, mixed_direction = FALSE,
            is_significant = FALSE, scope_id = scope$id, scope_label = scope$label,
            scope_type = scope$type, n_scope_cell_types_in_significant_input = length(scope$cells),
            depth_min = 0L, depth_max = 0L)
          nodes <- dplyr::bind_rows(root, nodes)
        }
        tryCatch({
          edges <- compress_ont_edges(nodes$ont_id, ontology$edges, nodes$ont_id[nodes$is_significant])
          nodes <- layout_nodes(nodes, edges)
          edges <- edges |>
            dplyr::mutate(scope_id = scope$id, scope_label = scope$label,
              contrast_id = contrast$contrast_id) |>
            dplyr::left_join(nodes |> dplyr::select(parent_ont_id = ont_id,
              parent_term = ont_term), by = "parent_ont_id") |>
            dplyr::left_join(nodes |> dplyr::select(child_ont_id = ont_id,
              child_term = ont_term), by = "child_ont_id")
          write_csv(nodes, path(directory, "nodes.csv"))
          write_csv(edges, path(directory, "edges.csv"))
          write_csv(scoped, path(directory, "significant_cell_evidence.csv"))
          title <- paste(scope$label, contrast$comparison, sep = " | ")
          write_dag_html(nodes, edges, path(directory, "DAG.html"), title,
            colour_limit, size_limit, scope_note)
          write_static_dag(nodes, edges, directory, title, colour_limit, size_limit,
            opt$label_top, scope_note)
          expected_files <- path(directory, c("DAG.html", "DAG.pdf", "DAG.svg", "nodes.csv", "edges.csv"))
          if (any(!file.exists(expected_files)) ||
              any(file.info(expected_files)$size == 0L)) {
            stop("One or more graph exports are missing or empty.")
          }
          n_edges <- nrow(edges)
          n_dashed <- sum(edges$line_style == "dashed")
          status <- if (length(scope$missing)) "completed_partial" else "completed"
        }, error = function(e) {
          status <<- "failed"
          error_message <<- conditionMessage(e)
          warning("Scope failed: ", scope$label, ": ", error_message)
        })
      }
      run_index <- run_index + 1L
      manifest_rows[[run_index]] <- dplyr::bind_cols(scope_metadata, data.frame(
        status = status, error_message = error_message, n_significant_ONT_terms = n_significant_nodes,
        n_displayed_nodes_including_root = if (n_significant_nodes) nrow(nodes) else 0L,
        n_edges = n_edges, n_dashed_edges = n_dashed, output_directory = directory,
        html = if (grepl("^completed", status)) path(directory, "DAG.html") else ""
      ))
      write_csv(dplyr::bind_rows(manifest_rows), path(opt$output, "scope_run_manifest.csv"))
    }
  }
  write_csv(dplyr::bind_rows(membership_rows), path(opt$output, "scope_cell_type_manifest.csv"))
  write_graph_index(dplyr::bind_rows(manifest_rows), opt$output)
  write_csv(contrasts, path(opt$output, "comparisons.csv"))
  parameters <- data.frame(parameter = names(opt),
    value = vapply(opt, function(x) paste(x, collapse = ";"), character(1)))
  parameters <- dplyr::bind_rows(parameters, data.frame(
    parameter = c("ontology_source", "colour_limit", "size_limit",
      "original_input_rows", "significant_input_rows", "unique_mapped_ONT_cell_rows",
      "unmapped_or_ambiguous_pathway_labels"),
    value = as.character(c(ontology$source, colour_limit, size_limit, nrow(input),
      nrow(filtered), nrow(evidence), n_omitted_terms))))
  write_csv(parameters, path(opt$output, "run_parameters.csv"))
  input_files <- unique(c(opt$input, stats::na.omit(c(opt$mapping, opt$hierarchy_rds))))
  write_csv(data.frame(file = input_files, md5 = unname(tools::md5sum(input_files))),
    path(opt$output, "input_checksums.csv"))
  writeLines(capture.output(utils::sessionInfo()), path(opt$output, "sessionInfo.txt"))
  failed <- dplyr::bind_rows(manifest_rows) |> dplyr::filter(status == "failed")
  if (nrow(failed)) stop(nrow(failed), " DAG scope(s) failed; inspect scope_run_manifest.csv.")
  message("Significant pathway DAGs completed: ", opt$output,
    "\nOpen index.html in a browser. Full results: scope_run_manifest.csv")
}

if (sys.nframe() == 0L) pathway_cli("dags", significant_dags)
