# minimal lineage DAG
minimal_lineage <- function(
    sinks,
    sources = NULL,
    include_imports = TRUE,
    imports_order = 1,
    reduce_transitive = TRUE
){
  stopifnot(length(sinks) >= 1)
  
  suppressPackageStartupMessages({
    library(targets)
    library(igraph)
    library(dplyr)
    library(visNetwork)
  })
  
  net <- tar_network(
    # callr_function = NULL,
    targets_only   = !include_imports
  )
  nodes <- net$vertices
  edges <- net$edges[, c("from","to")]
  
  g <- igraph::graph_from_data_frame(edges, directed = TRUE, vertices = nodes)
  
  # ancestors of the sink(s) + the sink(s)
  anc <- unique(unlist(igraph::subcomponent(g, sinks, mode = "in")))
  keep <- unique(c(sinks, V(g)$name[anc]))

  # only nodes on path
  if (!is.null(sources)) {
    src <- intersect(sources, V(g)$name)
    if (length(src)) {
      reach_from_src <- unique(unlist(lapply(src, function(s)
        igraph::subcomponent(g, s, mode = "out")
      )))
      keep <- intersect(keep, V(g)$name[reach_from_src])
    }
  }
  
  if (include_imports) {
    vids_keep   <- igraph::V(g)[name %in% keep]
    parent_vids <- unique(unlist(igraph::neighborhood(g, order = imports_order,
                                                      nodes = vids_keep, mode = "in")))
    keep <- unique(c(keep, igraph::V(g)$name[parent_vids]))
  }
  
  g_sub <- igraph::induced_subgraph(g, vids = keep)
  
  # transitive reduction
  if (reduce_transitive) {
    drop <- which(sapply(igraph::E(g_sub), function(e){
      uv <- igraph::ends(g_sub, e)
      u <- uv[1]; v <- uv[2]
      g_tmp <- igraph::delete_edges(g_sub, e)
      length(igraph::all_simple_paths(g_tmp, from = u, to = v, mode = "out")) > 0
    }))
    if (length(drop)) g_sub <- igraph::delete_edges(g_sub, drop)
  }
  # data
  line <- list(
    nodes = nodes %>% filter(name %in% igraph::V(g_sub)$name),
    edges = igraph::as_data_frame(g_sub, what = "edges")
  )
  # nodes
  nodes_vn <- as.data.frame(line$nodes, stringsAsFactors = FALSE)
  nodes_vn$id    <- nodes_vn$name
  nodes_vn$label <- nodes_vn$name
  nodes_vn$group <- nodes_vn$type
  
  secs  <- nodes_vn$seconds; secs[is.na(secs)] <- 0
  bytes <- nodes_vn$bytes;   bytes[is.na(bytes)] <- 0
  nodes_vn$title <- paste0(
    "<b>", nodes_vn$name, "</b>",
    "<br>type: ", nodes_vn$type,
    "<br>status: ", nodes_vn$status,
    "<br>secs: ", round(secs, 2),
    "<br>bytes: ", format(bytes, big.mark = ",")
  )
  
  # cols for visnet
  nodes_vn <- nodes_vn[, c("id", "label", "group", "title")]
  
  # edges
  edges_vn <- as.data.frame(line$edges, stringsAsFactors = FALSE)
  edges_vn$from <- as.character(edges_vn$from)
  edges_vn$to   <- as.character(edges_vn$to)
  
  # graph
  vn <- visNetwork(nodes_vn, edges_vn, main = sprintf("Minimal lineage to %s", sinks))
  vn <- visEdges(vn, arrows = "to")
  vn <- visOptions(vn, highlightNearest = TRUE, nodesIdSelection = TRUE)
  vn <- visHierarchicalLayout(vn, direction = "LR", sortMethod = "directed")
  vn <- visLegend(vn)
  vn
}

# helper for safe extraction
`%||%` <- function(x, default) {
  if (is.null(x) || length(x) == 0 || is.na(x)) default else x
}

# ensure parent dir for a file path
ensure_parent_dir <- function(path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

# compute model performance
get_performance_metric <- function(rfsrc_model, data, time_col = "time", status_col = "status") {
  
  if (missing(rfsrc_model) || missing(data)) {
    stop("Both rfsrc_model and data are required")
  }
  
  if (!time_col %in% names(data) || !status_col %in% names(data)) {
    stop("time_col and status_col must exist in data")
  }
  

  if (!requireNamespace("randomForestSRC", quietly = TRUE)) {
    stop("randomForestSRC package is required for concordance index calculation")
  }
  

  if (is.null(rfsrc_model$predicted.oob)) {
    stop("Model must have out-of-bag predictions")
  }
  
  preds <- rfsrc_model$predicted.oob
  
  # compute c-index
  cindex_val <- tryCatch({
    1 - randomForestSRC::get.cindex(data[[time_col]], data[[status_col]], preds)
  }, error = function(e) {
    warning("Could not calculate concordance index: ", e$message)
    NA
  })
  
  # get out-of-bag error
  err_rate <- if (!is.null(rfsrc_model$err.rate) && !is.null(rfsrc_model$ntree)) {
    rfsrc_model$err.rate[rfsrc_model$ntree]
  } else {
    NA
  }
  
  return(list(
    cindex = cindex_val,
    oob_error = err_rate
  ))
}

# collect metric vectors
.get_metric_vec <- function(results_list, model, what = c("c_index","crps")) {
  what <- match.arg(what)
  vals <- lapply(results_list, function(r) {
    if (is.null(r)) return(NA_real_)
    m <- r[[paste0(model, "_test_metrics")]]
    if (is.null(m)) return(NA_real_)
    if (what == "c_index") m$c_index else (m$brier$crps.std %||% NA_real_)
  })
  v <- as.numeric(vals)
  v[is.finite(v)]
}

# summarise CIs
summarise_bootstrap_CI <- function(results_list, probs = c(0.025, 0.5, 0.975)) {
  if (missing(results_list) || length(results_list) == 0) {
    stop("results_list is required and cannot be empty")
  }
  models <- c("clinical", "proteomic", "combined")
  rows <- lapply(models, function(m) {
    cidx <- .get_metric_vec(results_list, m, "c_index")
    crps <- .get_metric_vec(results_list, m, "crps")

    if (length(cidx) == 0 || all(is.na(cidx))) {
      c_ci <- rep(NA_real_, length(probs))
    } else {
      c_ci <- as.numeric(quantile(cidx, probs = probs, na.rm = TRUE))
    }
    if (length(crps) == 0 || all(is.na(crps))) {
      r_ci <- rep(NA_real_, length(probs))
    } else {
      r_ci <- as.numeric(quantile(crps, probs = probs, na.rm = TRUE))
    }
    data.frame(
      model = m,
      cindex_median = c_ci[2], cindex_low = c_ci[1], cindex_high = c_ci[3],
      crps_median   = r_ci[2], crps_low   = r_ci[1], crps_high   = r_ci[3],
      n_rep = length(cidx)
    )
  })
  do.call(rbind, rows)
}

# stratified replicates indices
stratified_bootstrap_indices <- function(y, seed = NULL, p = 0.8) {
  if (missing(y)) {
    stop("Argument 'y' is required")
  }

  if (length(y) == 0) {
    stop("'y' cannot be empty")
  }
  

  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  y_indices <- seq_along(y)
  strata_list <- split(y_indices, y)
  
  train_idx <- unlist(lapply(strata_list, function(stratum_indices) {
    n_train <- round(p * length(stratum_indices))
    if (n_train == 0) n_train <- 1
    sample(stratum_indices, size = n_train)
  }), use.names = FALSE)
  
  test_idx <- setdiff(y_indices, train_idx)
  
  return(list(
    train = train_idx,
    test = test_idx
  ))
}

# copmute egfr creat (CKD-EPI 2021)
eGFR_creatinine <- function(creatinine, age, sex) {
  if (missing(creatinine) || missing(age) || missing(sex)) {
    stop("All arguments (creatinine, age, sex) are required")
  }
  
  if (!is.numeric(creatinine) || !is.numeric(age)) {
    stop("creatinine and age must be numeric")
  }
  
  if (any(creatinine <= 0, na.rm = TRUE)) {
    stop("creatinine values must be positive")
  }
  
  if (any(age <= 0, na.rm = TRUE)) {
    stop("age values must be positive")
  }
  

  sex <- tolower(trimws(sex))
  if (!all(sex %in% c("female", "male"), na.rm = TRUE)) {
    stop("sex must be 'female' or 'male'")
  }
  
  creatinine_mg_dl <- creatinine / 88.4
  

  k <- ifelse(sex == "female", 0.7, 0.9)
  alpha <- ifelse(creatinine_mg_dl <= k, 
                  ifelse(sex == "female", -0.241, -0.302),
                  -1.2)
  adjustment <- ifelse(sex == "female", 1.012, 1)
  
  eGFR <- 142 * pmin(creatinine_mg_dl / k, 1)^alpha * 
    pmax(creatinine_mg_dl / k, 1)^(-1.2) * 
    0.9938^age * adjustment
  
  return(eGFR)
}

# copmute egfr cysc (CKD-EPI 2012)
eGFR_cystatin_c <- function(cystatin_c, age, sex) {
  if (missing(cystatin_c) || missing(age) || missing(sex)) {
    stop("All arguments (cystatin_c, age, sex) are required")
  }
  
  if (!is.numeric(cystatin_c) || !is.numeric(age)) {
    stop("cystatin_c and age must be numeric")
  }
  
  if (any(cystatin_c <= 0, na.rm = TRUE)) {
    stop("cystatin_c values must be positive")
  }
  
  if (any(age <= 0, na.rm = TRUE)) {
    stop("age values must be positive")
  }
  

  sex <- tolower(trimws(sex))
  if (!all(sex %in% c("female", "male"), na.rm = TRUE)) {
    stop("sex must be 'female' or 'male'")
  }
  

  adjustment <- ifelse(sex == "female", 0.932, 1)
  
  eGFR <- 133 * pmin(cystatin_c / 0.8, 1)^(-0.499) * 
    pmax(cystatin_c / 0.8, 1)^(-1.328) * 
    0.996^age * adjustment
  
  return(eGFR)
}

# run DE using limma
run_limma_analysis <- function(proteins_data, 
                               design, 
                               correction_type,
                               contrast_names = c(treatment = "variableGraft_Failure", control = "variableControl"),
                               output_dir = "results",
                               p_threshold = 0.05,
                               fc_threshold = log2(1.5)) {
  
  if (missing(proteins_data) || missing(design) || missing(correction_type)) {
    stop("proteins_data, design, and correction_type are required arguments")
  }
  
  # validate design matrix
  if (!all(contrast_names %in% colnames(design))) {
    missing_contrasts <- setdiff(contrast_names, colnames(design))
    stop("Contrast columns not found in design matrix: ", paste(missing_contrasts, collapse = ", "))
  }

  required_packages <- c("limma", "ggplot2", "ggrepel")
  missing_packages <- setdiff(required_packages, rownames(installed.packages()))
  if (length(missing_packages) > 0) {
    stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
  }

  suppressPackageStartupMessages({
    library(limma)
    library(ggplot2)
    library(ggrepel)
  })
  
  # fit
  fit <- lmFit(proteins_data, design)
  
  # contrast matrix
  contrast_formula <- paste0(contrast_names["treatment"], " - ", contrast_names["control"])
  contrast_matrix <- makeContrasts(
    contrasts = contrast_formula, 
    levels = design
  )
  colnames(contrast_matrix) <- "kidney"
  
  # fit + empirical Bayes
  fit <- contrasts.fit(fit, contrast_matrix)
  fit <- eBayes(fit, robust = FALSE)
  
  # extract results
  de_results <- topTable(
    fit, 
    adjust = "fdr", 
    sort.by = "B", 
    number = Inf, 
    coef = "kidney", 
    confint = TRUE
  )
  de_results <- as.data.frame(de_results)
  
  # gene symbols
  de_results$hgnc_symbol <- rownames(de_results)
  rownames(de_results) <- seq_len(nrow(de_results))
  
  # assign significance
  de_results$significance <- ifelse(
    de_results$adj.P.Val < p_threshold & de_results$logFC < -fc_threshold, 
    "Decreased",
    ifelse(
      de_results$adj.P.Val < p_threshold & de_results$logFC > fc_threshold, 
      "Increased", 
      "Not Significant"
    )
  )
  
  return(de_results)
}

# volcano plot
create_volcano_plot <- function(de_results, correction_type, p_threshold, fc_threshold) {
  
  # base
  p <- ggplot(de_results, aes(x = logFC, y = -log10(adj.P.Val), 
                              color = significance, label = hgnc_symbol)) +
    geom_point(size = 4, alpha = 0.7) +
    scale_color_manual(
      values = c("Increased" = "#E31A1C", "Decreased" = "#1F78B4", "Not Significant" = "#CCCCCC"),
      name = "Regulation"
    ) +
    geom_text_repel(
      data = subset(de_results, significance != "Not Significant"),
      size = 6,
      max.overlaps = 15,
      box.padding = 0.3,
      point.padding = 0.3
    ) +
    geom_hline(yintercept = -log10(p_threshold), linetype = "dashed", color = "black", alpha = 0.7) +
    geom_vline(xintercept = c(fc_threshold, -fc_threshold), linetype = "dashed", color = "black", alpha = 0.7) +
    labs(
      title = paste("Volcano Plot - Differential Expression (", correction_type, ")", sep = ""),
      x = "Log Fold Change",
      y = "-Log10 Adjusted P-Value"
    ) +
    coord_cartesian(xlim = c(-2.5, 2.5))
  
  return(p)
}


# boruta fs with replicated subsampling
boruta_feature_selection <- function(proteins_data,
                                     time_var,
                                     event_status,
                                     n_bootstrap = 100,
                                     knn_k = 5,
                                     boruta_max_runs = 500,
                                     seed = NULL,
                                     workers = 1,
                                     verbose = TRUE) {
  
  workers <- max(1, workers) 
  
  if (missing(proteins_data) || missing(time_var) || missing(event_status)) {
    stop("proteins_data, time_var, and event_status are required arguments")
  }
  
  if (nrow(proteins_data) != length(time_var) || nrow(proteins_data) != length(event_status)) {
    stop("Dimensions of proteins_data, time_var, and event_status must match")
  }

  required_packages <- c("Boruta", "survival", "impute", "future.apply", "future")
  missing_packages <- setdiff(required_packages, rownames(installed.packages()))
  if (length(missing_packages) > 0) {
    stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
  }

  suppressPackageStartupMessages({
    library(Boruta)
    library(survival)
    library(impute)
    library(future.apply)
  })
  
  # parallel backend (crew)
  future::plan(future::multisession, workers = workers)
  on.exit(future::plan(future::sequential))
  
  if (verbose) {
    message("Boruta bootstrap (", n_bootstrap, " iters, ", workers, " worker(s))")
  }

  selected_features <- vector("list", n_bootstrap)
  train_indices <- vector("list", n_bootstrap)
  test_indices <- vector("list", n_bootstrap)
  
  if (verbose) {
    message("Starting Boruta feature selection with ", n_bootstrap, " bootstrap iterations")
  }
  
  run <- function(bootstraps){
    future.apply::future_lapply(
      bootstraps,
      function(i) {
        current_seed <- if (is.null(seed)) i else seed + i
        set.seed(current_seed)
        
        splits <- stratified_bootstrap_indices(
          y   = event_status,
          seed = current_seed
        )
        train_idx <- splits$train
        test_idx  <- splits$test
        
        train_proteins <- proteins_data[train_idx, , drop = FALSE]
        knn_imputed <- tryCatch(
          impute::impute.knn(as.matrix(train_proteins), k = knn_k)$data[, seq_len(ncol(train_proteins))],
          error = function(e) train_proteins
        )
        
        boruta_data <- data.frame(
          time   = time_var[train_idx],
          status = event_status[train_idx],
          knn_imputed
        )
        
        boruta_result <- tryCatch({
          boruta_model <- Boruta::Boruta(
            survival::Surv(time, status) ~ .,
            data    = boruta_data,
            doTrace = 0,
            maxRuns = boruta_max_runs
          )
          TentativeRoughFix(boruta_model)
        }, error = function(e) NULL)
        
        selected_attrs <- if (!is.null(boruta_result))
          setdiff(getSelectedAttributes(boruta_result, withTentative = FALSE),
                  c("time", "status")) else character(0)
        list(selected_attrs = selected_attrs,
             train_idx      = train_idx,
             test_idx       = test_idx)
      },
      future.seed = TRUE,
      future.scheduling = workers
    )
  }
  
  results_list <- run(seq_len(n_bootstrap))
  
  # extract results
  selected_features <- lapply(results_list, `[[`, "selected_attrs")
  train_indices     <- lapply(results_list, `[[`, "train_idx")
  test_indices      <- lapply(results_list, `[[`, "test_idx")
  
  # feature selection freq
  all_selected <- unlist(selected_features)
  all_selected <- all_selected[!all_selected %in% c("time", "status")]
  feature_counts <- table(all_selected)
  
  if (verbose) {
    message("Boruta feature selection completed")
    message("Total unique features selected: ", length(feature_counts))
  }
  
  return(list(
    feature_counts = feature_counts,
    selected_features = selected_features,
    train_indices = train_indices,
    test_indices = test_indices
  ))
}


# forward selection
forward_selection <- function(train_data,
                              test_data = NULL,
                              time_col = "time",
                              status_col = "status",
                              clinical_vars,
                              all_proteins,
                              metric = "oob_error",
                              threshold = 0.001,
                              max_proteins = 50,
                              n_trees = 200,
                              verbose = TRUE,
                              seed = 42) {
  
  if (missing(train_data) || missing(clinical_vars) || missing(all_proteins)) {
    stop("train_data, clinical_vars, and all_proteins are required")
  }
  
  if (!time_col %in% names(train_data) || !status_col %in% names(train_data)) {
    stop("time_col and status_col must exist in train_data")
  }
  
  if (!all(clinical_vars %in% names(train_data))) {
    missing_vars <- setdiff(clinical_vars, names(train_data))
    stop("Missing clinical variables in train_data: ", paste(missing_vars, collapse = ", "))
  }
  
  if (!metric %in% c("oob_error", "cindex")) {
    stop("metric must be either 'oob_error' or 'cindex'")
  }

  if (!requireNamespace("randomForestSRC", quietly = TRUE)) {
    stop("randomForestSRC package is required")
  }
  
  # init
  selected_proteins <- character(0)
  candidate_proteins <- intersect(all_proteins, names(train_data))
  improvement <- TRUE
  
  if (verbose) {
    message("Starting forward selection with ", length(candidate_proteins), " candidate proteins")
  }
  
  # fit base model with clinical data
  current_formula <- as.formula(
    paste0("Surv(", time_col, ", ", status_col, ") ~ ",
           paste(clinical_vars, collapse = " + "))
  )
  
  current_model <- tryCatch({
    randomForestSRC::rfsrc(current_formula, data = train_data, ntree = n_trees, membership = TRUE, seed = seed)
  }, error = function(e) {
    stop("Failed to fit base clinical model: ", e$message)
  })
  
  current_performance <- get_performance_metric(current_model, train_data)[[metric]]
  
  if (verbose) {
    message("Base model performance (", metric, "): ", round(current_performance, 4))
  }
  
  # iteratively prot selection
  iteration <- 0
  while (improvement && length(candidate_proteins) > 0 && length(selected_proteins) < max_proteins) {
    iteration <- iteration + 1
    improvement <- FALSE
    best_feature <- NULL
    best_performance <- current_performance
    
    if (verbose) {
      message("Forward selection iteration ", iteration, " (", length(candidate_proteins), " candidates)")
    }
    
    for (protein in candidate_proteins) {
      test_formula <- as.formula(
        paste0("Surv(", time_col, ", ", status_col, ") ~ ",
               paste(c(clinical_vars, selected_proteins, protein), collapse = " + "))
      )
      
      test_model <- tryCatch({
        randomForestSRC::rfsrc(test_formula, data = train_data, ntree = n_trees, membership = TRUE, seed = seed)
      }, error = function(e) {
        if (verbose) {
          warning("Failed to fit model with protein ", protein, ": ", e$message)
        }
        return(NULL)
      })
      
      if (is.null(test_model)) next
      
      test_performance <- get_performance_metric(test_model, train_data)[[metric]]
      
      # improvement?
      improved <- if (metric == "oob_error") {
        test_performance < (best_performance - threshold)
      } else {
        test_performance > (best_performance + threshold)
      }
      
      if (improved) {
        best_performance <- test_performance
        best_feature <- protein
      }
    }
    
    # update if improvement
    if (!is.null(best_feature)) {
      if (verbose) {
        message("Adding feature: ", best_feature, 
                " (new ", metric, ": ", round(best_performance, 4), ")")
      }
      
      selected_proteins <- c(selected_proteins, best_feature)
      candidate_proteins <- setdiff(candidate_proteins, best_feature)
      current_performance <- best_performance
      improvement <- TRUE
    }
  }
  
  # fit
  final_formula <- as.formula(
    paste0("Surv(", time_col, ", ", status_col, ") ~ ",
           paste(c(clinical_vars, selected_proteins), collapse = " + "))
  )
  
  final_model <- randomForestSRC::rfsrc(final_formula, data = train_data, ntree = n_trees, seed = seed)
  
  if (verbose) {
    message("Forward selection completed. Selected ", length(selected_proteins), " proteins")
  }
  
  return(list(
    final_model = final_model,
    selected_proteins = selected_proteins,
    final_performance = current_performance
  ))
}

# prepare impute
prepare_imputed_data <- function(sample_data, proteomic_signature, clinical_parameters,
                                 time_var, status_var, knn_k, verbose) {
  
  if (verbose) {
    message("  Performing KNN imputation...")
  }
  
  protein_data <- sample_data[, proteomic_signature, drop = FALSE]
  

  imputed_proteins <- tryCatch({
    impute::impute.knn(as.matrix(protein_data), k = knn_k)$data[, seq_len(ncol(protein_data))]
  }, error = function(e) {
    warning("KNN imputation failed: ", e$message)
    return(NULL)
  })
  
  if (is.null(imputed_proteins)) {
    return(NULL)
  }
  
  combined_data <- data.frame(
    time = sample_data[[time_var]],
    status = sample_data[[status_var]],
    imputed_proteins,
    sample_data[, clinical_parameters, drop = FALSE]
  )
  
  return(combined_data)
}

# fit RSF models
fit_rsf_models <- function(train_data, rfsrc_formulas, clinical_parameters,
                           proteomic_signature, n_trees, threshold, max_proteins, verbose, seed = 42) {
  
  models <- list()
  
  # clinical-only
  if (verbose) message("  Fitting clinical-only model...")
  models$clinical <- tryCatch({
    randomForestSRC::rfsrc(rfsrc_formulas$clinical, data = train_data, ntree = n_trees, membership = TRUE, seed = seed)
  }, error = function(e) {
    warning("Failed to fit clinical model: ", e$message)
    return(NULL)
  })
  
  # proteomics-only
  if (verbose) message("  Fitting proteomics-only model...")
  models$proteomic <- tryCatch({
    randomForestSRC::rfsrc(rfsrc_formulas$proteomic, data = train_data, ntree = n_trees, membership = TRUE, seed = seed)
  }, error = function(e) {
    warning("Failed to fit proteomic model: ", e$message)
    return(NULL)
  })
  
  # combined
  if (verbose) message("  Fitting combined model...")
  models$combined <- tryCatch({
    randomForestSRC::rfsrc(rfsrc_formulas$combined, data = train_data, ntree = n_trees, membership = TRUE, seed = seed)
  }, error = function(e) {
    warning("Failed to fit combined model: ", e$message)
    return(NULL)
  })
  
  # start forward selection
  if (verbose) message("  Performing forward selection...")
  forward_result <- tryCatch({
    forward_selection(
      train_data = train_data,
      time_col = "time",
      status_col = "status",
      clinical_vars = clinical_parameters,
      all_proteins = proteomic_signature,
      metric = "oob_error",
      threshold = threshold,
      max_proteins = max_proteins,
      verbose = FALSE
    )
  }, error = function(e) {
    warning("Forward selection failed: ", e$message)
    return(NULL)
  })
  
  if (!is.null(forward_result)) {
    models$forward <- forward_result$final_model
    models$forward_selected_proteins <- forward_result$selected_proteins
  } else {
    models$forward <- NULL
    models$forward_selected_proteins <- character(0)
  }
  

  if (is.null(models$clinical) || is.null(models$proteomic) || is.null(models$combined)) {
    return(NULL)
  }
  
  return(models)
}

# evaluate performance on both sets
evaluate_model_performance <- function(models, train_data, test_data, verbose) {
  
  if (verbose) message("  Evaluating model performance...")
  
  results <- list()
  
  # models
  model_names <- c("clinical", "proteomic", "combined", "forward")
  
  for (model_name in model_names) {
    model <- models[[model_name]]
    
    if (is.null(model)) {
      results[[paste0(model_name, "_train_metrics")]] <- list(c_index = NA, brier = list(crps.std = NA))
      results[[paste0(model_name, "_test_metrics")]] <- list(c_index = NA, brier = list(crps.std = NA))
      next
    }
    
    # train preds
    train_preds <- tryCatch({
      predict(model)$predicted
    }, error = function(e) {
      warning("Failed to get training predictions for ", model_name, ": ", e$message)
      return(NULL)
    })
    
    # test preds
    test_preds <- tryCatch({
      predict(model, newdata = test_data)$predicted
    }, error = function(e) {
      warning("Failed to get test predictions for ", model_name, ": ", e$message)
      return(NULL)
    })
    
    # train
    if (!is.null(train_preds)) {
      train_cindex <- tryCatch({
        1 - randomForestSRC::get.cindex(train_data$time, train_data$status, train_preds)
      }, error = function(e) { NA })
      
      train_brier <- tryCatch({
        randomForestSRC::get.brier.survival(model, cens.model = "km")
      }, error = function(e) { list(crps.std = NA) })
      
      results[[paste0(model_name, "_train_metrics")]] <- list(
        c_index = train_cindex,
        brier = train_brier
      )
    } else {
      results[[paste0(model_name, "_train_metrics")]] <- list(c_index = NA, brier = list(crps.std = NA))
    }
    
    # test
    if (!is.null(test_preds)) {
      test_cindex <- tryCatch({
        1 - randomForestSRC::get.cindex(test_data$time, test_data$status, test_preds)
      }, error = function(e) { NA })
      
      test_brier <- tryCatch({
        test_pred_obj <- predict(model, newdata = test_data)
        randomForestSRC::get.brier.survival(test_pred_obj, cens.model = "km")
      }, error = function(e) { list(crps.std = NA) })
      
      results[[paste0(model_name, "_test_metrics")]] <- list(
        c_index = test_cindex,
        brier = test_brier
      )
    } else {
      results[[paste0(model_name, "_test_metrics")]] <- list(c_index = NA, brier = list(crps.std = NA))
    }
  }
  
  # forward selection
  if (!is.null(models$forward_selected_proteins)) {
    results$forward_selected_proteins <- models$forward_selected_proteins
  } else {
    results$forward_selected_proteins <- character(0)
  }
  
  return(results)
}

# run RSF with bootstrap validation
run_rsf_models <- function(data,
                           clinical_vars,
                           proteomic_signature,
                           boruta_selection_results,
                           n_trees = 200,
                           threshold = 0.001,
                           max_proteins = 50,
                           seed = 123,
                           workers = 1,
                           verbose = TRUE) {
  
  if (missing(data) || missing(clinical_vars) || missing(proteomic_signature) || 
      missing(boruta_selection_results)) {
    stop("All main arguments are required")
  }

  workers <- max(1, workers) 

  set.seed(seed)
  
  if (verbose) {
    message("Starting RSF models with ", workers, " worker(s)")
    start_time <- Sys.time()
  }

  required_packages <- c("randomForestSRC", "survival", "impute", "future.apply", "future")
  missing_packages <- setdiff(required_packages, rownames(installed.packages()))
  if (length(missing_packages) > 0) {
    stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
  }

  suppressPackageStartupMessages({
    library(future.apply)
    library(survival)
    library(randomForestSRC)
    library(impute)
  })
  
  rfsrc_formulas <- list(
    clinical = as.formula(paste0("Surv(time, status) ~ ",
                                 paste(clinical_vars, collapse = " + "))),
    proteomic = as.formula(paste0("Surv(time, status) ~ ",
                                  paste(proteomic_signature, collapse = " + "))),
    combined = as.formula(paste0("Surv(time, status) ~ ",
                                 paste(c(clinical_vars, proteomic_signature), collapse = " + ")))
  )
  
  n_iterations <- length(boruta_selection_results$train_indices)
  
  split_seeds <- seed + 1:n_iterations
  
  # parallel backend (crew)
  future::plan(future::multisession, workers = workers)
  on.exit(future::plan(future::sequential))
  
  # parallel function
  run_parallel_bootstrap <- function() {
    future.apply::future_lapply(
      seq_len(n_iterations),
      function(i) {
        set.seed(split_seeds[i])
        
        # train/test splits
        train_idx <- boruta_selection_results$train_indices[[i]]
        test_idx <- setdiff(seq_len(nrow(data)), train_idx)
        
        boot_sample <- data[train_idx, ]
        oob_sample <- data[test_idx, ]
        
        # knn imputation separate
        train_data <- prepare_imputed_data(boot_sample, proteomic_signature, 
                                           clinical_vars, "time", "status", 
                                           5, FALSE)
        test_data <- prepare_imputed_data(oob_sample, proteomic_signature, 
                                          clinical_vars, "time", "status", 
                                          5, FALSE)
        
        # fit
        models <- fit_rsf_models(train_data, rfsrc_formulas, clinical_vars, 
                                 proteomic_signature, n_trees, threshold, max_proteins, 
                                 FALSE)

        # performance
        performance_results <- evaluate_model_performance(models, train_data, test_data, FALSE)
        
        # store
        result <- performance_results
        result$models <- models
        
        return(result)
      },
      future.seed = TRUE,
      future.scheduling = workers
    )
  }
  
  # run
  results <- run_parallel_bootstrap()
  return(results)
}

# protein selection freq
plot_selection_frequency <- function(selection_df, 
                                     title, 
                                     n_bootstrap,
                                     max_proteins = 40,
                                     plot_width = 6,
                                     plot_height = 8) {
  
  if (missing(selection_df) || missing(title) || missing(n_bootstrap)) {
    stop("selection_df, title, and n_bootstrap are required")
  }
  
  if (!all(c("protein", "freq_selected") %in% names(selection_df))) {
    stop("selection_df must contain 'protein' and 'freq_selected' columns")
  }
  
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 package is required")
  }

  n_display <- min(max_proteins, nrow(selection_df))
  plot_data <- selection_df[seq_len(n_display), ]
  
  # plot
  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = reorder(protein, freq_selected), y = freq_selected)) +
    ggplot2::geom_bar(stat = "identity", fill = "steelblue", alpha = 0.8) +
    ggplot2::coord_flip() +
    # ggplot2::theme_minimal() +
    # ggplot2::theme(
    #   text = ggplot2::element_text(size = 10),
    #   axis.text.y = ggplot2::element_text(size = 8),
    #   plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
    # ) +
    ggplot2::labs(
      title = title,
      x = "Protein",
      y = sprintf("Selection Frequency (out of %d)", n_bootstrap)
    )
  
  return(p)
}

# extract selected
extract_selected_proteins <- function(results_list) {
  
  if (missing(results_list) || length(results_list) == 0) {
    stop("results_list is required and cannot be empty")
  }
  
  selected_proteins <- unlist(lapply(results_list, function(result_item) {
    if (is.null(result_item$forward_selected_proteins)) {
      return(character(0))
    }
    result_item$forward_selected_proteins
  }))
  
  if (length(selected_proteins) == 0) {
    warning("No proteins found in results_list")
    return(data.frame(protein = character(0), freq_selected = integer(0)))
  }
  
  # frequency table
  freq_table <- table(selected_proteins)
  freq_df <- data.frame(
    protein = names(freq_table),
    freq_selected = as.integer(freq_table),
    stringsAsFactors = FALSE
  )
  
  # sort
  freq_df <- freq_df[order(freq_df$freq_selected, decreasing = TRUE), ]
  rownames(freq_df) <- NULL
  
  return(freq_df)
}

# permutation patient-level
run_permutation_tests <- function(model_list,
                                  data_mat,
                                  train_indices,
                                  time,
                                  status,
                                  proteomic_signature,
                                  clinical_parameters,
                                  B_perm = 5000,
                                  seed = 1,
                                  na_mode = c("knn", "impute")) {
  na_mode <- match.arg(na_mode)

  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  if (!requireNamespace("randomForestSRC", quietly = TRUE)) {
    stop("randomForestSRC is required")
  }
  
  # helpers
  get_preds <- function(mod, newdata) {
    if (na_mode == "knn") {
      newdata <- prepare_imputed_data(newdata,
                                      proteomic_signature = proteomic_signature,
                                      clinical_parameters  = clinical_parameters,
                                      time_var = "time", status_var = "status",
                                      knn_k = 5, verbose = FALSE)
    }
    predict(mod, newdata = newdata, na.action = if (na_mode=="impute") "na.impute" else "na.omit")
  }
  
  get_cindex <- function(pred, id) {
    1 - randomForestSRC::get.cindex(time[id], status[id], pred)
  }
  
  get_crps <- function(pred_obj){
    randomForestSRC::get.brier.survival(pred_obj, cens.model = "km")$crps.std
  }
  
  swap_rows <- function(A, B, idx) {
    if (!length(idx)) return(list(A = A, B = B))
    tmp <- A$predicted[idx]
    A$predicted[idx] <- B$predicted[idx]
    B$predicted[idx] <- tmp
    if (!is.null(A$survival)) {
      tmpS <- A$survival[idx, , drop = FALSE]
      A$survival[idx, ] <- B$survival[idx, , drop = FALSE]
      B$survival[idx, ] <- tmpS
    }
    if (!is.null(A$chf)) {
      tmpC <- A$chf[idx, , drop = FALSE]
      A$chf[idx, ] <- B$chf[idx, , drop = FALSE]
      B$chf[idx, ] <- tmpC
    }
    list(A = A, B = B)
  }
  splits <- seq_along(train_indices)
  delta_mat <- matrix(NA_real_, nrow = length(splits), ncol = 6,
                      dimnames = list(NULL,
                                      c("prot_clin_cindex", "comb_clin_cindex", "comb_prot_cindex",
                                        "prot_clin_crps", "comb_clin_crps", "comb_prot_crps")))
  
  stored <- vector("list", length(splits))
  
  # observed
  for (s in splits) {
    train <- train_indices[[s]]
    test  <- setdiff(seq_len(nrow(data_mat)), train)
    
    preds_clin <- get_preds(model_list[[s]]$clinical , data_mat[test, , drop = FALSE])
    preds_prot <- get_preds(model_list[[s]]$proteomic, data_mat[test, , drop = FALSE])
    preds_comb <- get_preds(model_list[[s]]$combined , data_mat[test, , drop = FALSE])
    
    stored[[s]] <- list(
      test = test,
      prot = preds_prot,
      clin = preds_clin,
      comb = preds_comb
    )
    
    c_clin <- get_cindex(preds_clin$predicted, test)
    c_prot <- get_cindex(preds_prot$predicted, test)
    c_comb <- get_cindex(preds_comb$predicted, test)
    
    crps_clin <- get_crps(preds_clin)
    crps_prot <- get_crps(preds_prot)
    crps_comb <- get_crps(preds_comb)
    
    delta_mat[s, ] <- c(c_prot - c_clin,
                        c_comb - c_clin,
                        c_comb - c_prot,
                        crps_prot - crps_clin,
                        crps_comb - crps_clin,
                        crps_comb - crps_prot)
  }
  
  # statistic = mean
  stat_obs <- colMeans(delta_mat, na.rm = TRUE)
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # perm distribution
  perm_stats <- replicate(B_perm, {
    acc <- numeric(6) 
    for (s in splits) {
      test <- stored[[s]]$test

      signs <- sample(c(-1, 1), length(test), replace = TRUE)
      idx_swap <- which(signs == -1)
      
      # proteomic vs clinical
      tmp <- swap_rows(stored[[s]]$prot, stored[[s]]$clin, idx_swap)
      c_prot <- get_cindex(tmp$A$predicted, test)
      c_clin <- get_cindex(tmp$B$predicted, test)
      crps_pc <- get_crps(tmp$A) - get_crps(tmp$B)
      
      # combined vs clinical
      tmp2 <- swap_rows(stored[[s]]$comb, stored[[s]]$clin, idx_swap)
      c_comb <- get_cindex(tmp2$A$predicted, test)
      c_clin2 <- get_cindex(tmp2$B$predicted, test)
      crps_cc <- get_crps(tmp2$A) - get_crps(tmp2$B)
      
      # combined vs proteomic
      tmp3 <- swap_rows(stored[[s]]$comb, stored[[s]]$prot, idx_swap)
      c_comb2 <- get_cindex(tmp3$A$predicted, test)
      c_prot2 <- get_cindex(tmp3$B$predicted, test)
      crps_cp <- get_crps(tmp3$A) - get_crps(tmp3$B)
      
      acc <- acc + c(
        c_prot - c_clin,
        c_comb - c_clin2,
        c_comb2 - c_prot2,
        crps_pc, crps_cc, crps_cp
      )
    }
    acc / length(splits)
  }, simplify = "matrix")
  
  rownames(perm_stats) <- colnames(delta_mat)
  
  p_vals <- (1 + rowSums(abs(perm_stats) >= abs(stat_obs))) / (ncol(perm_stats) + 1)
  
  # print for inspection
  cat("\n================ PERMUTATION TEST RESULTS ================\n")
  cat("Based on", length(splits), "stratified resamples and", B_perm, "permutations\n\n")
  
  cat("C-INDEX COMPARISONS:\n")
  cat(sprintf("%-25s: %7.4f (p = %.4f)%s\n", 
              "Proteomic vs Clinical", 
              stat_obs["prot_clin_cindex"],
              p_vals["prot_clin_cindex"],
              ifelse(p_vals["prot_clin_cindex"] < 0.05, " *", "")))
  
  cat(sprintf("%-25s: %7.4f (p = %.4f)%s\n", 
              "Combined vs Clinical", 
              stat_obs["comb_clin_cindex"],
              p_vals["comb_clin_cindex"],
              ifelse(p_vals["comb_clin_cindex"] < 0.05, " *", "")))
  
  cat(sprintf("%-25s: %7.4f (p = %.4f)%s\n", 
              "Combined vs Proteomic", 
              stat_obs["comb_prot_cindex"],
              p_vals["comb_prot_cindex"],
              ifelse(p_vals["comb_prot_cindex"] < 0.05, " *", "")))
  
  cat("\nCRPS COMPARISONS:\n")
  cat(sprintf("%-25s: %7.4f (p = %.4f)%s\n", 
              "Proteomic vs Clinical", 
              stat_obs["prot_clin_crps"],
              p_vals["prot_clin_crps"],
              ifelse(p_vals["prot_clin_crps"] < 0.05, " *", "")))
  
  cat(sprintf("%-25s: %7.4f (p = %.4f)%s\n", 
              "Combined vs Clinical", 
              stat_obs["comb_clin_crps"],
              p_vals["comb_clin_crps"],
              ifelse(p_vals["comb_clin_crps"] < 0.05, " *", "")))
  
  cat(sprintf("%-25s: %7.4f (p = %.4f)%s\n", 
              "Combined vs Proteomic", 
              stat_obs["comb_prot_crps"],
              p_vals["comb_prot_crps"],
              ifelse(p_vals["comb_prot_crps"] < 0.05, " *", "")))
  
  cat("\n* p < 0.05 indicates statistically significant difference\n")
  cat("Note: Positive C-index differences indicate better performance by the first model\n")
  cat("      Negative CRPS differences indicate better performance by the first model\n")
  cat("===========================================================\n\n")
  
  
  list(statistic = stat_obs,
       perm      = perm_stats,
       p.value   = p_vals)
}

# null distributions
create_null_distribution_plot <- function(perm_differences, observed_difference, title, fill_color) {
  df <- data.frame(diff = perm_differences)
  p <- ggplot(df, aes(x = diff)) +
    geom_histogram(bins = 20, fill = fill_color, color = "black", alpha = 0.7) +
    geom_vline(xintercept = observed_difference, color = "red", linewidth = 1.5, linetype = "dashed") +
    labs(title = title, x = "Difference", y = "Frequency") +
    theme_minimal()
  
  return(p)
}
