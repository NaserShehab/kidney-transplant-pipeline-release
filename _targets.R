# Load required packages
library(targets)
library(tarchetypes)
library(crew)
library(here)

# Define global parameters
n_splits <- 100
n_permutations <- 5000
n_workers_heavy <- 8

# Set target options:
tar_option_set(
  # Load all packages
  packages = unique(renv::dependencies()$Package),
  # Use project renv
  library = renv::paths$library(),
  # Parallel backend with different worker pools
  controller = crew::crew_controller_group(
    # default
    crew::crew_controller_local(name = "default", workers = 1, seconds_idle = 15),
    # heavy computation workers
    crew::crew_controller_local(name = "heavy_crew", workers = n_workers_heavy, seconds_idle = 15)
  )
)

# Run R scripts in R/
tar_source()

# Define pipeline
list(
  # Raw data files
  tar_target(samples_file, here("data", "raw", "samples.txt"), format = "file"),
  tar_target(protein_groups_file, here("data", "raw", "protein_groups.csv"), format = "file"),
  tar_target(protein_metadata_file, here("data", "raw", "protein_groups_metadata.csv"), format = "file"),
  tar_target(ktr_file, here("data", "raw", "2024-014.sav"), format = "file"),
  tar_target(string_mapping_file, here("data","raw","STRING_mapping.csv"), format = "file"),
  
  # Preprocessing
  tar_target(processed_data_list, process_raw_data(samples_file = samples_file, 
                                                   protein_groups_file = protein_groups_file,
                                                   protein_metadata_file = protein_metadata_file,
                                                   ktr_file = ktr_file)),
  
  # DE
  tar_target(de_results_list, run_de_analysis(proteins_data = processed_data_list$proteins_normalized,
                                              clinical_data = processed_data_list$clinical_data_processed,
                                              proteins_metadata = processed_data_list$proteins_metadata)),
  
  # Feature selection
  tar_target(
    boruta_analysis_results,
    feature_selection(
      proteins_data = processed_data_list$proteins_normalized,
      clinical_data_imputed = de_results_list$clinical_data_imputed,
      n_splits = n_splits,
      workers = n_workers_heavy
    ),
    # heavy workers
    resources = tar_resources(crew = tar_resources_crew(controller = "heavy_crew"))
  ),
  
  # Survival
  tar_target(
    survival_model_results,
    train_survival_models(
      proteins_data = processed_data_list$proteins_normalized,
      clinical_data_imputed = de_results_list$clinical_data_imputed,
      boruta_analysis_results = boruta_analysis_results,
      n_splits = n_splits,
      run_sensitivity = FALSE,
      workers = n_workers_heavy
    ),
    resources = tar_resources(crew = tar_resources_crew(controller = "heavy_crew"))
  ),
  
  # Bootstrapped CIs
  tar_target(
    ci_table_file,
    {
      # dependency on dir existence
      list(output_directories)
      
      res <- survival_model_results$main_model_creat_20
      ci_tab <- summarise_bootstrap_CI(res)
      out <- here("results","tables","survival_analysis","ci_creat20.csv")
      ensure_parent_dir(out)
      write.csv(ci_tab, out, row.names = FALSE)
      out
    },
    format = "file"
  ),

  # Permutation test
  tar_target(
    permutation_results,
    run_permutations(
      survival_model_results = survival_model_results$main_model_creat_20,
      boruta_analysis_results = boruta_analysis_results,
      proteins_data = processed_data_list$proteins_normalized,
      clinical_data = de_results_list$clinical_data_imputed,
      proteomic_signature = boruta_analysis_results$protein_signatures$threshold_20,
      n_permutations = n_permutations
    )
  ),
  
  # final outputs
  tar_target(
    output_directories,
    {
      # Output dirs
      dirs <- c(
        here::here("results", "tables", "differential_expression"),
        here::here("results", "plots", "differential_expression"),
        here::here("results", "tables", "feature_selection"),
        here::here("results", "plots", "feature_selection"),
        here::here("results", "tables", "survival_analysis"),
        here::here("results", "plots", "survival_analysis"),
        here::here("results", "plots", "survival_analysis", sprintf("nperm%d_nsplit%d", n_permutations, n_splits)),
        here::here("results","manuscript","figures")
      )
      sapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE)
      return(dirs)
    },
    format = "file"
  ),
  
  # All outputs depend on dir creation
  tar_map(
    values = tibble::tibble(
      name = c("creat", "creat_prot", "cys", "cys_prot")
    ),
    names = "name",
    tar_target(
      de_table_file,
      {
        list(output_directories)
        result_df <- de_results_list[[paste0("de_", name)]]
        file_path <- here("results", "tables", "differential_expression", paste0(name, "_de_results.csv"))
        ensure_parent_dir(file_path)
        write.csv(result_df, file_path, row.names = FALSE)
        return(file_path)
      },
      format = "file"
    ),
    tar_target(
      de_plot_file,
      {
        list(output_directories)
        result_df <- de_results_list[[paste0("de_", name)]]
        p <- create_volcano_plot(de_results = result_df, correction_type = name, p_threshold = 0.05, fc_threshold = log2(1.5))
        file_path <- here("results", "plots", "differential_expression", paste0(name, "_volcano.pdf"))
        ensure_parent_dir(file_path)
        ggsave(file_path, p, width = 7, height = 6)
        return(file_path)
      },
      format = "file"
    )
  ),
  
  tar_target(
    boruta_plot_file,
    {
      list(output_directories)
      file_path <- here("results", "plots", "feature_selection", "boruta_frequency.pdf")
      ensure_parent_dir(file_path)
      ggsave(file_path, boruta_analysis_results$frequency_plot, width = 6, height = 8)
      return(file_path)
    },
    format = "file"
  ),
  
  tar_target(
    boruta_signatures_file,
    {
      list(output_directories)
      file_paths <- unlist(lapply(names(boruta_analysis_results$protein_signatures), function(name) {
        file_path <- here("results", "tables", "feature_selection", paste0("signature_", name, ".csv"))
        ensure_parent_dir(file_path)
        write.csv(data.frame(Protein = boruta_analysis_results$protein_signatures[[name]]), file_path, row.names = FALSE)
        return(file_path)
      }))
      return(file_paths)
    },
    format = "file"
  ),
  
  tar_target(
    fs_plot_file,
    {
      list(output_directories)
      file_path <- here("results", "plots", "survival_analysis", "fs_frequency.pdf")
      ensure_parent_dir(file_path)
      ggsave(file_path, create_fs_frequency_plot(survival_model_results$main_model_creat_20, n_splits), width = 6, height = 8)
      return(file_path)
    },
    format = "file"
  ),
  
  tar_target(
    permutation_outputs,
    {
      list(output_directories)
      output_dir <- here("results", "plots", "survival_analysis", sprintf("nperm%d_nsplit%d", n_permutations, n_splits))
      file_paths <- unlist(lapply(names(permutation_results$p.value), function(comparison_name) {
        p <- create_null_distribution_plot(
          perm_differences = permutation_results$perm[comparison_name, ],
          observed_difference = permutation_results$statistic[comparison_name],
          title = comparison_name,
          fill_color = "skyblue"
        )
        file_path <- file.path(output_dir, paste0(comparison_name, ".pdf"))
        ensure_parent_dir(file_path)
        ggsave(filename = file_path, plot = p, width = 8, height = 6)
        return(file_path)
      }))
      return(file_paths)
    },
    format = "file"
  ),
  
  # manuscript figures
  tar_target(
    manuscript_figures,
    generate_manuscript_figures(
      de_results_list               = de_results_list,
      boruta_analysis_results       = boruta_analysis_results,
      survival_model_results_main   = survival_model_results$main_model_creat_20,
      permutation_results           = permutation_results,
      proteins_data                 = processed_data_list$proteins_normalized,
      clinical_data_imputed         = de_results_list$clinical_data_imputed,
      string_mapping_file           = string_mapping_file,
      n_splits                      = n_splits,
      n_permutations                = n_permutations
    ),
    format = "file"
  ),
  
  # manuscript tables
  tar_target(
    manuscript_tables,
    generate_manuscript_tables(
      de_results_list                 = de_results_list,
      survival_model_results_main     = survival_model_results$main_model_creat_20,
      permutation_results             = permutation_results,
      boruta_analysis_results         = boruta_analysis_results,
      clinical_data_processed         = processed_data_list$clinical_data_processed,
      string_mapping_file             = string_mapping_file,
      n_splits                        = n_splits
    ),
    format = "file"
  )
  
)