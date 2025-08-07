# Main Analysis Script for MRI Abnormalities Analysis
# Author: Csaba Kozma
# Date: 2024

# =============================================================================
# SETUP AND CONFIGURATION
# =============================================================================

# Load required libraries
library(tidyverse)
library(readr)
library(lubridate)
library(pROC)
library(reportROC)
library(ggplot2)
library(ggforce)  # for geom_sina
library(lme4)     # for mixed effects models

# Load configuration and utilities
source("config/config.R")
source("utils/data_processing.R")
source("utils/plotting.R")
source("src/statistical_analysis.R")
source("src/data_processing.R")

# =============================================================================
# MAIN ANALYSIS PIPELINE
# =============================================================================

#' Main analysis pipeline function
#' @param config_path Path to configuration file
#' @param run_bootstrap Whether to run bootstrap analysis
#' @param run_plots Whether to generate plots
#' @return List containing all analysis results
run_main_analysis <- function(config_path = "config/config.R",
                            run_bootstrap = TRUE,
                            run_plots = TRUE) {
  
  cat("Starting MRI Abnormalities Analysis Pipeline\n")
  cat("============================================\n\n")
  
  # Load configuration
  source(config_path)
  
  # ===========================================================================
  # STEP 1: DATA LOADING AND PREPROCESSING
  # ===========================================================================
  
  cat("STEP 1: Loading and preprocessing data...\n")
  
  # Load all data
  data_list <- load_analysis_data()
  
  # Extract data components
  postop_files <- data_list$postop_files
  sub_pop_data <- data_list$sub_pop_data
  data_results <- data_list$data_results
  metadata <- data_list$metadata
  IDs_sub <- data_list$IDs_sub
  ROIs <- data_list$ROIs
  
  # Process resection information
  sub_pop_data <- process_resection_information(
    sub_pop_data, 
    all_patient_resection_ROI250_grouped
  )
  
  cat("✓ Data loading and preprocessing completed\n\n")
  
  # ===========================================================================
  # STEP 2: ABNORMALITY CALCULATION
  # ===========================================================================
  
  cat("STEP 2: Calculating abnormalities...\n")
  
  # Calculate abnormalities for all patients
  abnormality_results <- calculate_all_abnormalities(
    sub_pop_data, data_results, ROIs
  )
  
  results_compiled <- abnormality_results$results_compiled
  results_raw <- abnormality_results$results_raw
  
  cat("✓ Abnormality calculation completed\n\n")
  
  # ===========================================================================
  # STEP 3: METADATA INTEGRATION
  # ===========================================================================
  
  cat("STEP 3: Integrating metadata...\n")
  
  # Add metadata
  results_compiled <- add_metadata_to_results(results_compiled, metadata)
  
  # Binarize ILAE outcomes
  results_compiled <- binarize_ilae_outcomes(
    results_compiled, "ILAE_Year1", threshold = ILAE_SF_THRESHOLD
  )
  
  # Add acquisition cohort information
  results_compiled <- results_compiled %>% 
    mutate(acq_cohort = case_when(
      (ID %in% ID_NODDI$ID) ~ "c_NODDI",
      !(ID %in% ID_NODDI$ID) ~ "c_58_point"
    ))
  
  # Process postoperative time
  results_compiled <- process_postoperative_time(results_compiled, postop_files)
  
  # Add additional metadata if available
  if (exists("QQQ.Ref003.2.30.6.22_VJ.Sheet1")) {
    colnames(QQQ.Ref003.2.30.6.22_VJ.Sheet1)[1] <- "ID"
    QQQ.Ref003.2.30.6.22_VJ.Sheet1$ID <- as.character(QQQ.Ref003.2.30.6.22_VJ.Sheet1$ID)
    
    results_compiled <- add_additional_metadata(
      results_compiled, QQQ.Ref003.2.30.6.22_VJ.Sheet1
    )
  }
  
  cat("✓ Metadata integration completed\n\n")
  
  # ===========================================================================
  # STEP 4: BRAIN PLOTTING DATA PREPARATION
  # ===========================================================================
  
  cat("STEP 4: Preparing brain plotting data...\n")
  
  # Prepare brain plotting data
  brain_plotting_data <- prepare_brain_plotting_data(results_raw, IDs_sub)
  visual_brain_tle <- brain_plotting_data$visual_brain_tle
  patients_for_brain_plotting <- brain_plotting_data$patients_for_brain_plotting
  
  # Prepare individual patient data (example for patient "1331")
  individual_data <- prepare_individual_plotting_data(
    patients_for_brain_plotting, "1331", IDs_sub
  )
  
  cat("✓ Brain plotting data preparation completed\n\n")
  
  # ===========================================================================
  # STEP 5: DATA EXPORT
  # ===========================================================================
  
  cat("STEP 5: Exporting processed data...\n")
  
  # Export data
  export_processed_data(
    results_compiled, 
    visual_brain_tle, 
    individual_data
  )
  
  cat("✓ Data export completed\n\n")
  
  # ===========================================================================
  # STEP 6: STATISTICAL ANALYSIS
  # ===========================================================================
  
  cat("STEP 6: Performing statistical analysis...\n")
  
  # Select subpopulation for analysis
  results_compiled_sub <- results_compiled
  
  # Rename columns for analysis
  for (old_name in names(COLUMN_RENAMES)) {
    if (old_name %in% colnames(results_compiled_sub)) {
      colnames(results_compiled_sub)[colnames(results_compiled_sub) == old_name] <- 
        COLUMN_RENAMES[[old_name]]
    }
  }
  
  # Calculate ROC statistics for discordance
  roc_result <- calculate_roc_statistics(
    results_compiled_sub, "ILAE_Year1", "Discordance"
  )
  
  # Perform Wilcoxon test
  wilcox_result <- perform_wilcoxon_test(
    results_compiled_sub, "ILAE_Year1", "Discordance"
  )
  
  cat("✓ Statistical analysis completed\n\n")
  
  # ===========================================================================
  # STEP 7: PLOTTING (OPTIONAL)
  # ===========================================================================
  
  if (run_plots) {
    cat("STEP 7: Generating plots...\n")
    
    # Create violin plot for discordance
    discordance_plot <- create_outcome_violin_plot(
      data = results_compiled_sub,
      outcome_column = "ILAE_Year1",
      proportion_column = "Discordance",
      title = "TLE patients - CON 250 WM",
      subtitle = sprintf("N=%d; AUC=%.2f; ACC=%.2f; p=%.2f",
                        nrow(results_compiled_sub),
                        as.numeric(roc_result$AUC),
                        (as.numeric(roc_result$SPE) + as.numeric(roc_result$SEN)) / 2,
                        wilcox_result$p.value),
      save_path = file.path(GRAPHS_DIR, "TLE_rank_approach_dis_myaparc125.pdf")
    )
    
    # Create faceted violin plot for GM and WM
    faceted_plot <- create_faceted_violin_plot(
      data = results_compiled_sub,
      outcome_column = "ILAE_Year1",
      category_columns = c("propAbnResec_GM", "propAbnResec_WM"),
      title = "TLE patients - ILAE Year 1",
      save_path = file.path(GRAPHS_DIR, "faceted_violin_plot.pdf")
    )
    
    # Create ROC plot
    roc_plot <- create_roc_plot(
      data = results_compiled_sub,
      outcome_column = "ILAE_Year1",
      predictor_columns = c("Union", "GM", "WM", "Concordance"),
      predictor_names = c("Union", "GM", "WM", "Concordance"),
      colors = c("purple", "red", "blue", "green"),
      title = "ROC Curve for Different Predictors",
      save_path = file.path(PLOTS_DIR, "ROC_Curves.pdf")
    )
    
    # Create GM scatter plot for methods figure
    gm_scatter <- create_gm_scatter_plot(
      data = sub_pop_data %>% filter(ID == "1331"),
      title = "GM Rank vs Z-Score",
      save_path = file.path(PLOTS_DIR, "GM_cp_250.pdf")
    )
    
    cat("✓ Plot generation completed\n\n")
  }
  
  # ===========================================================================
  # STEP 8: BOOTSTRAP ANALYSIS (OPTIONAL)
  # ===========================================================================
  
  if (run_bootstrap) {
    cat("STEP 8: Performing bootstrap analysis...\n")
    
    # Perform bootstrap analysis
    bootstrap_results <- perform_bootstrap_auc_analysis(
      data = results_compiled_sub,
      outcome_column = "ILAE_Year1",
      predictor_columns = c("GM", "WM", "Union", "Concordance", "Discordance"),
      n_bootstrap = BOOTSTRAP_ITERATIONS,
      seed = BOOTSTRAP_SEED
    )
    
    # Create bootstrap box plot
    bootstrap_plot <- create_bootstrap_box_plot(
      bootstrap_data = bootstrap_results,
      title = "TLE cohort Predicting outcome",
      save_path = file.path(GRAPHS_DIR, "Boot_TLE_AUC_across.pdf")
    )
    
    # Calculate confidence intervals
    ci_results <- calculate_bootstrap_ci(bootstrap_results)
    
    cat("✓ Bootstrap analysis completed\n\n")
  }
  
  # ===========================================================================
  # STEP 9: LONGITUDINAL ANALYSIS
  # ===========================================================================
  
  cat("STEP 9: Performing longitudinal analysis...\n")
  
  # Analyze outcomes across multiple years
  longitudinal_results <- analyze_longitudinal_outcomes(
    data = results_compiled,
    outcome_columns = paste0("ILAE_Year", 2:5),
    predictor_columns = c("Union", "GM", "WM", "Concordance", "Discordance")
  )
  
  # Create AUC bar plot for longitudinal results
  if (run_plots) {
    auc_bar_plot <- create_auc_bar_plot(
      results_df = longitudinal_results,
      title = "AUC Values Across Years",
      save_path = file.path(GRAPHS_DIR, "ILAE2345_AUCs.pdf")
    )
  }
  
  cat("✓ Longitudinal analysis completed\n\n")
  
  # ===========================================================================
  # STEP 10: SUMMARY AND RESULTS
  # ===========================================================================
  
  cat("STEP 10: Compiling results...\n")
  
  # Compile all results
  analysis_results <- list(
    results_compiled = results_compiled,
    results_raw = results_raw,
    visual_brain_tle = visual_brain_tle,
    individual_data = individual_data,
    roc_result = roc_result,
    wilcox_result = wilcox_result,
    longitudinal_results = longitudinal_results
  )
  
  if (run_bootstrap) {
    analysis_results$bootstrap_results <- bootstrap_results
    analysis_results$ci_results <- ci_results
  }
  
  cat("✓ Analysis pipeline completed successfully!\n\n")
  
  return(analysis_results)
}

# =============================================================================
# EXECUTION
# =============================================================================

# Run the main analysis if this script is executed directly
if (!interactive()) {
  results <- run_main_analysis(
    run_bootstrap = TRUE,
    run_plots = TRUE
  )
  
  # Print summary
  cat("Analysis Summary:\n")
  cat("=================\n")
  cat(sprintf("Total patients analyzed: %d\n", nrow(results$results_compiled)))
  cat(sprintf("Seizure free (SF): %d\n", sum(results$results_compiled$ILAE_Year1 == "SF")))
  cat(sprintf("Not seizure free (NSF): %d\n", sum(results$results_compiled$ILAE_Year1 == "NSF")))
  cat(sprintf("Discordance AUC: %.3f\n", as.numeric(results$roc_result$AUC)))
  cat(sprintf("Discordance p-value: %.3f\n", results$wilcox_result$p.value))
} 