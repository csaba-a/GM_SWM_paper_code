# Example Usage Script for MRI Abnormalities Analysis
# Author: Csaba Kozma
# Date: 2024

# =============================================================================
# SETUP AND CONFIGURATION
# =============================================================================

# Load required packages
source("requirements.R")
setup_analysis_environment(install_missing = TRUE, load_packages = TRUE)

# Load configuration and utilities
source("config/config.R")
source("utils/data_processing.R")
source("utils/plotting.R")
source("src/statistical_analysis.R")
source("src/data_processing.R")
source("src/main_analysis.R")

# =============================================================================
# EXAMPLE 1: COMPLETE ANALYSIS PIPELINE
# =============================================================================

cat("Example 1: Running Complete Analysis Pipeline\n")
cat("=============================================\n")

# Run the complete analysis pipeline
results <- run_main_analysis(
  run_bootstrap = TRUE,
  run_plots = TRUE
)

# Print summary results
cat("\nAnalysis Summary:\n")
cat("=================\n")
cat(sprintf("Total patients analyzed: %d\n", nrow(results$results_compiled)))
cat(sprintf("Seizure free (SF): %d\n", sum(results$results_compiled$ILAE_Year1 == "SF")))
cat(sprintf("Not seizure free (NSF): %d\n", sum(results$results_compiled$ILAE_Year1 == "NSF")))
cat(sprintf("Discordance AUC: %.3f\n", as.numeric(results$roc_result$AUC)))
cat(sprintf("Discordance p-value: %.3f\n", results$wilcox_result$p.value))

# =============================================================================
# EXAMPLE 2: INDIVIDUAL COMPONENTS
# =============================================================================

cat("\n\nExample 2: Running Individual Components\n")
cat("========================================\n")

# Load data only
data_list <- load_analysis_data()

# Extract components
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

# Calculate abnormalities for a single patient (example)
patient_id <- data_results$ID[1]
current_patient <- sub_pop_data %>%
  filter(ID == patient_id)

gm_change_points <- data_results$Change_points_GM[data_results$ID == patient_id]
wm_change_points <- data_results$Change_points_WM[data_results$ID == patient_id]

# Calculate abnormalities
current_patient <- calculate_patient_abnormalities(
  current_patient, gm_change_points, wm_change_points, ROIs
)

# Calculate resection proportions
resection_props <- calculate_resection_proportions(current_patient, ROIs)

cat(sprintf("Patient %s analysis completed.\n", patient_id))
cat(sprintf("GM abnormalities: %d\n", resection_props$num_GM_abn))
cat(sprintf("WM abnormalities: %d\n", resection_props$num_WM_abn))
cat(sprintf("Union abnormalities: %d\n", resection_props$num_abn))

# =============================================================================
# EXAMPLE 3: STATISTICAL ANALYSIS
# =============================================================================

cat("\n\nExample 3: Statistical Analysis\n")
cat("===============================\n")

# Calculate ROC statistics for different measures
measures <- c("propAbnResec", "propAbnResec_GM", "propAbnResec_WM", "propAbnResec_dis")

roc_results <- list()
for (measure in measures) {
  roc_results[[measure]] <- calculate_roc_statistics(
    results$results_compiled, "ILAE_Year1", measure, plot = FALSE
  )
}

# Print ROC results
cat("ROC Analysis Results:\n")
for (measure in names(roc_results)) {
  auc <- as.numeric(roc_results[[measure]]$AUC)
  cat(sprintf("%s: AUC = %.3f\n", measure, auc))
}

# Perform Wilcoxon tests
wilcox_results <- list()
for (measure in measures) {
  wilcox_results[[measure]] <- perform_wilcoxon_test(
    results$results_compiled, "ILAE_Year1", measure
  )
}

# Print Wilcoxon results
cat("\nWilcoxon Test Results:\n")
for (measure in names(wilcox_results)) {
  p_value <- wilcox_results[[measure]]$p.value
  cat(sprintf("%s: p = %.3f\n", measure, p_value))
}

# =============================================================================
# EXAMPLE 4: PLOTTING
# =============================================================================

cat("\n\nExample 4: Creating Plots\n")
cat("========================\n")

# Create a violin plot for discordance
discordance_plot <- create_outcome_violin_plot(
  data = results$results_compiled,
  outcome_column = "ILAE_Year1",
  proportion_column = "propAbnResec_dis",
  title = "Example: Discordance Analysis",
  subtitle = "TLE patients - CON 250 WM"
)

# Display the plot
print(discordance_plot)

# Create a scatter plot for GM rank vs z-score (example patient)
example_patient_data <- sub_pop_data %>% filter(ID == "1331")
gm_scatter <- create_gm_scatter_plot(
  data = example_patient_data,
  title = "Example: GM Rank vs Z-Score"
)

# Display the plot
print(gm_scatter)

# =============================================================================
# EXAMPLE 5: BOOTSTRAP ANALYSIS
# =============================================================================

cat("\n\nExample 5: Bootstrap Analysis\n")
cat("============================\n")

# Perform bootstrap analysis with fewer iterations for demonstration
bootstrap_results <- perform_bootstrap_auc_analysis(
  data = results$results_compiled,
  outcome_column = "ILAE_Year1",
  predictor_columns = c("propAbnResec", "propAbnResec_dis"),
  n_bootstrap = 100,  # Reduced for demonstration
  seed = 42
)

# Calculate confidence intervals
ci_results <- calculate_bootstrap_ci(bootstrap_results)

# Print bootstrap results
cat("Bootstrap Results:\n")
print(ci_results)

# Create bootstrap box plot
bootstrap_plot <- create_bootstrap_box_plot(
  bootstrap_data = bootstrap_results,
  title = "Example: Bootstrap AUC Results"
)

# Display the plot
print(bootstrap_plot)

# =============================================================================
# EXAMPLE 6: DATA EXPORT
# =============================================================================

cat("\n\nExample 6: Data Export\n")
cat("=====================\n")

# Export processed data
export_processed_data(
  results_compiled = results$results_compiled,
  visual_brain_tle = results$visual_brain_tle,
  individual_data = results$individual_data
)

cat("Data export completed. Check the output directory for exported files.\n")

# =============================================================================
# EXAMPLE 7: CUSTOM ANALYSIS
# =============================================================================

cat("\n\nExample 7: Custom Analysis\n")
cat("=========================\n")

# Example: Analyze only seizure-free patients
sf_patients <- results$results_compiled %>%
  filter(ILAE_Year1 == "SF")

cat(sprintf("Number of seizure-free patients: %d\n", nrow(sf_patients)))

# Calculate summary statistics for SF patients
sf_summary <- sf_patients %>%
  summarise(
    mean_discordance = mean(propAbnResec_dis, na.rm = TRUE),
    sd_discordance = sd(propAbnResec_dis, na.rm = TRUE),
    median_discordance = median(propAbnResec_dis, na.rm = TRUE)
  )

cat("Summary statistics for seizure-free patients:\n")
print(sf_summary)

# Example: Compare different age groups
if ("Age" %in% colnames(results$results_compiled)) {
  age_comparison <- results$results_compiled %>%
    mutate(age_group = case_when(
      Age < 30 ~ "Young",
      Age >= 30 & Age < 50 ~ "Middle",
      Age >= 50 ~ "Older"
    )) %>%
    group_by(age_group) %>%
    summarise(
      n = n(),
      mean_discordance = mean(propAbnResec_dis, na.rm = TRUE),
      sf_rate = mean(ILAE_Year1 == "SF", na.rm = TRUE)
    )
  
  cat("Age group comparison:\n")
  print(age_comparison)
}

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n\nExample Usage Summary\n")
cat("====================\n")
cat("✓ Complete analysis pipeline executed\n")
cat("✓ Individual components demonstrated\n")
cat("✓ Statistical analysis performed\n")
cat("✓ Plots created and displayed\n")
cat("✓ Bootstrap analysis completed\n")
cat("✓ Data exported successfully\n")
cat("✓ Custom analysis examples shown\n")
cat("\nAll examples completed successfully!\n") 