# Statistical Analysis Module for MRI Abnormalities Analysis
# Author: Csaba Kozma
# Date: 2024

# =============================================================================
# ROC ANALYSIS FUNCTIONS
# =============================================================================

#' Calculate ROC statistics for outcome prediction
#' @param data Data frame with outcome and predictor data
#' @param outcome_column Name of the outcome column
#' @param predictor_column Name of the predictor column
#' @param positive_class Positive class label
#' @param plot Whether to create ROC plot
#' @return ROC results object
calculate_roc_statistics <- function(data, outcome_column, predictor_column, 
                                   positive_class = "l", plot = TRUE) {
  
  # Prepare data for ROC analysis
  nsf_values <- data[[predictor_column]][data[[outcome_column]] == "NSF"]
  sf_values <- data[[predictor_column]][data[[outcome_column]] == "SF"]
  
  # Calculate ROC
  roc_result <- reportROC(
    c(rep("NSF", length(nsf_values)), rep("SF", length(sf_values))),
    c(nsf_values, sf_values), 
    positive = positive_class,
    plot = plot
  )
  
  return(roc_result)
}

#' Calculate ROC for multiple predictors
#' @param data Data frame with outcome and predictor data
#' @param outcome_column Name of the outcome column
#' @param predictor_columns Vector of predictor column names
#' @param positive_class Positive class label
#' @return List of ROC results
calculate_multiple_roc <- function(data, outcome_column, predictor_columns, 
                                 positive_class = "l") {
  
  roc_results <- list()
  
  for (predictor in predictor_columns) {
    roc_results[[predictor]] <- calculate_roc_statistics(
      data, outcome_column, predictor, positive_class, plot = FALSE
    )
  }
  
  return(roc_results)
}

# =============================================================================
# STATISTICAL TEST FUNCTIONS
# =============================================================================

#' Perform Wilcoxon test for outcome comparison
#' @param data Data frame with outcome and variable data
#' @param outcome_column Name of the outcome column
#' @param variable_column Name of the variable column
#' @return Wilcoxon test results
perform_wilcoxon_test <- function(data, outcome_column, variable_column) {
  
  stat_test <- wilcox.test(
    formula = as.formula(paste(variable_column, "~", outcome_column)), 
    data = data
  )
  
  return(stat_test)
}

#' Perform Chi-square test for categorical variables
#' @param data Data frame with categorical variables
#' @param var1 First categorical variable
#' @param var2 Second categorical variable
#' @return Chi-square test results
perform_chi_square_test <- function(data, var1, var2) {
  
  # Create contingency table
  contingency_table <- table(data[[var1]], data[[var2]])
  
  # Perform Chi-square test
  chi_square_test <- chisq.test(contingency_table)
  
  return(chi_square_test)
}

# =============================================================================
# BOOTSTRAP ANALYSIS FUNCTIONS
# =============================================================================

#' Perform bootstrap analysis for AUC calculation
#' @param data Data frame with outcome and predictor data
#' @param outcome_column Name of the outcome column
#' @param predictor_columns Vector of predictor column names
#' @param n_bootstrap Number of bootstrap iterations
#' @param seed Random seed for reproducibility
#' @return Data frame with bootstrap AUC results
perform_bootstrap_auc_analysis <- function(data, outcome_column, predictor_columns, 
                                         n_bootstrap = 1000, seed = 42) {
  
  # Set seed for reproducibility
  set.seed(seed)
  
  # Get unique patient IDs
  patient_ids <- unique(data$ID)
  
  # Initialize results data frame
  aucs_boot <- data.frame(matrix(NA, nrow = n_bootstrap, ncol = length(predictor_columns)))
  colnames(aucs_boot) <- predictor_columns
  
  # Bootstrap loop
  for (i in seq_len(n_bootstrap)) {
    
    # Bootstrap resample of patient IDs
    boot_ids <- sample(patient_ids, length(patient_ids), replace = TRUE)
    
    # Create bootstrap dataset
    boot_data <- data %>%
      filter(ID %in% boot_ids)
    
    # Calculate AUC for each predictor
    for (j in seq_along(predictor_columns)) {
      predictor <- predictor_columns[j]
      
      # Prepare data for ROC
      nsf_values <- boot_data[[predictor]][boot_data[[outcome_column]] == "NSF"]
      sf_values <- boot_data[[predictor]][boot_data[[outcome_column]] == "SF"]
      
      # Calculate ROC
      roc_result <- roc(
        response = c(rep("NSF", length(nsf_values)), rep("SF", length(sf_values))),
        predictor = c(nsf_values, sf_values)
      )
      
      aucs_boot[i, j] <- roc_result$auc
    }
    
    # Display progress
    if (i %% 100 == 0) {
      cat(sprintf("Bootstrap progress: %d%%\n", round((i / n_bootstrap) * 100)))
    }
  }
  
  cat("Bootstrap analysis completed!\n")
  return(aucs_boot)
}

#' Calculate bootstrap confidence intervals
#' @param bootstrap_results Data frame with bootstrap results
#' @param confidence_level Confidence level (default: 0.95)
#' @return Data frame with confidence intervals
calculate_bootstrap_ci <- function(bootstrap_results, confidence_level = 0.95) {
  
  alpha <- 1 - confidence_level
  lower_percentile <- alpha / 2
  upper_percentile <- 1 - alpha / 2
  
  ci_results <- data.frame(
    Variable = colnames(bootstrap_results),
    Mean = colMeans(bootstrap_results),
    Median = apply(bootstrap_results, 2, median),
    Lower_CI = apply(bootstrap_results, 2, quantile, probs = lower_percentile),
    Upper_CI = apply(bootstrap_results, 2, quantile, probs = upper_percentile)
  )
  
  return(ci_results)
}

# =============================================================================
# LONGITUDINAL ANALYSIS FUNCTIONS
# =============================================================================

#' Analyze outcomes across multiple years
#' @param data Data frame with longitudinal outcome data
#' @param outcome_columns Vector of outcome column names
#' @param predictor_columns Vector of predictor column names
#' @return Data frame with analysis results
analyze_longitudinal_outcomes <- function(data, outcome_columns, predictor_columns) {
  
  # Initialize results data frame
  results_df <- data.frame(
    ILAE_Var = character(),
    Column = character(),
    AUC = numeric(),
    P_Value = numeric(),
    N = integer(),
    stringsAsFactors = FALSE
  )
  
  # Loop over ILAE variables and columns
  for (ilae in outcome_columns) {
    for (col in predictor_columns) {
      
      # Check if columns exist
      if (!(ilae %in% colnames(data)) || !(col %in% colnames(data))) {
        next
      }
      
      # Subset data based on the current ILAE variable
      nsf_values <- data[[col]][data[[ilae]] == "NSF"]
      sf_values <- data[[col]][data[[ilae]] == "SF"]
      
      # Skip if no data
      if (length(nsf_values) == 0 || length(sf_values) == 0) {
        next
      }
      
      # Run ROC analysis
      roc_result <- calculate_roc_statistics(
        data, ilae, col, positive_class = "l", plot = FALSE
      )
      
      # Perform Wilcoxon test
      stat_w <- perform_wilcoxon_test(data, ilae, col)
      p_value <- stat_w$p.value
      
      # Count non-missing observations
      n_obs <- sum(!is.na(data[[ilae]]) & !is.na(data[[col]]))
      
      # Append results
      results_df <- rbind(
        results_df,
        data.frame(
          ILAE_Var = ilae,
          Column = col,
          AUC = as.numeric(roc_result$AUC),
          P_Value = p_value,
          N = n_obs,
          stringsAsFactors = FALSE
        )
      )
    }
  }
  
  return(results_df)
}

# =============================================================================
# SUMMARY STATISTICS FUNCTIONS
# =============================================================================

#' Calculate summary statistics for abnormality measures
#' @param data Data frame with abnormality data
#' @param outcome_column Name of the outcome column
#' @param measure_columns Vector of measure column names
#' @return Data frame with summary statistics
calculate_abnormality_summary <- function(data, outcome_column, measure_columns) {
  
  summary_stats <- data %>%
    group_by(!!sym(outcome_column)) %>%
    summarise(
      across(all_of(measure_columns), 
             list(
               mean = ~mean(., na.rm = TRUE),
               median = ~median(., na.rm = TRUE),
               sd = ~sd(., na.rm = TRUE),
               min = ~min(., na.rm = TRUE),
               max = ~max(., na.rm = TRUE),
               n = ~sum(!is.na(.))
             ),
             .names = "{.col}_{.fn}")
    ) %>%
    pivot_longer(
      cols = -!!sym(outcome_column),
      names_to = c("measure", "statistic"),
      names_pattern = "(.+)_(.+)",
      values_to = "value"
    )
  
  return(summary_stats)
}

#' Calculate correlation matrix for abnormality measures
#' @param data Data frame with abnormality data
#' @param measure_columns Vector of measure column names
#' @param method Correlation method (default: "pearson")
#' @return Correlation matrix
calculate_abnormality_correlations <- function(data, measure_columns, method = "pearson") {
  
  # Select only the measure columns
  measure_data <- data %>%
    select(all_of(measure_columns)) %>%
    na.omit()
  
  # Calculate correlation matrix
  cor_matrix <- cor(measure_data, method = method)
  
  return(cor_matrix)
} 