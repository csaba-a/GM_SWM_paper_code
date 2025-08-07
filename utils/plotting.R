# Plotting Utilities for MRI Abnormalities Analysis
# Author: Csaba Kozma
# Date: 2024

# =============================================================================
# VIOLIN PLOT FUNCTIONS
# =============================================================================

#' Create violin plot for outcome differentiation
#' @param data Data frame with outcome and proportion data
#' @param outcome_column Name of the outcome column
#' @param proportion_column Name of the proportion column
#' @param title Plot title
#' @param subtitle Plot subtitle
#' @param save_path Path to save the plot
#' @return ggplot object
create_outcome_violin_plot <- function(data, outcome_column, proportion_column, 
                                      title = "TLE patients", subtitle = NULL, 
                                      save_path = NULL) {
  
  plot <- ggplot(data, aes(x = !!sym(outcome_column), y = !!sym(proportion_column))) +
    geom_violin() +
    stat_summary(fun = "median", geom = "crossbar", width = 0.75) +
    geom_sina(size = 8) +
    labs(x = "Outcome", 
         title = title,
         y = "Proportion of abnormal ROIs resected",
         subtitle = subtitle) +
    ylim(0, 1) +
    COMMON_THEME
  
  if (!is.null(save_path)) {
    ggsave(filename = save_path, 
           plot = plot, 
           width = PLOT_WIDTH, 
           height = PLOT_HEIGHT, 
           units = PLOT_UNITS)
  }
  
  return(plot)
}

#' Create faceted violin plot for multiple categories
#' @param data Data frame with outcome and category data
#' @param outcome_column Name of the outcome column
#' @param category_columns Vector of category column names
#' @param title Plot title
#' @param save_path Path to save the plot
#' @return ggplot object
create_faceted_violin_plot <- function(data, outcome_column, category_columns, 
                                      title = "TLE patients", save_path = NULL) {
  
  # Pivot data to long format
  plot_data <- data %>%
    pivot_longer(cols = starts_with(category_columns), 
                 names_to = "Category", 
                 values_to = "prop_resected")
  
  plot <- ggplot(plot_data, aes(x = Category, y = prop_resected, fill = Category)) +
    facet_wrap(~!!sym(outcome_column)) +
    geom_violin() +
    stat_summary(fun = "median", geom = "crossbar", width = 0.75) +
    geom_sina(size = 5) +
    labs(x = "Category", 
         title = title,
         y = "Proportion of abnormal ROIs resected") +
    ylim(0, 1) +
    COMMON_THEME +
    guides(fill = "none")
  
  if (!is.null(save_path)) {
    ggsave(filename = save_path, 
           plot = plot, 
           width = PLOT_WIDTH, 
           height = PLOT_HEIGHT, 
           units = PLOT_UNITS)
  }
  
  return(plot)
}

# =============================================================================
# ROC PLOT FUNCTIONS
# =============================================================================

#' Create ROC plot for multiple predictors
#' @param data Data frame with outcome and predictor data
#' @param outcome_column Name of the outcome column
#' @param predictor_columns Vector of predictor column names
#' @param predictor_names Vector of predictor names for legend
#' @param colors Vector of colors for each predictor
#' @param title Plot title
#' @param save_path Path to save the plot
#' @return List of ROC objects
create_roc_plot <- function(data, outcome_column, predictor_columns, 
                           predictor_names = NULL, colors = NULL,
                           title = "ROC Curve for Different Predictors", 
                           save_path = NULL) {
  
  if (is.null(predictor_names)) {
    predictor_names <- predictor_columns
  }
  
  if (is.null(colors)) {
    colors <- c("purple", "red", "blue", "green", "orange")
  }
  
  # Create ROC objects
  roc_objects <- list()
  for (i in seq_along(predictor_columns)) {
    roc_objects[[i]] <- roc(factor(data[[outcome_column]]), data[[predictor_columns[i]]])
  }
  
  # Create plot
  if (!is.null(save_path)) {
    pdf(save_path)
  }
  
  # Plot first ROC curve
  plot(roc_objects[[1]], main = title, col = colors[1], lwd = 2)
  
  # Add additional ROC curves
  for (i in 2:length(roc_objects)) {
    lines(roc_objects[[i]], col = colors[i], lwd = 2)
  }
  
  # Add legend
  legend("bottomright", legend = predictor_names, col = colors[1:length(roc_objects)], lwd = 2)
  
  if (!is.null(save_path)) {
    dev.off()
  }
  
  return(roc_objects)
}

# =============================================================================
# BAR PLOT FUNCTIONS
# =============================================================================

#' Create bar plot for outcome counts
#' @param data Data frame with outcome data
#' @param outcome_column Name of the outcome column
#' @param title Plot title
#' @param save_path Path to save the plot
#' @return ggplot object
create_outcome_bar_plot <- function(data, outcome_column, title = "TLE patients", save_path = NULL) {
  
  plot_data <- data %>%
    count(!!sym(outcome_column)) %>%
    rename(outcome = !!sym(outcome_column), num = n)
  
  plot <- ggplot(plot_data, aes(x = outcome, y = num)) +
    geom_bar(stat = "identity") +
    labs(x = "Outcome", 
         title = title,
         y = "Count") +
    COMMON_THEME
  
  if (!is.null(save_path)) {
    ggsave(filename = save_path, 
           plot = plot, 
           width = PLOT_WIDTH, 
           height = PLOT_HEIGHT, 
           units = PLOT_UNITS)
  }
  
  return(plot)
}

#' Create faceted bar plot for AUC values across years
#' @param results_df Data frame with AUC results
#' @param title Plot title
#' @param save_path Path to save the plot
#' @return ggplot object
create_auc_bar_plot <- function(results_df, title = "AUC Values Across Years", save_path = NULL) {
  
  # Ensure proper factor levels
  results_df$Column <- factor(results_df$Column, 
                             levels = c("GM", "WM", "Union", "Concordance", "Discordance"))
  
  plot <- ggplot(results_df, aes(x = Column, y = AUC)) +
    facet_wrap(~ILAE_Var) +
    geom_bar(stat = "identity") +
    scale_y_continuous(breaks = seq(0, 1, 0.25)) +
    COMMON_THEME +
    theme(legend.text = element_blank())
  
  if (!is.null(save_path)) {
    ggsave(filename = save_path, 
           plot = plot, 
           width = PLOT_WIDTH, 
           height = PLOT_HEIGHT, 
           units = PLOT_UNITS)
  }
  
  return(plot)
}

# =============================================================================
# BOX PLOT FUNCTIONS
# =============================================================================

#' Create box plot for bootstrap AUC results
#' @param bootstrap_data Data frame with bootstrap AUC results
#' @param title Plot title
#' @param save_path Path to save the plot
#' @return ggplot object
create_bootstrap_box_plot <- function(bootstrap_data, title = "Bootstrap AUC Results", save_path = NULL) {
  
  # Reshape data for plotting
  plot_data <- bootstrap_data %>%
    pivot_longer(cols = everything(), names_to = "Type", values_to = "auc")
  
  # Set factor levels
  plot_data$Type <- factor(plot_data$Type, 
                          levels = c("Discordance", "Concordance", "Union", "WM", "GM"))
  
  plot <- ggplot(plot_data, aes(x = auc, y = Type)) +
    geom_hline(yintercept = c("GM", "WM", "Union", "Concordance", "Discordance")) +
    geom_boxplot() +
    geom_sina(aes(color = Type), size = 1) +
    xlim(0, 1) +
    geom_vline(xintercept = 0.5, color = "red", linetype = "dotted", size = 1) +
    labs(x = "AUC", 
         title = title,
         y = "Type") +
    guides(fill = "none", color = "none") +
    theme(
      axis.title.x = element_text(size = 30, face = "bold", colour = "black"),
      axis.title.y = element_blank(),
      axis.text.x = element_text(size = 25, colour = "black", face = "bold"),
      axis.text.y = element_text(size = 25, colour = "black", face = "bold"),
      plot.title = element_text(face = "bold", colour = "black", size = 30),
      plot.subtitle = element_text(face = "bold", colour = "black", size = 25),
      strip.text = element_text(size = 30, color = "black"),
      axis.line = element_line(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank()
    )
  
  if (!is.null(save_path)) {
    ggsave(filename = save_path, 
           plot = plot, 
           width = 30, 
           height = 20, 
           units = "cm")
  }
  
  return(plot)
}

# =============================================================================
# SCATTER PLOT FUNCTIONS
# =============================================================================

#' Create scatter plot for GM rank vs z-score
#' @param data Patient data
#' @param title Plot title
#' @param save_path Path to save the plot
#' @return ggplot object
create_gm_scatter_plot <- function(data, title = "GM Rank vs Z-Score", save_path = NULL) {
  
  plot <- ggplot(data, aes(x = GM_rank, y = z_score)) +
    geom_point(size = 3, color = "red") +
    labs(x = "GM Rank", 
         title = title,
         y = "Z-Score") +
    COMMON_THEME
  
  if (!is.null(save_path)) {
    ggsave(filename = save_path, 
           plot = plot, 
           width = 30, 
           height = 20, 
           units = "cm")
  }
  
  return(plot)
}

# =============================================================================
# UTILITY FUNCTIONS
# =============================================================================

#' Save plot with standard parameters
#' @param plot ggplot object
#' @param filepath Path to save the plot
#' @param width Plot width
#' @param height Plot height
#' @param units Plot units
save_plot <- function(plot, filepath, width = PLOT_WIDTH, height = PLOT_HEIGHT, units = PLOT_UNITS) {
  ggsave(filename = filepath, 
         plot = plot, 
         width = width, 
         height = height, 
         units = units)
}

#' Create directory if it doesn't exist
#' @param dir_path Directory path
ensure_directory_exists <- function(dir_path) {
  if (!dir.exists(dir_path)) {
    dir.create(dir_path, recursive = TRUE)
  }
} 