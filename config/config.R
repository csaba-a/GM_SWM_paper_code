# Configuration file for MRI Abnormalities Analysis
# Author: Csaba Kozma
# Date: 2024

# =============================================================================
# PATHS AND DIRECTORIES
# =============================================================================

# Base directories
BASE_DIR <- "path/to/project"  # Update this path
DATA_DIR <- file.path(BASE_DIR, "data")
OUTPUT_DIR <- file.path(BASE_DIR, "output")
GRAPHS_DIR <- file.path(OUTPUT_DIR, "graphs")
PLOTS_DIR <- file.path(OUTPUT_DIR, "plots")
MISC_DIR <- file.path(OUTPUT_DIR, "misc")

# Input files
LOAD_PROJECT_PATH <- file.path(BASE_DIR, "Load_project.R")
POSTOP_FILES_PATH <- file.path(DATA_DIR, "IDs_GM_WM_paper_Callum_Get_maskWithSite.csv")
BASE_DATA_PATH <- file.path(DATA_DIR, "Base_data_final_myaparc250.RData")

# Output files
ABNORMALITY_DATA_PATH <- file.path(MISC_DIR, "abnormality_data_PT.csv")
MATLAB_PLOT_DATA_PATH <- file.path(MISC_DIR, "MATLAB_Plot_data")
INDIV_PLOT_DATA_PATH <- file.path(MATLAB_PLOT_DATA_PATH, "myparc250_indiv_plot_data.csv")
RES_PLOT_DATA_PATH <- file.path(MATLAB_PLOT_DATA_PATH, "myparc250_plot_data_res.csv")

# =============================================================================
# ANALYSIS PARAMETERS
# =============================================================================

# Resection threshold
RESECTION_THRESHOLD <- 0.1

# Outcome thresholds
ILAE_SF_THRESHOLD <- 3  # ILAE < 3 = Seizure Free (SF), >= 3 = Not Seizure Free (NSF)

# Bootstrap parameters
BOOTSTRAP_ITERATIONS <- 1000
BOOTSTRAP_SEED <- 42

# Plot parameters
PLOT_WIDTH <- 20
PLOT_HEIGHT <- 20
PLOT_UNITS <- "cm"

# =============================================================================
# ROI PROCESSING PARAMETERS
# =============================================================================

# ROI name transformations
ROI_TRANSFORMATIONS <- list(
  replace_dots = "\\.", replacement_dots = "h_",
  replace_wm = "_WM", replacement_wm_empty = "",
  replace_dash = "-", replacement_underscore = "_",
  replace_left = "Left", replacement_lh = "lh",
  replace_right = "Right", replacement_rh = "rh",
  replace_proper = "_Proper", replacement_empty = ""
)

# =============================================================================
# COLUMN NAMES
# =============================================================================

# Outcome columns
OUTCOME_COLUMNS <- c("ILAE_Year1", "ILAE_Year2", "ILAE_Year3", "ILAE_Year4", "ILAE_Year5")

# Abnormality columns
ABNORMALITY_COLUMNS <- c(
  "propAbnResec", "propAbnResec_GM", "propAbnResec_WM", 
  "propAbnResec_ovl", "propAbnResec_dis"
)

# Renamed columns for analysis
COLUMN_RENAMES <- list(
  "propAbnResec" = "Union",
  "propAbnResec_GM" = "GM", 
  "propAbnResec_WM" = "WM",
  "propAbnResec_ovl" = "Concordance",
  "propAbnResec_dis" = "Discordance"
)

# =============================================================================
# PLOTTING THEMES
# =============================================================================

# Common theme for all plots
COMMON_THEME <- theme(
  axis.title.x = element_blank(),
  axis.title.y = element_text(size = 15, face = "bold", colour = "black"),
  axis.text.x = element_text(size = 15, colour = "black", face = "bold"),
  axis.text.y = element_text(size = 15, colour = "black", face = "bold"),
  plot.title = element_text(face = "bold", colour = "black", size = 20),
  plot.subtitle = element_text(colour = "black", size = 15),
  strip.text = element_text(size = 15, color = "black"),
  axis.line = element_line(),
  panel.grid.minor = element_blank(),
  panel.background = element_blank(),
  legend.text = element_text(size = 10, colour = "black", face = "bold"),
  legend.title = element_text(size = 15, colour = "black", face = "bold")
)

# =============================================================================
# FILE PATTERNS
# =============================================================================

# File patterns for data processing
POSTOP_FILE_PATTERN <- "^[^_]*_([^_]+)_.*$"
DATE_TIME_FORMAT <- "%Y%m%d%H%M%S"

# =============================================================================
# VALIDATION
# =============================================================================

# Validate configuration
validate_config <- function() {
  required_dirs <- c(BASE_DIR, DATA_DIR, OUTPUT_DIR, GRAPHS_DIR, PLOTS_DIR, MISC_DIR)
  
  for (dir in required_dirs) {
    if (!dir.exists(dir)) {
      warning(paste("Directory does not exist:", dir))
    }
  }
  
  cat("Configuration validation completed.\n")
}

# Run validation when sourced
if (interactive()) {
  validate_config()
} 