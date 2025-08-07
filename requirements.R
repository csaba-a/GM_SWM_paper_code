# R Package Requirements for MRI Abnormalities Analysis
# Author: Csaba Kozma
# Date: 2024

# =============================================================================
# REQUIRED R PACKAGES
# =============================================================================

# Core data manipulation and analysis packages
required_packages <- c(
  "tidyverse",      # Data manipulation and visualization
  "readr",          # Fast reading of rectangular data
  "lubridate",      # Date and time manipulation
  "dplyr",          # Data manipulation (included in tidyverse)
  "ggplot2",        # Plotting (included in tidyverse)
  "tidyr",          # Data tidying (included in tidyverse)
  "stringr",        # String manipulation (included in tidyverse)
  "forcats",        # Factor manipulation (included in tidyverse)
  "purrr",          # Functional programming (included in tidyverse)
  "tibble",         # Modern data frames (included in tidyverse)
  "magrittr",       # Pipe operator (included in tidyverse)
  
  # Statistical analysis packages
  "pROC",           # ROC curve analysis
  "reportROC",      # ROC curve reporting
  "lme4",           # Linear mixed-effects models
  
  # Visualization packages
  "ggforce",        # Additional ggplot2 extensions (for geom_sina)
  "ggrepel",        # Text labels for plots
  "cowplot",        # Plot arrangement
  
  # Additional utility packages
  "knitr",          # Dynamic report generation
  "rmarkdown",      # R Markdown documents
  "DT",             # Interactive data tables
  "scales",         # Scale functions for visualization
  "viridis",        # Color palettes
  "RColorBrewer"    # Color palettes
)

# =============================================================================
# INSTALLATION FUNCTIONS
# =============================================================================

#' Install required packages if not already installed
#' @param packages Vector of package names
#' @param update_packages Whether to update existing packages
#' @return NULL
install_required_packages <- function(packages = required_packages, 
                                    update_packages = FALSE) {
  
  cat("Checking and installing required packages...\n")
  
  # Get list of installed packages
  installed_packages <- installed.packages()[,"Package"]
  
  # Find packages that need to be installed
  packages_to_install <- packages[!packages %in% installed_packages]
  
  if (length(packages_to_install) > 0) {
    cat(sprintf("Installing %d packages: %s\n", 
                length(packages_to_install), 
                paste(packages_to_install, collapse = ", ")))
    
    # Install missing packages
    install.packages(packages_to_install, dependencies = TRUE)
    
    cat("Package installation completed.\n")
  } else {
    cat("All required packages are already installed.\n")
  }
  
  # Update packages if requested
  if (update_packages) {
    cat("Updating existing packages...\n")
    update.packages(ask = FALSE)
    cat("Package update completed.\n")
  }
}

#' Check if all required packages are available
#' @param packages Vector of package names
#' @return Logical indicating if all packages are available
check_package_availability <- function(packages = required_packages) {
  
  # Get list of installed packages
  installed_packages <- installed.packages()[,"Package"]
  
  # Check which packages are missing
  missing_packages <- packages[!packages %in% installed_packages]
  
  if (length(missing_packages) > 0) {
    cat("Missing packages:\n")
    for (pkg in missing_packages) {
      cat(sprintf("  - %s\n", pkg))
    }
    return(FALSE)
  } else {
    cat("All required packages are available.\n")
    return(TRUE)
  }
}

#' Load all required packages
#' @param packages Vector of package names
#' @return NULL
load_required_packages <- function(packages = required_packages) {
  
  cat("Loading required packages...\n")
  
  for (pkg in packages) {
    tryCatch({
      library(pkg, character.only = TRUE)
      cat(sprintf("✓ Loaded: %s\n", pkg))
    }, error = function(e) {
      cat(sprintf("✗ Failed to load: %s (%s)\n", pkg, e$message))
    })
  }
  
  cat("Package loading completed.\n")
}

# =============================================================================
# PACKAGE VERSION INFORMATION
# =============================================================================

#' Get version information for required packages
#' @param packages Vector of package names
#' @return Data frame with package version information
get_package_versions <- function(packages = required_packages) {
  
  version_info <- data.frame(
    Package = character(),
    Version = character(),
    Installed = logical(),
    stringsAsFactors = FALSE
  )
  
  for (pkg in packages) {
    tryCatch({
      version <- packageVersion(pkg)
      version_info <- rbind(version_info, data.frame(
        Package = pkg,
        Version = as.character(version),
        Installed = TRUE,
        stringsAsFactors = FALSE
      ))
    }, error = function(e) {
      version_info <- rbind(version_info, data.frame(
        Package = pkg,
        Version = "Not installed",
        Installed = FALSE,
        stringsAsFactors = FALSE
      ))
    })
  }
  
  return(version_info)
}

# =============================================================================
# SETUP FUNCTION
# =============================================================================

#' Complete setup function for the analysis
#' @param install_missing Whether to install missing packages
#' @param update_existing Whether to update existing packages
#' @param load_packages Whether to load all packages
#' @return List with setup results
setup_analysis_environment <- function(install_missing = TRUE,
                                     update_existing = FALSE,
                                     load_packages = TRUE) {
  
  cat("Setting up MRI Abnormalities Analysis environment...\n")
  cat("==================================================\n\n")
  
  # Check current package availability
  cat("1. Checking package availability...\n")
  all_available <- check_package_availability()
  
  # Install missing packages if requested
  if (install_missing && !all_available) {
    cat("\n2. Installing missing packages...\n")
    install_required_packages(update_packages = update_existing)
  }
  
  # Load packages if requested
  if (load_packages) {
    cat("\n3. Loading packages...\n")
    load_required_packages()
  }
  
  # Get final version information
  cat("\n4. Package version information:\n")
  version_info <- get_package_versions()
  print(version_info)
  
  # Check R version
  cat(sprintf("\n5. R version: %s\n", R.version.string))
  
  cat("\n✓ Environment setup completed!\n")
  
  return(list(
    packages_available = all_available,
    version_info = version_info,
    r_version = R.version.string
  ))
}

# =============================================================================
# AUTOMATIC SETUP
# =============================================================================

# Run setup if this file is sourced
if (interactive()) {
  cat("MRI Abnormalities Analysis - Package Requirements\n")
  cat("=================================================\n")
  cat("Run setup_analysis_environment() to install and load all required packages.\n")
} 