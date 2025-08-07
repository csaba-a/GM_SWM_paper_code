# Data Processing Utilities for MRI Abnormalities Analysis
# Author: Csaba Kozma
# Date: 2024

# =============================================================================
# ROI PROCESSING FUNCTIONS
# =============================================================================

#' Process ROI names according to standard transformations
#' @param roi_data Data frame containing ROI column
#' @param roi_column Name of the ROI column
#' @return Processed data frame with standardized ROI names
process_roi_names <- function(roi_data, roi_column = "ROI") {
  processed_data <- roi_data %>%
    mutate(!!roi_column := str_replace_all(!!sym(roi_column), "\\.", "h_")) %>%
    filter(str_detect(!!sym(roi_column), '_WM')) %>%
    mutate(!!roi_column := str_replace_all(!!sym(roi_column), "_WM", "")) %>%
    mutate(!!roi_column := str_replace_all(!!sym(roi_column), "-", "_")) %>%
    mutate(!!roi_column := str_replace_all(!!sym(roi_column), "Left", "lh")) %>%
    mutate(!!roi_column := str_replace_all(!!sym(roi_column), "Right", "rh")) %>%
    mutate(!!roi_column := str_replace_all(!!sym(roi_column), "_Proper", ""))
  
  return(processed_data)
}

#' Convert ROI names to ipsilateral/contralateral format
#' @param data Data frame with ROI and Side columns
#' @param roi_column Name of the ROI column
#' @param side_column Name of the side column
#' @return Data frame with ROI_Ipsi column
convert_to_ipsilateral <- function(data, roi_column = "ROI", side_column = "Side") {
  data %>%
    group_by(ID) %>%
    mutate(ROI_Ipsi = case_when(
      !!sym(side_column) == "L" & str_detect(!!sym(roi_column), "^lh") ~ str_replace_all(!!sym(roi_column), "^lh", "lh"),
      !!sym(side_column) == "R" & str_detect(!!sym(roi_column), "^rh") ~ str_replace_all(!!sym(roi_column), "^rh", "lh"),
      !!sym(side_column) == "L" & str_detect(!!sym(roi_column), "^rh") ~ str_replace_all(!!sym(roi_column), "^rh", "rh"),
      !!sym(side_column) == "R" & str_detect(!!sym(roi_column), "^lh") ~ str_replace_all(!!sym(roi_column), "^lh", "rh"),
      TRUE ~ !!sym(roi_column)
    ))
}

# =============================================================================
# OUTCOME PROCESSING FUNCTIONS
# =============================================================================

#' Binarize ILAE outcomes to Seizure Free (SF) vs Not Seizure Free (NSF)
#' @param data Data frame with ILAE columns
#' @param ilae_columns Vector of ILAE column names
#' @param threshold Threshold for binarization (default: 3)
#' @return Data frame with binarized outcomes
binarize_ilae_outcomes <- function(data, ilae_columns, threshold = 3) {
  for (col in ilae_columns) {
    if (col %in% colnames(data)) {
      data <- data %>%
        mutate(!!col := case_when(
          !!sym(col) < threshold ~ "SF",
          !!sym(col) >= threshold ~ "NSF"
        )) %>%
        mutate(!!col := factor(!!sym(col)))
    }
  }
  return(data)
}

#' Process resection data and add binary resection status
#' @param data Data frame with resection information
#' @param proportion_column Column containing resection proportions
#' @param threshold Threshold for binarization
#' @return Data frame with binary resection status
process_resection_data <- function(data, proportion_column = "Proportion_Resected.y", threshold = 0.1) {
  data %>%
    mutate(Resection = case_when(
      !!sym(proportion_column) >= threshold ~ "Resected",
      !!sym(proportion_column) < threshold ~ "Spared"
    ))
}

# =============================================================================
# TIME PROCESSING FUNCTIONS
# =============================================================================

#' Extract and process postoperative time information
#' @param data Data frame with Post_op column
#' @param postop_column Name of the Post_op column
#' @return Data frame with processed time information
process_postop_time <- function(data, postop_column = "Post_op") {
  data %>%
    mutate(day_time = sub(POSTOP_FILE_PATTERN, "\\1", !!sym(postop_column))) %>%
    mutate(day_time = as.POSIXct(day_time, format = DATE_TIME_FORMAT)) %>%
    mutate(Op_Date = as.POSIXct(Op_Date)) %>%
    mutate(time_diff_days = as.numeric(difftime(day_time, Op_Date, units = "days"))) %>%
    mutate(interval = interval(Op_Date, day_time)) %>%
    mutate(years = time_length(interval, "years")) %>%
    mutate(months = time_length(interval, "months")) %>%
    mutate(years_months = paste(floor(years), "years and", floor(months) %% 12, "months"))
}

# =============================================================================
# ABNORMALITY CALCULATION FUNCTIONS
# =============================================================================

#' Calculate abnormality metrics for a single patient
#' @param patient_data Patient-specific data
#' @param gm_change_points Number of GM change points
#' @param wm_change_points Number of WM change points
#' @param rois Vector of ROI names
#' @return Data frame with abnormality calculations
calculate_patient_abnormalities <- function(patient_data, gm_change_points, wm_change_points, rois) {
  # Calculate GM abnormalities
  patient_data$GM_Abn <- ifelse(patient_data$GM_rank <= gm_change_points, 1, 0)
  
  # Calculate WM abnormalities
  patient_data$WM_Abn <- ifelse(patient_data$WM_rank <= wm_change_points, 1, 0)
  
  # Calculate union (either GM or WM abnormal)
  patient_data$Abn <- ifelse(patient_data$GM_Abn == 1 | patient_data$WM_Abn == 1, 1, 0)
  
  # Calculate intersection (both GM and WM abnormal)
  patient_data$Abn_con <- ifelse(patient_data$GM_Abn == 1 & patient_data$WM_Abn == 1, 1, 0)
  
  # Calculate symmetric difference (either GM or WM abnormal, but not both)
  patient_data$Abn_dis <- ifelse(patient_data$Abn == 1 & patient_data$Abn_con == 0, 1, 0)
  
  return(patient_data)
}

#' Calculate resection proportions for abnormal regions
#' @param patient_data Patient-specific data with abnormality and resection information
#' @param rois Vector of ROI names
#' @return Data frame with resection proportions
calculate_resection_proportions <- function(patient_data, rois) {
  results <- data.frame(
    num_GM_abn = sum(patient_data$GM_Abn == 1),
    num_WM_abn = sum(patient_data$WM_Abn == 1),
    num_abn = sum(patient_data$Abn == 1),
    num_abn_con = sum(patient_data$Abn_con == 1),
    num_abn_dis = sum(patient_data$Abn == 1 & patient_data$Abn_con == 0),
    overlap_WM_GM = sum(patient_data$Abn_con == 1) / length(rois),
    
    # Proportion of abnormal ROIs resected
    propAbnResec = sum(patient_data$Abn == 1 & patient_data$Resection == "Resected") / sum(patient_data$Abn == 1),
    propAbnResec_GM = sum(patient_data$GM_Abn == 1 & patient_data$Resection == "Resected") / sum(patient_data$GM_Abn == 1),
    propAbnResec_WM = sum(patient_data$WM_Abn == 1 & patient_data$Resection == "Resected") / sum(patient_data$WM_Abn == 1),
    propAbnResec_ovl = sum(patient_data$Abn_con == 1 & patient_data$Resection == "Resected") / sum(patient_data$Abn_con == 1),
    propAbnResec_dis = sum(patient_data$Abn_dis == 1 & patient_data$Resection == "Resected") / sum(patient_data$Abn_dis == 1),
    
    # Other cases
    propAbnSpared = sum(patient_data$Abn == 1 & patient_data$Resection == "Spared") / sum(patient_data$Abn == 1),
    propSparedAbn = sum(patient_data$Abn == 1 & patient_data$Resection == "Spared") / sum(patient_data$Resection == "Spared"),
    propResecAbn = sum(patient_data$Abn == 1 & patient_data$Resection == "Resected") / sum(patient_data$Resection == "Resected"),
    
    # Maximum abnormality values
    max_GM_abn = max(patient_data$z_score[patient_data$GM_Abn == 1]) * -1,
    max_WM_abn = max(patient_data$Mean_Abnormality[patient_data$WM_Abn == 1])
  )
  
  return(results)
}

# =============================================================================
# DATA VALIDATION FUNCTIONS
# =============================================================================

#' Validate data structure and content
#' @param data Data frame to validate
#' @param required_columns Vector of required column names
#' @return Logical indicating if data is valid
validate_data_structure <- function(data, required_columns) {
  missing_columns <- setdiff(required_columns, colnames(data))
  
  if (length(missing_columns) > 0) {
    warning(paste("Missing required columns:", paste(missing_columns, collapse = ", ")))
    return(FALSE)
  }
  
  return(TRUE)
}

#' Check for missing values in critical columns
#' @param data Data frame to check
#' @param critical_columns Vector of critical column names
#' @return Summary of missing values
check_missing_values <- function(data, critical_columns) {
  missing_summary <- data %>%
    select(all_of(critical_columns)) %>%
    summarise_all(~sum(is.na(.))) %>%
    pivot_longer(everything(), names_to = "column", values_to = "missing_count")
  
  return(missing_summary)
} 