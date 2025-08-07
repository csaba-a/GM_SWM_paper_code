# Data Processing Module for MRI Abnormalities Analysis
# Author: Csaba Kozma
# Date: 2024

# =============================================================================
# DATA LOADING FUNCTIONS
# =============================================================================

#' Load and prepare all data for analysis
#' @param load_project_path Path to the project loading script
#' @param postop_files_path Path to postoperative files
#' @param base_data_path Path to base data file
#' @return List containing all loaded data
load_analysis_data <- function(load_project_path = LOAD_PROJECT_PATH,
                              postop_files_path = POSTOP_FILES_PATH,
                              base_data_path = BASE_DATA_PATH) {
  
  cat("Loading analysis data...\n")
  
  # Load the project
  source(load_project_path)
  
  # Load postoperative files
  postop_files <- read_csv(postop_files_path)
  
  # Load base data
  load(base_data_path)
  
  # Return all loaded data
  data_list <- list(
    postop_files = postop_files,
    sub_pop_data = sub_pop_data,
    data_results = data_results,
    metadata = metadata,
    IDs_sub = IDs_sub,
    ROIs = ROIs
  )
  
  cat("Data loading completed.\n")
  return(data_list)
}

#' Process resection data and add to main dataset
#' @param sub_pop_data Main population data
#' @param patient_resection_data Patient resection data
#' @param resection_threshold Threshold for binarizing resection
#' @return Processed data with resection information
process_resection_information <- function(sub_pop_data, patient_resection_data, 
                                        resection_threshold = RESECTION_THRESHOLD) {
  
  cat("Processing resection information...\n")
  
  # Process ROI names in resection data
  patient_resection_roi <- process_roi_names(patient_resection_data)
  
  # Add resection data to main dataset
  sub_pop_data <- sub_pop_data %>% 
    left_join(patient_resection_roi, by = c("ID", "ROI"))
  
  # Binarize resection
  sub_pop_data <- process_resection_data(sub_pop_data, 
                                       proportion_column = "Proportion_Resected.y",
                                       threshold = resection_threshold)
  
  cat("Resection processing completed.\n")
  return(sub_pop_data)
}

# =============================================================================
# ABNORMALITY CALCULATION PIPELINE
# =============================================================================

#' Calculate abnormalities for all patients
#' @param sub_pop_data Main population data
#' @param data_results Results data with change points
#' @param rois Vector of ROI names
#' @return List containing compiled results and raw data
calculate_all_abnormalities <- function(sub_pop_data, data_results, rois) {
  
  cat("Calculating abnormalities for all patients...\n")
  
  thresholds_data_list <- list()
  list_brain_plot <- list()
  
  for (idx in 1:dim(data_results)[1]) {
    
    cat(sprintf("Processing patient %d of %d\n", idx, dim(data_results)[1]))
    
    # Get current patient data
    current_patient <- sub_pop_data %>%
      filter(ID == data_results$ID[idx])
    
    # Get change points for current patient
    gm_change_points <- data_results$Change_points_GM[data_results$ID == data_results$ID[idx]]
    wm_change_points <- data_results$Change_points_WM[data_results$ID == data_results$ID[idx]]
    
    # Calculate abnormalities
    current_patient <- calculate_patient_abnormalities(
      current_patient, gm_change_points, wm_change_points, rois
    )
    
    # Calculate resection proportions
    results_grouped <- calculate_resection_proportions(current_patient, rois)
    results_grouped$ID <- data_results$ID[idx]
    
    # Store results
    thresholds_data_list[[idx]] <- results_grouped
    list_brain_plot[[idx]] <- current_patient
  }
  
  # Compile results
  results_compiled <- do.call(bind_rows, thresholds_data_list)
  results_raw <- do.call(bind_rows, list_brain_plot)
  
  cat("Abnormality calculation completed.\n")
  
  return(list(
    results_compiled = results_compiled,
    results_raw = results_raw
  ))
}

#' Add metadata to compiled results
#' @param results_compiled Compiled results data
#' @param metadata Metadata data frame
#' @return Results with added metadata
add_metadata_to_results <- function(results_compiled, metadata) {
  
  cat("Adding metadata to results...\n")
  
  # Ensure ID columns are character type
  metadata$ID <- as.character(metadata$ID)
  results_compiled$ID <- as.character(results_compiled$ID)
  
  # Join metadata
  results_with_metadata <- results_compiled %>% 
    left_join(metadata, by = "ID")
  
  cat("Metadata addition completed.\n")
  return(results_with_metadata)
}

#' Process postoperative time information
#' @param results_compiled Results data with postoperative information
#' @param postop_files Postoperative files data
#' @return Results with processed time information
process_postoperative_time <- function(results_compiled, postop_files) {
  
  cat("Processing postoperative time information...\n")
  
  # Fix specific case if needed
  if (nrow(postop_files) >= 129) {
    postop_files$Post_op[129] <- "1397_20210125145954_1mm_Sag_MPRAGE_reformat_i00002"
  }
  
  # Extract day/time information
  for (i in 1:dim(postop_files)[1]) {
    postop_files$day_time[i] <- sub(POSTOP_FILE_PATTERN, "\\1", postop_files$Post_op[i])
  }
  
  # Ensure ID columns are character type
  postop_files$ID <- as.character(postop_files$ID)
  results_compiled$ID <- as.character(results_compiled$ID)
  
  # Join and process time information
  results_with_time <- results_compiled %>% 
    left_join(postop_files, by = "ID") %>%
    process_postop_time()
  
  cat("Postoperative time processing completed.\n")
  return(results_with_time)
}

#' Add additional metadata information
#' @param results_compiled Results data
#' @param additional_metadata Additional metadata data frame
#' @return Results with additional metadata
add_additional_metadata <- function(results_compiled, additional_metadata) {
  
  cat("Adding additional metadata...\n")
  
  # Ensure ID columns are character type
  additional_metadata$ID <- as.character(additional_metadata$ID)
  results_compiled$ID <- as.character(results_compiled$ID)
  
  # Join additional metadata
  results_with_additional <- results_compiled %>% 
    left_join(additional_metadata, by = "ID")
  
  # Binarize additional ILAE outcomes
  ilae_columns <- c("ILAE_Year2", "ILAE_Year3", "ILAE_Year4", "ILAE_Year5")
  results_with_additional <- binarize_ilae_outcomes(
    results_with_additional, ilae_columns, threshold = ILAE_SF_THRESHOLD
  )
  
  cat("Additional metadata processing completed.\n")
  return(results_with_additional)
}

# =============================================================================
# BRAIN PLOTTING DATA PREPARATION
# =============================================================================

#' Prepare data for brain plotting
#' @param results_raw Raw results data
#' @param ids_sub Vector of subject IDs
#' @return Data prepared for brain plotting
prepare_brain_plotting_data <- function(results_raw, ids_sub) {
  
  cat("Preparing brain plotting data...\n")
  
  # Process patient data for brain plotting
  patients_for_brain_plotting <- results_raw %>%
    mutate(ILAE_Year1 = case_when(
      ILAE_Year1 < 3 ~ "SF",
      ILAE_Year1 > 2 ~ "NSF"
    )) %>%
    mutate(Resection = case_when(
      Resection == "Resected" ~ 1,
      Resection == "Spared" ~ 0
    )) %>%
    convert_to_ipsilateral()
  
  # Group data for visualization
  visual_brain_tle <- patients_for_brain_plotting %>%
    ungroup() %>%
    group_by(ROI_Ipsi) %>%
    summarise(
      abn_union = sum(Abn) / length(ids_sub),
      abn_GM = sum(GM_Abn) / length(ids_sub),
      abn_WM = sum(WM_Abn) / length(ids_sub),
      abn_con = sum(Abn_con) / length(ids_sub),
      abn_dis = sum(Abn_dis) / length(ids_sub),
      res = sum(Resection) / length(ids_sub)
    )
  
  # Set contralateral resection to 0
  visual_brain_tle$res[str_detect(visual_brain_tle$ROI_Ipsi, "^rh")] <- 0
  
  cat("Brain plotting data preparation completed.\n")
  return(list(
    visual_brain_tle = visual_brain_tle,
    patients_for_brain_plotting = patients_for_brain_plotting
  ))
}

#' Prepare individual patient data for plotting
#' @param patients_for_brain_plotting Brain plotting data
#' @param patient_id Specific patient ID
#' @param ids_sub Vector of subject IDs
#' @return Individual patient plotting data
prepare_individual_plotting_data <- function(patients_for_brain_plotting, patient_id, ids_sub) {
  
  cat(sprintf("Preparing individual plotting data for patient %s...\n", patient_id))
  
  individual_data <- patients_for_brain_plotting %>%
    filter(ID == patient_id) %>%
    group_by(ROI_Ipsi) %>%
    summarise(
      abn_union = sum(Abn) / length(ids_sub),
      abn_GM = sum(GM_Abn) / length(ids_sub),
      abn_WM = sum(WM_Abn) / length(ids_sub),
      abn_con = sum(Abn_con) / length(ids_sub),
      abn_dis = sum(Abn_dis) / length(ids_sub)
    )
  
  cat("Individual plotting data preparation completed.\n")
  return(individual_data)
}

# =============================================================================
# DATA EXPORT FUNCTIONS
# =============================================================================

#' Export processed data to files
#' @param results_compiled Compiled results data
#' @param visual_brain_tle Brain plotting data
#' @param individual_data Individual patient data
#' @param output_paths List of output file paths
#' @return NULL
export_processed_data <- function(results_compiled, visual_brain_tle, individual_data = NULL,
                                output_paths = list(
                                  abnormality_data = ABNORMALITY_DATA_PATH,
                                  brain_plot_data = RES_PLOT_DATA_PATH,
                                  individual_plot_data = INDIV_PLOT_DATA_PATH
                                )) {
  
  cat("Exporting processed data...\n")
  
  # Ensure output directories exist
  ensure_directory_exists(dirname(output_paths$abnormality_data))
  ensure_directory_exists(dirname(output_paths$brain_plot_data))
  
  # Export compiled results
  write_csv(results_compiled, file = output_paths$abnormality_data)
  cat(sprintf("Exported abnormality data to: %s\n", output_paths$abnormality_data))
  
  # Export brain plotting data
  write_csv(visual_brain_tle, output_paths$brain_plot_data)
  cat(sprintf("Exported brain plotting data to: %s\n", output_paths$brain_plot_data))
  
  # Export individual data if provided
  if (!is.null(individual_data)) {
    write_csv(individual_data, output_paths$individual_plot_data)
    cat(sprintf("Exported individual plotting data to: %s\n", output_paths$individual_plot_data))
  }
  
  cat("Data export completed.\n")
} 