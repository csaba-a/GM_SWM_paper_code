# MRI Abnormalities Analysis

A comprehensive R-based analysis pipeline for studying MRI abnormalities in temporal lobe epilepsy (TLE) patients using rank order MCP approach with z-score analysis.

## Project Overview

This project implements a streamlined analysis pipeline for:
- Processing MRI data with grey matter (GM) and white matter (WM) abnormalities
- Calculating resection proportions and outcome predictions
- Statistical analysis including ROC curves and bootstrap validation
- Longitudinal outcome analysis across multiple years
- Visualization and plotting for publication-ready figures

## Project Structure

```
mri_abnormalities_analysis/
├── config/
│   └── config.R                 # Configuration file with paths and parameters
├── src/
│   ├── main_analysis.R          # Main analysis pipeline
│   ├── data_processing.R        # Core data processing functions
│   └── statistical_analysis.R   # Statistical analysis functions
├── utils/
│   ├── data_processing.R        # Utility functions for data processing
│   └── plotting.R               # Plotting and visualization functions
├── data/                        # Input data directory
├── output/                      # Output directory
│   ├── graphs/                  # Generated plots and graphs
│   ├── plots/                   # Additional plots
│   └── misc/                    # Miscellaneous output files
└── README.md                    # This file
```

## Installation and Setup

### Prerequisites

- R (version 4.0 or higher)
- Required R packages (see below)

### Required R Packages

```r
# Core packages
install.packages(c(
  "tidyverse",
  "readr", 
  "lubridate",
  "pROC",
  "reportROC",
  "ggplot2",
  "ggforce",
  "lme4"
))
```

### Configuration

1. Update the `config/config.R` file with your specific paths:
   ```r
   BASE_DIR <- "path/to/your/project"
   ```

2. Ensure your data files are in the correct locations:
   - `data/IDs_GM_WM_paper_Callum_Get_maskWithSite.csv`
   - `data/Base_data_final_myaparc250.RData`
   - `Load_project.R` (in your project root)

## Usage

### Quick Start

Run the complete analysis pipeline:

```r
# Set working directory to the project folder
setwd("path/to/mri_abnormalities_analysis")

# Source and run the main analysis
source("src/main_analysis.R")
results <- run_main_analysis()
```

### Custom Analysis

You can customize the analysis by modifying parameters:

```r
# Run analysis without bootstrap or plots
results <- run_main_analysis(
  run_bootstrap = FALSE,
  run_plots = FALSE
)

# Use custom configuration
results <- run_main_analysis(
  config_path = "path/to/custom/config.R"
)
```

### Individual Components

You can also run individual components:

```r
# Load configuration
source("config/config.R")

# Load utilities
source("utils/data_processing.R")
source("utils/plotting.R")
source("src/statistical_analysis.R")
source("src/data_processing.R")

# Run specific functions
data_list <- load_analysis_data()
abnormality_results <- calculate_all_abnormalities(...)
```

## Analysis Pipeline

The analysis consists of 10 main steps:

1. **Data Loading and Preprocessing**: Load all required data files
2. **Abnormality Calculation**: Calculate GM/WM abnormalities for all patients
3. **Metadata Integration**: Add clinical metadata and outcome information
4. **Brain Plotting Data Preparation**: Prepare data for brain visualization
5. **Data Export**: Export processed data to files
6. **Statistical Analysis**: Perform ROC analysis and statistical tests
7. **Plotting**: Generate publication-ready figures
8. **Bootstrap Analysis**: Perform bootstrap validation (optional)
9. **Longitudinal Analysis**: Analyze outcomes across multiple years
10. **Results Compilation**: Compile all results

## Key Functions

### Data Processing
- `load_analysis_data()`: Load all required data files
- `calculate_all_abnormalities()`: Calculate abnormalities for all patients
- `process_resection_information()`: Process resection data
- `prepare_brain_plotting_data()`: Prepare data for brain visualization

### Statistical Analysis
- `calculate_roc_statistics()`: Calculate ROC statistics
- `perform_wilcoxon_test()`: Perform Wilcoxon rank-sum test
- `perform_bootstrap_auc_analysis()`: Bootstrap analysis for AUC
- `analyze_longitudinal_outcomes()`: Longitudinal outcome analysis

### Plotting
- `create_outcome_violin_plot()`: Create violin plots for outcomes
- `create_roc_plot()`: Create ROC curves
- `create_bootstrap_box_plot()`: Create bootstrap results plots
- `create_auc_bar_plot()`: Create AUC bar plots

## Output Files

The analysis generates several output files:

### Data Files
- `output/misc/abnormality_data_PT.csv`: Main analysis results
- `output/misc/MATLAB_Plot_data/myparc250_plot_data_res.csv`: Brain plotting data
- `output/misc/MATLAB_Plot_data/myparc250_indiv_plot_data.csv`: Individual patient data

### Plots and Graphs
- `output/graphs/TLE_rank_approach_dis_myaparc125.pdf`: Discordance violin plot
- `output/graphs/Boot_TLE_AUC_across.pdf`: Bootstrap results
- `output/graphs/ILAE2345_AUCs.pdf`: Longitudinal AUC results
- `output/plots/ROC_Curves.pdf`: ROC curves
- `output/plots/GM_cp_250.pdf`: GM scatter plot

## Configuration Parameters

Key parameters can be modified in `config/config.R`:

- `RESECTION_THRESHOLD`: Threshold for binarizing resection (default: 0.1)
- `ILAE_SF_THRESHOLD`: Threshold for seizure-free classification (default: 3)
- `BOOTSTRAP_ITERATIONS`: Number of bootstrap iterations (default: 1000)
- `PLOT_WIDTH/HEIGHT`: Plot dimensions (default: 20cm)

## Data Requirements

### Input Data Format

The analysis expects the following data structure:

1. **Patient Data**: Contains GM/WM rank information and z-scores
2. **Resection Data**: Contains resection proportions for each ROI
3. **Metadata**: Contains clinical information and outcomes
4. **Results Data**: Contains change points for GM/WM abnormalities

### Required Columns

- `ID`: Patient identifier
- `ROI`: Region of interest identifier
- `GM_rank`, `WM_rank`: Rank information
- `z_score`, `Mean_Abnormality`: Abnormality measures
- `ILAE_Year1-5`: Outcome measures
- `Proportion_Resected`: Resection information

## Troubleshooting

### Common Issues

1. **Missing Data Files**: Ensure all required data files are in the correct locations
2. **Package Dependencies**: Install all required R packages
3. **Path Issues**: Update paths in `config/config.R`
4. **Memory Issues**: For large datasets, consider reducing bootstrap iterations

### Error Messages

- `"Directory does not exist"`: Update paths in configuration
- `"Missing required columns"`: Check data format and column names
- `"Package not found"`: Install missing R packages

## Contributing

To contribute to this project:

1. Fork the repository
2. Create a feature branch
3. Make your changes
4. Add tests if applicable
5. Submit a pull request

## Citation

If you use this analysis pipeline in your research, please cite:

```
Kozma C, Horsley J, Hall G, Simpson C, de Tisi J, Miserocchi A, McEvoy AW, Vos SB, Winston GP, Wang Y, Duncan JS, Taylor PN. Combined impact of gray and superficial white matter abnormalities: Implications for epilepsy surgery. Epilepsia. 2025 Jun 10. doi: 10.1111/epi.18494. Epub ahead of print. PMID: 40492982.
```

## License

This project is licensed under the MIT License - see the LICENSE file for details.

## Contact

For questions or issues, please contact:
- Author: Csaba Kozma
- Email: [c.a.kozma2@newcastle.ac.uk]

