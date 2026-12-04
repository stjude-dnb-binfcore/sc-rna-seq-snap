#################################################################################
# This will run all scripts in the module
#################################################################################
# Load the Package with a Specific Library Path
# .libPaths("/home/user/R/x86_64-pc-linux-gnu-library/4.4")
#################################################################################
# Load library
suppressPackageStartupMessages({
  library(yaml)
  library(tidyverse)
  })

#################################################################################
# Load config: WDL/Sprocket uses inputs/project_parameters.generated.yaml
# (DAEDALUS_CONFIG_FILE is set by the static WDL tasks). Interactive, LSF, and
# launch_full_pipeline.sh use project_parameters.Config.yaml.
daedalus_root <- normalizePath("../..", winslash = "/")
source(file.path(daedalus_root, "scripts", "daedalus_read_config.R"))
yaml <- daedalus_load_project_config(daedalus_root)

#################################################################################
# Set up directories and paths to root_dir and analysis_dir
root_dir <- yaml$root_dir
analysis_dir <- file.path(root_dir, "analyses", "cell-contamination-removal-analysis") 
report_dir <- file.path(analysis_dir, "plots") 

################################################################################################################
# step 4 - Run markers
future_globals_value <- as.numeric(yaml$future_globals_value_contamination) * 1024^3
resolution = yaml$resolution_find_markers

rmarkdown::render('04-find-markers.Rmd', clean = TRUE,
                  output_dir = file.path(report_dir),
                  output_file = c(paste('Report-', 'find-markers', '-', Sys.Date(), sep = '')),
                  output_format = 'all',
                  params = list(resolution_list = yaml$resolution_list_find_markers, 
                                n_value = yaml$n_value_find_markers,
                                assay = yaml$assay_contamination_module,
                                genome_name = yaml$genome_name_cellranger,
                                root_dir = yaml$root_dir,
                                PROJECT_NAME = yaml$PROJECT_NAME,
                                PI_NAME = yaml$PI_NAME,
                                TASK_ID = yaml$TASK_ID,
                                PROJECT_LEAD_NAME = yaml$PROJECT_LEAD_NAME,
                                DEPARTMENT = yaml$DEPARTMENT,
                                LEAD_ANALYSTS = yaml$LEAD_ANALYSTS,
                                GROUP_LEAD = yaml$GROUP_LEAD,
                                CONTACT_EMAIL = yaml$CONTACT_EMAIL,
                                PIPELINE = yaml$PIPELINE, 
                                START_DATE = yaml$START_DATE,
                                COMPLETION_DATE = yaml$COMPLETION_DATE))
