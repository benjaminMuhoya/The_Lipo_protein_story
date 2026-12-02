root <- normalizePath(getwd(), mustWork=TRUE)
Sys.setenv(JULY_2026_PIPELINE_ROOT=root, JULY_2026_MODULES="23,24,25,26,29")
source(file.path(root,"run_all.R"))
