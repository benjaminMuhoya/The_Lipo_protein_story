root <- Sys.getenv("JULY_2026_PIPELINE_ROOT")
stopifnot(file.exists(file.path(root,"data","raw","RAW_Data_for_NMR_ANALYSIS.csv")))
scripts <- list.files(file.path(root,"scripts"),pattern="\\.R$",full.names=TRUE)
active <- scripts[!grepl("/original/",scripts)]
txt <- paste(unlist(lapply(active,readLines,warn=FALSE)),collapse="\n")
stopifnot(!grepl("/Users/bm0211/",txt,fixed=TRUE))
stopifnot(!grepl("OR = [0-9]",txt))
stopifnot(any(grepl("S_HDL_TG",readLines(file.path(root,"R","palettes_and_labels.R")))))
cat("Static tests passed\n")
