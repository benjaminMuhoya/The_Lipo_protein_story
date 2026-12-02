args <- commandArgs(trailingOnly=FALSE)
file_arg <- sub("^--file=","",args[grepl("^--file=",args)])
root <- if(length(file_arg)) normalizePath(file.path(dirname(file_arg),".."),mustWork=TRUE) else normalizePath(getwd(),mustWork=TRUE)
Sys.setenv(JULY_2026_PIPELINE_ROOT=root)
setwd(root)
source(file.path(root,"R","project_helpers.R"))
ensure_dirs(c(file.path(root,"logs"),file.path(root,"results")))

lock_dir <- file.path(root,"logs","run_long_analyses.lock")
if (dir.exists(lock_dir)) {
  pid_file <- file.path(lock_dir,"pid")
  old_pid <- if(file.exists(pid_file)) suppressWarnings(as.integer(readLines(pid_file,n=1,warn=FALSE))) else NA_integer_
  active <- !is.na(old_pid)&&system2("kill",c("-0",old_pid),stdout=FALSE,stderr=FALSE)==0
  if (active) stop("Another run_long_analyses.R process appears to be active (PID ",old_pid,"): ",lock_dir,call.=FALSE)
  unlink(lock_dir,recursive=TRUE)
}
if (!dir.create(lock_dir,showWarnings=FALSE)) stop("Could not create long-run lock: ",lock_dir,call.=FALSE)
writeLines(as.character(Sys.getpid()),file.path(lock_dir,"pid"))
on.exit(unlink(lock_dir,recursive=TRUE),add=TRUE)

log_file <- file.path(root,"logs","long_analyses_console.log")
status_file <- file.path(root,"logs","long_analyses_stage_status.csv")
con <- file(log_file,open="at")
sink(con,type="output",split=TRUE);sink(con,type="message")
on.exit({sink(type="message");sink(type="output");close(con)},add=TRUE)

now_text <- function() format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z")
atomic_write_csv <- function(x,path) {
  tmp <- paste0(path,".tmp")
  utils::write.csv(x,tmp,row.names=FALSE,na="")
  if (!file.exists(tmp)||file.info(tmp)$size<=0) stop("Could not create status checkpoint: ",tmp)
  if (file.exists(path)) file.remove(path)
  if (!file.rename(tmp,path)) stop("Could not finalize status checkpoint: ",path)
}
valid_file <- function(path) file.exists(path)&&!is.na(file.info(path)$size)&&file.info(path)$size>0
validate_outputs <- function(paths) {
  ok <- vapply(paths,valid_file,logical(1))
  list(valid=all(ok),valid_paths=paths[ok],missing_paths=paths[!ok])
}
validate_spec_outputs <- function(spec) validate_outputs(spec$outputs)
append_status <- function(row) {
  old <- if(file.exists(status_file)) tryCatch(utils::read.csv(status_file,stringsAsFactors=FALSE),error=function(e)data.frame()) else data.frame()
  out <- dplyr::bind_rows(old,row)
  atomic_write_csv(out,status_file)
}
analysis_log <- function(folder,text) {
  log_dir <- file.path(root,"results",folder,"logs");dir.create(log_dir,recursive=TRUE,showWarnings=FALSE)
  cat(paste0(now_text()," ",text,"\n"),file=file.path(log_dir,"long_runner_stage.log"),append=TRUE)
}

# A prior module-09 failure occurred after valid files were written in its root.
# Normalize those partial files before validation; no analysis is rerun here.
normalize_composition_outputs <- function() {
  base <- file.path(root,"results","lipoprotein_composition")
  dir.create(file.path(base,"figures"),recursive=TRUE,showWarnings=FALSE)
  dir.create(file.path(base,"model_results"),recursive=TRUE,showWarnings=FALSE)
  for(src in list.files(base,pattern="[.]csv$",full.names=TRUE,recursive=FALSE)) {
    dest <- file.path(base,"model_results",basename(src));if(!file.exists(dest))file.rename(src,dest)
  }
  for(src in list.files(base,pattern="[.]png$",full.names=TRUE,recursive=FALSE)) {
    dest <- file.path(base,"figures",basename(src));if(!file.exists(dest))file.rename(src,dest)
  }
}
normalize_composition_outputs()

stage_specs <- list(
  list(module="09_lipoprotein_composition.R",folder="lipoprotein_composition",stage="statistics",
       outputs=file.path(root,"results","lipoprotein_composition","model_results",c("Compositional_Overall_Subclass_PERMANOVA.csv","Compositional_Pairwise_Subclass_PERMANOVA_FDR.csv","Compositional_Subclass_Betadisper_Diagnostic.csv","Compositional_Lifestyle_Within_Subclass_Adjusted_PERMANOVA_BH_FDR.csv","TG_vs_Rest_Logratio_Overall_Test.csv","CE_vs_Rest_Logratio_Overall_Test.csv","FC_vs_Rest_Logratio_Overall_Test.csv","PL_vs_Rest_Logratio_Overall_Test.csv")),runner="module"),
  list(module="09_lipoprotein_composition.R",folder="lipoprotein_composition",stage="plots",
       outputs=file.path(root,"results","lipoprotein_composition",c("figures/Lipoprotein_Lipid_Composition_Boxplots.png","figures/Lipoprotein_Lipid_Distribution_Boxplots.png","figures/HDL_Subclass_Distribution_Finland_vs_HongKong.png","plot_data/lipoprotein_composition_exact_plot_data.csv","plot_data/lipoprotein_distribution_exact_plot_data.csv")),runner="module"),
  list(module="15_mediation_marker_to_metabolite.R",folder="mediation_marker_to_metabolite",stage="statistics",
       outputs=file.path(root,"results","mediation_marker_to_metabolite",c("tables/Mediation_AllResults_ForPlotting_Flipped.csv","diagnostics/Mediation_Bubble_Input_QCfiltered.csv","diagnostics/QC_Table_Mediation_Sign_Checks.csv")),runner="module"),
  list(module="15_mediation_marker_to_metabolite.R",folder="mediation_marker_to_metabolite",stage="plots",
       outputs=file.path(root,"results","mediation_marker_to_metabolite",c("figures/Bubble_Heatmap_HDL_Mediation_QCfiltered.png","figures/Bubble_Heatmap_LDL_IDL_Mediation_QCfiltered.png","figures/Bubble_Heatmap_VLDL_Mediation_QCfiltered.png")),runner="saved_mediation_plots")
)

cat("\nLong analysis resume run started:",format(Sys.time()),"\n")
source(file.path(root,"scripts","00_setup.R"),local=.GlobalEnv)
source(file.path(root,"scripts","01_data_preparation.R"),local=.GlobalEnv)

statistics_valid <- list()
statistics_reran <- list()
for(spec in stage_specs) {
  key <- paste(spec$module,spec$stage,sep="::")
  before <- validate_spec_outputs(spec)
  if (spec$stage=="plots") {
    stat_key <- paste(spec$module,"statistics",sep="::")
    if (!isTRUE(statistics_valid[[stat_key]])) {
      msg <- "blocked because validated statistical results are unavailable"
      row <- data.frame(module=spec$module,stage=spec$stage,start_time=now_text(),finish_time=now_text(),status="blocked",error_message=msg,validated_outputs=paste(before$valid_paths,collapse=";"),stringsAsFactors=FALSE)
      append_status(row);analysis_log(spec$folder,paste("BLOCKED",spec$stage,msg));cat("=== BLOCKED",spec$module,spec$stage,msg,"===\n");next
    }
    if (isTRUE(statistics_reran[[stat_key]])) before <- list(valid=FALSE,valid_paths=character(),missing_paths=paste0(spec$outputs," [refresh required after statistics rerun]"))
  }
  if (before$valid) {
    statistics_valid[[key]] <- TRUE
    row <- data.frame(module=spec$module,stage=spec$stage,start_time=now_text(),finish_time=now_text(),status="skipped_valid",error_message="",validated_outputs=paste(spec$outputs,collapse=";"),stringsAsFactors=FALSE)
    append_status(row);analysis_log(spec$folder,paste("SKIPPED",spec$stage,"all required outputs valid"));cat("=== SKIPPED VALID",spec$module,spec$stage,"===\n");next
  }
  started <- now_text();reason <- paste("output validation failed; missing/empty:",paste(before$missing_paths,collapse=", "))
  cat("=== RUN/RESUME",spec$module,spec$stage,reason,"===\n");analysis_log(spec$folder,paste("RUN/RESUME",spec$stage,reason))
  error_message <- ""
  tryCatch({
    if (spec$runner=="module") {
      Sys.setenv(LONG_ANALYSIS_STAGE=spec$stage)
      on.exit(Sys.unsetenv("LONG_ANALYSIS_STAGE"),add=TRUE)
      source(file.path(root,"scripts",spec$module),local=.GlobalEnv)
      Sys.unsetenv("LONG_ANALYSIS_STAGE")
    } else if (spec$runner=="saved_mediation_plots") {
      source(file.path(root,"scripts","support","plot_saved_mediation_results.R"),local=.GlobalEnv)
    }
  },error=function(e){error_message<<-conditionMessage(e);Sys.unsetenv("LONG_ANALYSIS_STAGE")})
  after <- validate_spec_outputs(spec)
  status <- if(!nzchar(error_message)&&after$valid) "completed" else "failed"
  if(!after$valid) {
    validation_error <- paste("required outputs missing/empty after stage:",paste(after$missing_paths,collapse=", "))
    error_message <- paste(c(error_message,validation_error)[nzchar(c(error_message,validation_error))],collapse=" | ")
  }
  statistics_valid[[key]] <- identical(status,"completed")
  if (spec$stage=="statistics"&&identical(status,"completed")) statistics_reran[[key]] <- TRUE
  row <- data.frame(module=spec$module,stage=spec$stage,start_time=started,finish_time=now_text(),status=status,error_message=error_message,validated_outputs=paste(after$valid_paths,collapse=";"),stringsAsFactors=FALSE)
  append_status(row);analysis_log(spec$folder,paste(toupper(status),spec$stage,error_message));cat("===",toupper(status),spec$module,spec$stage,error_message,"===\n")
}

writeLines(capture.output(sessionInfo()),file.path(root,"logs","long_analyses_session_info.txt"))
cat("Long analysis resume run finished:",format(Sys.time()),"\n")
unlink(lock_dir,recursive=TRUE)
