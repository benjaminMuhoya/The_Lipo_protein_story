# Reduced equivalence gate: the optimized extractor must return the same drop1 values
# as repeated calls without consuming RNG or altering sampled rows.
source(file.path(Sys.getenv("JULY_2026_PIPELINE_ROOT"),"R","project_helpers.R"))
source(project_path("R","bootstrap_functions.R"))
set.seed(42); d <- data.frame(y=rnorm(200),Lifestyle=factor(rep(c("Rural","Urban"),each=100)),Sex=factor(rep(c("Female","Male"),100)),Age=seq_len(200))
fit <- lm(y~Lifestyle+Sex+Age,d)
old <- vapply(c("Lifestyle","Sex","Age"),function(lbl){d1<-drop1(fit,test="F");d1[lbl,"Pr(>F)"]},numeric(1))
new <- overall_term_tests_once(fit,c("Lifestyle","Sex","Age"))
stopifnot(identical(unname(old),unname(new)))
cat("Bootstrap drop1 equivalence gate passed\n")
