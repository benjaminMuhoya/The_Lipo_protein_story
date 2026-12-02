overall_term_tests_once <- function(fit, term_labels) {
  term_map <- c("Lifestyle" = "Lifestyle", "Sex" = "Sex", "Age" = "Age",
                "Lifestyle×Age" = "Lifestyle:Age", "Lifestyle×Sex" = "Lifestyle:Sex")
  d1 <- drop1(fit, test = "F")
  vapply(term_labels, function(lbl) {
    target <- unname(term_map[lbl]); if (is.na(target) || !target %in% rownames(d1)) NA_real_ else d1[target, "Pr(>F)"]
  }, numeric(1))
}

prepare_bootstrap_biomarker <- function(bm, dat, n_target = 700) {
  base <- dplyr::transmute(dat, y = as.numeric(.data[[bm]]),
    Lifestyle = factor(.data[["lifestyle_group_MW"]], levels = c("Rural", "Urban")),
    Sex = factor(.data[["Sex"]], levels = c("Female", "Male")), Age = as.numeric(.data[["Age"]]))
  base <- dplyr::filter(base, is.finite(y), is.finite(Age), iqr_keep(y))
  base$Stratum <- interaction(base$Lifestyle, base$Sex, drop = TRUE)
  pools <- split(seq_len(nrow(base)), base$Stratum)
  tab <- lengths(pools); L <- vapply(strsplit(names(tab), "\\."), `[`, "", 1)
  totals <- tapply(tab, L, sum); targets <- as.integer(round(totals / sum(totals) * n_target)); names(targets) <- names(totals)
  targets[names(which.max(totals))] <- targets[names(which.max(totals))] + n_target - sum(targets)
  n_per <- as.integer(round(tab / totals[L] * targets[L])); n_per <- pmax(1L, n_per)
  for (lv in names(targets)) { idx <- which(L == lv); n_per[idx[which.max(tab[idx])]] <- n_per[idx[which.max(tab[idx])]] + targets[lv] - sum(n_per[idx]) }
  names(n_per) <- names(tab)
  list(base = base, pools = pools, n_per = n_per)
}
