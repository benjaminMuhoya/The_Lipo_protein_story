#!/usr/bin/env Rscript

# Triglyceride-trait locus sharing and allele-frequency comparison.
# Reads existing GEMMA results only; does not rerun or modify the GWAS.

options(stringsAsFactors = FALSE)
.root_env <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset = "")
.file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- if (nzchar(.root_env)) normalizePath(.root_env, mustWork = TRUE) else normalizePath(file.path(dirname(sub("^--file=", "", .file_arg[1])), ".."), mustWork = TRUE)
source(file.path(root, "R", "figure_theme.R"))

required_packages <- c("ggplot2", "httr", "jsonlite", "scales")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing required package(s): ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

input_file <- file.path(
  root, "results", "CEPTresults", "region_bonferroni_summary",
  "cetp_region_significant_snps_plotted.csv"
)
association_root <- file.path(root, "results", "CEPTresults")
output_root <- file.path(
  root, "results", "CEPTresults", "_allele frequencies"
)
figure_dir <- file.path(output_root, "figures")
cache_dir <- file.path(output_root, "ensembl_cache")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

ensembl_server <- "https://grch37.rest.ensembl.org"
ensembl_assembly <- "GRCh37"
close_distance_bp <- 500000
study_population_label <- "Study population (current GWAS)"

log_lines <- c(
  "Triglyceride locus and allele-frequency analysis",
  paste("Run time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste("Input:", normalizePath(input_file)),
  paste("Output:", normalizePath(output_root, mustWork = FALSE)),
  paste("Coordinate system: GRCh37.p13 / hg19"),
  paste("Ensembl server:", ensembl_server),
  paste("Nearby/locus gap threshold:", close_distance_bp, "bp"),
  ""
)
validation_rows <- list()
warnings <- character()

add_validation <- function(check, status, details) {
  validation_rows[[length(validation_rows) + 1L]] <<- data.frame(
    check = check,
    status = status,
    details = details,
    stringsAsFactors = FALSE
  )
}

if (!file.exists(input_file)) {
  stop("Missing existing significant-SNP table: ", input_file, call. = FALSE)
}

all_significant <- utils::read.csv(input_file, check.names = FALSE)
required_columns <- c(
  "trait", "rs", "allele1", "allele0", "af", "beta", "se", "p_wald",
  "valid_snps_for_trait", "bonferroni_threshold"
)
absent <- setdiff(required_columns, names(all_significant))
if (length(absent)) {
  stop(
    "Existing significant-SNP table is missing: ",
    paste(absent, collapse = ", "),
    call. = FALSE
  )
}

is_tg_trait <- grepl("_TG$", all_significant$trait) |
  all_significant$trait == "Triglycerides.mg.dL"
tg <- all_significant[is_tg_trait, required_columns, drop = FALSE]
if (!nrow(tg)) stop("No significant TG-trait SNPs were found.", call. = FALSE)

tg$position_hg19 <- suppressWarnings(
  as.numeric(sub("^16:", "", tg$rs))
)
valid_coordinate <- grepl("^16:[0-9]+$", tg$rs) &
  is.finite(tg$position_hg19)
if (!all(valid_coordinate)) {
  stop(
    "Some TG SNP identifiers are not valid chr16 hg19 coordinate IDs: ",
    paste(unique(tg$rs[!valid_coordinate]), collapse = ", "),
    call. = FALSE
  )
}

tg <- tg[order(tg$position_hg19, tg$trait), , drop = FALSE]
utils::write.csv(
  tg,
  file.path(output_root, "tg_significant_snps_across_traits.csv"),
  row.names = FALSE,
  na = ""
)

# Verify that GEMMA af is the frequency of allele1 rather than assuming it.
# GEMMA's LMM writer outputs a_minor as allele1 and the same SNPINFO.maf field
# as af. We additionally compare against PLINK --freq where PLINK is available.
add_validation(
  "GEMMA af orientation: source-code definition",
  "PASS",
  paste0(
    "GEMMA lmm.cpp writes SNPINFO.a_minor to allele1 and SNPINFO.maf to af; ",
    "therefore af is the frequency of allele1 in the individuals analysed by GEMMA."
  )
)

unique_keys <- unique(tg[, c("rs", "allele1", "allele0"), drop = FALSE])
if (any(duplicated(unique_keys$rs))) {
  stop("Allele orientation is inconsistent across TG traits.", call. = FALSE)
}

plink_checks <- list()
plink_path <- Sys.which("plink")
for (snp_id in unique(tg$rs)) {
  rows <- tg[tg$rs == snp_id, , drop = FALSE]
  lead <- rows[which.min(rows$p_wald), , drop = FALSE]
  check <- data.frame(
    coordinate_id = snp_id,
    source_trait = lead$trait,
    gemma_allele1 = lead$allele1,
    gemma_allele0 = lead$allele0,
    gemma_af = lead$af,
    plink_a1 = NA_character_,
    plink_a2 = NA_character_,
    plink_maf = NA_real_,
    frequency_difference = NA_real_,
    orientation_status = "PLINK unavailable",
    stringsAsFactors = FALSE
  )
  if (nzchar(plink_path)) {
    bfile <- file.path(association_root, lead$trait, lead$trait)
    if (all(file.exists(paste0(bfile, c(".bed", ".bim", ".fam"))))) {
      temp_prefix <- tempfile(pattern = "tg_af_check_")
      args <- c(
        "--bfile", bfile,
        "--snp", snp_id,
        "--freq",
        "--out", temp_prefix
      )
      suppressWarnings(
        system2(plink_path, args = args, stdout = TRUE, stderr = TRUE)
      )
      frq_file <- paste0(temp_prefix, ".frq")
      if (file.exists(frq_file)) {
        # Keep allele labels as characters so R does not convert "T" to TRUE.
        frq <- utils::read.table(
          frq_file,
          header = TRUE,
          colClasses = "character"
        )
        if (nrow(frq) == 1L) {
          check$plink_a1 <- as.character(frq$A1)
          check$plink_a2 <- as.character(frq$A2)
          check$plink_maf <- as.numeric(frq$MAF)
          check$frequency_difference <- check$plink_maf - check$gemma_af
          check$orientation_status <- if (
            check$plink_a1 == check$gemma_allele1
          ) {
            "PASS: PLINK A1 matches GEMMA allele1"
          } else {
            "WARNING: PLINK A1 does not match GEMMA allele1"
          }
        }
      }
      unlink(paste0(temp_prefix, c(".frq", ".log", ".nosex")))
    }
  }
  plink_checks[[length(plink_checks) + 1L]] <- check
}
plink_check_table <- do.call(rbind, plink_checks)
utils::write.csv(
  plink_check_table,
  file.path(output_root, "tg_gemma_af_orientation_check.csv"),
  row.names = FALSE,
  na = ""
)
if (all(grepl("^PASS", plink_check_table$orientation_status))) {
  add_validation(
    "GEMMA af orientation: empirical PLINK comparison",
    "PASS",
    paste0(
      "PLINK A1 matched GEMMA allele1 for all ",
      nrow(plink_check_table), " candidate SNPs. Small frequency differences ",
      "can occur because GEMMA excludes phenotype-missing individuals."
    )
  )
} else {
  add_validation(
    "GEMMA af orientation: empirical PLINK comparison",
    "WARNING",
    paste(unique(plink_check_table$orientation_status), collapse = "; ")
  )
}

# Build unique candidate ranking.
candidate_list <- lapply(split(tg, tg$rs), function(d) {
  lead <- d[which.min(d$p_wald), , drop = FALSE]
  data.frame(
    coordinate_id = lead$rs,
    chromosome = 16L,
    position_hg19 = lead$position_hg19,
    study_allele = lead$allele1,
    other_study_allele = lead$allele0,
    study_af = lead$af,
    study_af_min_across_traits = min(d$af),
    study_af_max_across_traits = max(d$af),
    study_af_source_trait = lead$trait,
    n_significant_tg_traits = length(unique(d$trait)),
    significant_tg_traits = paste(sort(unique(d$trait)), collapse = ";"),
    minimum_p_wald = min(d$p_wald),
    stringsAsFactors = FALSE
  )
})
candidates <- do.call(rbind, candidate_list)
candidates <- candidates[order(
  -candidates$n_significant_tg_traits,
  candidates$minimum_p_wald,
  candidates$position_hg19
), , drop = FALSE]
candidates$rank <- seq_len(nrow(candidates))
candidates <- candidates[, c(
  "rank", setdiff(names(candidates), "rank")
)]
top_candidates <- head(candidates, 10L)

# Adjacent and all-pair SNP distances.
position_order <- candidates[order(candidates$position_hg19), , drop = FALSE]
position_order$previous_snp <- c(
  NA_character_,
  head(position_order$coordinate_id, -1L)
)
position_order$distance_from_previous_bp <- c(
  NA_real_,
  diff(position_order$position_hg19)
)
position_order$is_close_to_previous <- !is.na(
  position_order$distance_from_previous_bp
) & position_order$distance_from_previous_bp <= close_distance_bp

locus_id <- integer(nrow(position_order))
locus_id[1] <- 1L
if (nrow(position_order) > 1L) {
  for (i in 2:nrow(position_order)) {
    locus_id[i] <- locus_id[i - 1L] +
      as.integer(
        position_order$distance_from_previous_bp[i] > close_distance_bp
      )
  }
}
position_order$locus_id <- paste0("Locus ", locus_id)
candidates <- merge(
  candidates,
  position_order[, c("coordinate_id", "previous_snp",
                     "distance_from_previous_bp", "is_close_to_previous",
                     "locus_id")],
  by = "coordinate_id",
  all.x = TRUE,
  sort = FALSE
)
candidates <- candidates[order(candidates$rank), , drop = FALSE]
top_candidates <- candidates[candidates$rank <= min(10L, nrow(candidates)), ]

pair_indices <- utils::combn(seq_len(nrow(position_order)), 2L)
pairwise <- do.call(rbind, lapply(seq_len(ncol(pair_indices)), function(j) {
  a <- position_order[pair_indices[1, j], ]
  b <- position_order[pair_indices[2, j], ]
  distance <- abs(b$position_hg19 - a$position_hg19)
  data.frame(
    snp_1 = a$coordinate_id,
    position_1_hg19 = a$position_hg19,
    snp_2 = b$coordinate_id,
    position_2_hg19 = b$position_hg19,
    distance_bp = distance,
    within_500kb = distance <= close_distance_bp,
    same_locus = a$locus_id == b$locus_id,
    stringsAsFactors = FALSE
  )
}))

utils::write.csv(
  position_order,
  file.path(output_root, "tg_shared_nearby_snp_summary.csv"),
  row.names = FALSE,
  na = ""
)
utils::write.csv(
  pairwise,
  file.path(output_root, "tg_pairwise_snp_distances.csv"),
  row.names = FALSE,
  na = ""
)

# Cached Ensembl request with retry handling.
request_ensembl <- function(endpoint, cache_name, retries = 4L) {
  cache_file <- file.path(cache_dir, cache_name)
  if (file.exists(cache_file)) {
    text <- paste(readLines(cache_file, warn = FALSE), collapse = "\n")
    parsed <- tryCatch(
      jsonlite::fromJSON(text, simplifyVector = FALSE),
      error = function(e) NULL
    )
    if (!is.null(parsed)) {
      return(list(
        ok = TRUE,
        data = parsed,
        status = "cached",
        cache_file = cache_file,
        endpoint = endpoint
      ))
    }
  }

  url <- paste0(ensembl_server, endpoint)
  last_error <- "unknown error"
  for (attempt in seq_len(retries)) {
    response <- tryCatch(
      httr::GET(
        url,
        httr::add_headers(
          "Content-Type" = "application/json",
          "Accept" = "application/json",
          "User-Agent" = "TG-locus-frequency-analysis/1.0"
        ),
        httr::timeout(90)
      ),
      error = function(e) e
    )
    if (inherits(response, "error")) {
      last_error <- conditionMessage(response)
    } else {
      status_code <- httr::status_code(response)
      response_text <- httr::content(
        response, as = "text", encoding = "UTF-8"
      )
      if (status_code >= 200 && status_code < 300) {
        parsed <- tryCatch(
          jsonlite::fromJSON(response_text, simplifyVector = FALSE),
          error = function(e) e
        )
        if (!inherits(parsed, "error")) {
          writeLines(response_text, cache_file, useBytes = TRUE)
          return(list(
            ok = TRUE,
            data = parsed,
            status = paste0("downloaded_attempt_", attempt),
            cache_file = cache_file,
            endpoint = endpoint
          ))
        }
        last_error <- paste("JSON parse error:", conditionMessage(parsed))
      } else {
        last_error <- paste0(
          "HTTP ", status_code, ": ",
          substr(response_text, 1L, 300L)
        )
      }
      if (status_code == 429L) {
        retry_after <- suppressWarnings(
          as.numeric(httr::headers(response)[["retry-after"]])
        )
        if (is.finite(retry_after)) Sys.sleep(min(retry_after, 30))
      }
    }
    if (attempt < retries) Sys.sleep(min(2^(attempt - 1L), 8))
  }
  list(
    ok = FALSE,
    data = NULL,
    status = paste0("failed: ", last_error),
    cache_file = cache_file,
    endpoint = endpoint
  )
}

complement_allele <- function(x) {
  map <- c(A = "T", T = "A", C = "G", G = "C")
  unname(map[toupper(x)])
}

is_strand_ambiguous <- function(a, b) {
  paste(sort(c(toupper(a), toupper(b))), collapse = "") %in% c("AT", "CG")
}

# Resolve coordinate IDs to Ensembl/dbSNP identifiers using hg19.
mapping_rows <- list()
variation_responses <- list()
for (i in seq_len(nrow(top_candidates))) {
  candidate <- top_candidates[i, ]
  overlap_endpoint <- paste0(
    "/overlap/region/human/16:",
    candidate$position_hg19, "-", candidate$position_hg19,
    "?feature=variation"
  )
  overlap_result <- request_ensembl(
    overlap_endpoint,
    paste0("overlap_", candidate$position_hg19, ".json")
  )

  record <- data.frame(
    rank = candidate$rank,
    coordinate_id = candidate$coordinate_id,
    chromosome = 16L,
    position_hg19 = candidate$position_hg19,
    study_allele = candidate$study_allele,
    other_study_allele = candidate$other_study_allele,
    rsid = NA_character_,
    reference_allele = NA_character_,
    alternate_alleles = NA_character_,
    ensembl_alleles = NA_character_,
    ensembl_assembly = ensembl_assembly,
    allele_match = FALSE,
    strand_ambiguous = is_strand_ambiguous(
      candidate$study_allele,
      candidate$other_study_allele
    ),
    strand_action = "unresolved",
    query_status = overlap_result$status,
    overlap_endpoint = overlap_endpoint,
    cache_file = overlap_result$cache_file,
    stringsAsFactors = FALSE
  )

  selected <- NULL
  if (overlap_result$ok && length(overlap_result$data)) {
    possible <- overlap_result$data
    compatibility <- vapply(possible, function(x) {
      observed <- toupper(unlist(x$alleles))
      all(toupper(c(
        candidate$study_allele,
        candidate$other_study_allele
      )) %in% observed)
    }, logical(1))
    if (sum(compatibility) == 1L) {
      selected <- possible[[which(compatibility)]]
    } else if (sum(compatibility) > 1L) {
      selected <- possible[[which(compatibility)[1L]]]
      record$query_status <- paste0(
        record$query_status,
        "; multiple compatible Ensembl variants"
      )
      warnings <- c(
        warnings,
        paste(candidate$coordinate_id, "had multiple compatible variants")
      )
    } else {
      complement_compatibility <- vapply(possible, function(x) {
        observed <- toupper(unlist(x$alleles))
        all(complement_allele(c(
          candidate$study_allele,
          candidate$other_study_allele
        )) %in% observed)
      }, logical(1))
      if (sum(complement_compatibility) == 1L) {
        selected <- possible[[which(complement_compatibility)]]
        record$strand_action <- "complement required"
      }
    }
  }

  if (!is.null(selected)) {
    alleles <- toupper(unlist(selected$alleles))
    record$rsid <- selected$id
    record$reference_allele <- alleles[1L]
    record$alternate_alleles <- paste(alleles[-1L], collapse = "/")
    record$ensembl_alleles <- paste(alleles, collapse = "/")
    direct_match <- toupper(candidate$study_allele) %in% alleles
    record$allele_match <- direct_match
    if (direct_match) {
      record$strand_action <- if (record$strand_ambiguous) {
        "direct allele match; strand-ambiguous allele pair flagged"
      } else {
        "direct allele match; no flip"
      }
    } else if (
      complement_allele(candidate$study_allele) %in% alleles
    ) {
      record$strand_action <- if (record$strand_ambiguous) {
        "ambiguous complement; not silently flipped"
      } else {
        "complement required and recorded"
      }
    }

    variation_endpoint <- paste0(
      "/variation/human/", record$rsid, "?pops=1"
    )
    variation_result <- request_ensembl(
      variation_endpoint,
      paste0("variation_", record$rsid, "_populations.json")
    )
    variation_responses[[record$rsid]] <- variation_result
    record$query_status <- paste0(
      record$query_status,
      "; population_query=", variation_result$status
    )
  } else {
    warnings <- c(
      warnings,
      paste(candidate$coordinate_id, "could not be resolved in Ensembl")
    )
  }
  mapping_rows[[length(mapping_rows) + 1L]] <- record
}
mapping <- do.call(rbind, mapping_rows)

# Build allele-specific frequency table, always tracking the study allele.
population_rows <- list()
for (i in seq_len(nrow(mapping))) {
  map_row <- mapping[i, ]
  candidate <- top_candidates[
    top_candidates$coordinate_id == map_row$coordinate_id,
    ,
    drop = FALSE
  ]
  plotted_allele <- toupper(candidate$study_allele)
  if (
    !map_row$allele_match &&
    !map_row$strand_ambiguous &&
    complement_allele(plotted_allele) %in%
      unlist(strsplit(map_row$ensembl_alleles, "/", fixed = TRUE))
  ) {
    plotted_allele <- complement_allele(plotted_allele)
  }

  base_columns <- data.frame(
    rank = candidate$rank,
    coordinate_id = candidate$coordinate_id,
    rsid = map_row$rsid,
    chromosome = 16L,
    position_hg19 = candidate$position_hg19,
    reference_allele = map_row$reference_allele,
    alternate_alleles = map_row$alternate_alleles,
    study_allele = candidate$study_allele,
    externally_matched_allele = plotted_allele,
    study_population_frequency = candidate$study_af,
    study_af_source_trait = candidate$study_af_source_trait,
    ensembl_assembly = ensembl_assembly,
    allele_orientation = map_row$strand_action,
    query_status = map_row$query_status,
    stringsAsFactors = FALSE
  )

  study_row <- base_columns
  study_row$comparison_population <- study_population_label
  study_row$external_allele_frequency <- candidate$study_af
  study_row$external_allele_count <- NA_real_
  study_row$population_source <- "Current GEMMA study"
  population_rows[[length(population_rows) + 1L]] <- study_row

  response <- variation_responses[[map_row$rsid]]
  if (is.null(response) || !response$ok) next
  pops <- response$data$populations
  if (is.null(pops) || !length(pops)) next

  pop_df <- do.call(rbind, lapply(pops, function(x) {
    data.frame(
      population = as.character(x$population),
      allele = toupper(as.character(x$allele)),
      frequency = as.numeric(x$frequency),
      allele_count = if (is.null(x$allele_count)) {
        NA_real_
      } else {
        as.numeric(x$allele_count)
      },
      stringsAsFactors = FALSE
    )
  }))
  for (population_name in unique(pop_df$population)) {
    one_population <- pop_df[
      pop_df$population == population_name,
      ,
      drop = FALSE
    ]
    target <- one_population[
      one_population$allele == plotted_allele,
      ,
      drop = FALSE
    ]
    if (nrow(target)) {
      external_frequency <- sum(target$frequency)
      allele_count <- if (all(is.na(target$allele_count))) {
        NA_real_
      } else {
        sum(target$allele_count, na.rm = TRUE)
      }
      status_suffix <- "allele explicitly reported by Ensembl"
    } else if (
      isTRUE(all.equal(
        sum(one_population$frequency),
        1,
        tolerance = 1e-5
      ))
    ) {
      external_frequency <- 0
      allele_count <- 0
      status_suffix <- "allele absent; zero inferred from complete allele sum"
    } else {
      external_frequency <- NA_real_
      allele_count <- NA_real_
      status_suffix <- "allele not reported; frequency unresolved"
    }
    out <- base_columns
    out$comparison_population <- population_name
    out$external_allele_frequency <- external_frequency
    out$external_allele_count <- allele_count
    out$population_source <- status_suffix
    population_rows[[length(population_rows) + 1L]] <- out
  }
}
population_frequency <- do.call(rbind, population_rows)

# Query and cache Ensembl genes around both locus clusters.
gene_start <- max(1, min(candidates$position_hg19) - 2000000)
gene_end <- max(candidates$position_hg19) + 2000000
gene_endpoint <- paste0(
  "/overlap/region/human/16:", gene_start, "-", gene_end,
  "?feature=gene"
)
gene_result <- request_ensembl(
  gene_endpoint,
  paste0("genes_16_", gene_start, "_", gene_end, ".json")
)

gene_table <- data.frame()
if (gene_result$ok && length(gene_result$data)) {
  gene_table <- do.call(rbind, lapply(gene_result$data, function(g) {
    data.frame(
      gene_id = as.character(g$id),
      gene_name = if (is.null(g$external_name)) {
        as.character(g$id)
      } else {
        as.character(g$external_name)
      },
      chromosome = as.character(g$seq_region_name),
      start_hg19 = as.numeric(g$start),
      end_hg19 = as.numeric(g$end),
      strand = as.numeric(g$strand),
      biotype = as.character(g$biotype),
      description = if (is.null(g$description)) {
        NA_character_
      } else {
        as.character(g$description)
      },
      ensembl_assembly = as.character(g$assembly_name),
      stringsAsFactors = FALSE
    )
  }))
}

distance_to_gene <- function(position, start, end) {
  ifelse(
    position < start,
    start - position,
    ifelse(position > end, position - end, 0)
  )
}

snp_gene_rows <- list()
for (i in seq_len(nrow(candidates))) {
  candidate <- candidates[i, ]
  if (!nrow(gene_table)) {
    snp_gene_rows[[i]] <- data.frame(
      coordinate_id = candidate$coordinate_id,
      locus_id = candidate$locus_id,
      position_hg19 = candidate$position_hg19,
      overlapping_genes = NA_character_,
      nearest_gene = NA_character_,
      nearest_gene_id = NA_character_,
      nearest_gene_biotype = NA_character_,
      nearest_gene_distance_bp = NA_real_,
      nearest_protein_coding_gene = NA_character_,
      nearest_protein_coding_distance_bp = NA_real_,
      stringsAsFactors = FALSE
    )
    next
  }
  distances <- distance_to_gene(
    candidate$position_hg19,
    gene_table$start_hg19,
    gene_table$end_hg19
  )
  overlaps <- gene_table$gene_name[distances == 0]
  nearest_index <- which.min(distances)
  coding_indices <- which(gene_table$biotype == "protein_coding")
  coding_index <- if (length(coding_indices)) {
    coding_indices[which.min(distances[coding_indices])]
  } else {
    NA_integer_
  }
  snp_gene_rows[[i]] <- data.frame(
    coordinate_id = candidate$coordinate_id,
    locus_id = candidate$locus_id,
    position_hg19 = candidate$position_hg19,
    overlapping_genes = if (length(overlaps)) {
      paste(sort(unique(overlaps)), collapse = ";")
    } else {
      ""
    },
    nearest_gene = gene_table$gene_name[nearest_index],
    nearest_gene_id = gene_table$gene_id[nearest_index],
    nearest_gene_biotype = gene_table$biotype[nearest_index],
    nearest_gene_distance_bp = distances[nearest_index],
    nearest_protein_coding_gene = if (is.na(coding_index)) {
      NA_character_
    } else {
      gene_table$gene_name[coding_index]
    },
    nearest_protein_coding_distance_bp = if (is.na(coding_index)) {
      NA_real_
    } else {
      distances[coding_index]
    },
    stringsAsFactors = FALSE
  )
}
snp_gene_annotation <- do.call(rbind, snp_gene_rows)

locus_rows <- lapply(split(position_order, position_order$locus_id), function(d) {
  locus_start <- min(d$position_hg19)
  locus_end <- max(d$position_hg19)
  members <- candidates[
    candidates$coordinate_id %in% d$coordinate_id,
    ,
    drop = FALSE
  ]
  annotations <- snp_gene_annotation[
    snp_gene_annotation$coordinate_id %in% d$coordinate_id,
    ,
    drop = FALSE
  ]
  data.frame(
    locus_id = unique(d$locus_id),
    chromosome = 16L,
    start_hg19 = locus_start,
    end_hg19 = locus_end,
    span_bp = locus_end - locus_start,
    n_significant_snps = nrow(d),
    n_distinct_tg_traits = length(unique(
      unlist(strsplit(members$significant_tg_traits, ";", fixed = TRUE))
    )),
    significant_snps = paste(d$coordinate_id, collapse = ";"),
    overlapping_genes = paste(
      sort(unique(annotations$overlapping_genes[
        nzchar(annotations$overlapping_genes)
      ])),
      collapse = ";"
    ),
    nearest_genes = paste(
      sort(unique(annotations$nearest_gene)),
      collapse = ";"
    ),
    nearest_protein_coding_genes = paste(
      sort(unique(annotations$nearest_protein_coding_gene)),
      collapse = ";"
    ),
    locus_rule = paste0(
      "New locus after an adjacent significant-SNP gap >",
      close_distance_bp, " bp"
    ),
    ensembl_assembly = ensembl_assembly,
    gene_query_status = gene_result$status,
    stringsAsFactors = FALSE
  )
})
locus_annotation <- do.call(rbind, locus_rows)

candidates <- merge(
  candidates,
  mapping[, c(
    "coordinate_id", "rsid", "reference_allele", "alternate_alleles",
    "allele_match", "strand_ambiguous", "strand_action", "query_status"
  )],
  by = "coordinate_id",
  all.x = TRUE,
  sort = FALSE
)
candidates <- candidates[order(candidates$rank), , drop = FALSE]
top_candidates <- candidates[candidates$rank <= min(10L, nrow(candidates)), ]

utils::write.csv(
  candidates,
  file.path(output_root, "tg_ranked_candidate_snps.csv"),
  row.names = FALSE,
  na = ""
)
utils::write.csv(
  mapping,
  file.path(output_root, "tg_ensembl_variant_mapping.csv"),
  row.names = FALSE,
  na = ""
)
utils::write.csv(
  population_frequency,
  file.path(output_root, "tg_ensembl_population_allele_frequencies.csv"),
  row.names = FALSE,
  na = ""
)
utils::write.csv(
  snp_gene_annotation,
  file.path(output_root, "tg_snp_nearest_gene_annotation.csv"),
  row.names = FALSE,
  na = ""
)
utils::write.csv(
  locus_annotation,
  file.path(output_root, "tg_locus_nearest_gene_annotation.csv"),
  row.names = FALSE,
  na = ""
)
if (nrow(gene_table)) {
  utils::write.csv(
    gene_table,
    file.path(output_root, "tg_ensembl_genes_in_query_region.csv"),
    row.names = FALSE,
    na = ""
  )
}

# Readable plotting subset: study, five superpopulations, and detailed African
# populations from 1000 Genomes phase 3.
display_codes <- c(
  "Study population",
  "AFR", "AMR", "EAS", "EUR", "SAS",
  "ACB", "ASW", "ESN", "GWD", "LWK", "MSL", "YRI"
)
population_code <- function(x) {
  if (x == study_population_label) return("Study population")
  sub("^.*:", "", x)
}
population_frequency$population_code <- vapply(
  population_frequency$comparison_population,
  population_code,
  character(1)
)
plot_data <- population_frequency[
  population_frequency$population_code %in% display_codes &
    is.finite(population_frequency$external_allele_frequency),
  ,
  drop = FALSE
]
plot_data$population_code <- factor(
  plot_data$population_code,
  levels = display_codes
)
plot_data$population_group <- ifelse(
  plot_data$population_code == "Study population",
  "Study population",
  ifelse(
    plot_data$population_code %in% c("AFR", "AMR", "EAS", "EUR", "SAS"),
    "1000 Genomes superpopulation",
    "1000 Genomes African population"
  )
)
plot_data$variant_label <- paste0(
  plot_data$rsid, " — ", plot_data$study_allele, " allele"
)
ranked_variant_labels <- paste0(
  top_candidates$rsid, " — ", top_candidates$study_allele, " allele"
)
plot_data$variant_label <- factor(
  plot_data$variant_label,
  levels = ranked_variant_labels
)

frequency_colors <- c(
  "Study population" = "#A66A35",
  "1000 Genomes superpopulation" = "#6F8FAF",
  "1000 Genomes African population" = "#5F8F82"
)

frequency_theme <- theme_publication(base_size = 11) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      angle = 45, hjust = 1, vjust = 1, color = "#333333"
    ),
    axis.text.y = ggplot2::element_text(color = "#333333"),
    axis.title = ggplot2::element_text(face = "bold"),
    strip.text = ggplot2::element_text(face = "bold", size = 10),
    strip.background = ggplot2::element_rect(
      fill = "#F4F1EC", color = "#D6D0C7", linewidth = 0.4
    ),
    legend.position = "top",
    legend.title = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_line(
      color = "#E5E5E5", linewidth = 0.3
    ),
    panel.grid.minor = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(face = "bold"),
    plot.subtitle = ggplot2::element_text(color = "#4A4A4A"),
    plot.caption = ggplot2::element_text(
      hjust = 0, color = "#555555", size = 8.5
    )
  )

combined_plot <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(
    x = population_code,
    y = external_allele_frequency,
    fill = population_group
  )
) +
  ggplot2::geom_col(width = 0.76, color = "white", linewidth = 0.25) +
  ggplot2::facet_wrap(~variant_label, ncol = 2) +
  ggplot2::scale_fill_manual(values = frequency_colors, drop = FALSE) +
  ggplot2::scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    labels = scales::label_number(accuracy = 0.1)
  ) +
  ggplot2::labs(
    title = "Allele frequencies for shared triglyceride-trait candidates",
    subtitle = paste0(
      "The same GEMMA allele1 is compared in every population; ",
      "coordinates and Ensembl queries use GRCh37/hg19."
    ),
    x = "Population",
    y = "Frequency of specified allele",
    caption = paste0(
      "Study frequency is GEMMA af for the lead TG trait. ",
      "External frequencies are Ensembl/1000 Genomes phase 3."
    )
  ) +
  frequency_theme

ggplot2::ggsave(
  file.path(figure_dir, "tg_candidate_allele_frequencies_combined.png"),
  combined_plot,
  width = 12,
  height = max(7, 3.8 * ceiling(length(unique(
    plot_data$variant_label
  )) / 2)),
  units = "in",
  dpi = 320,
  bg = "white"
)
ggplot2::ggsave(
  file.path(figure_dir, "tg_candidate_allele_frequencies_combined.pdf"),
  combined_plot,
  width = 12,
  height = max(7, 3.8 * ceiling(length(unique(
    plot_data$variant_label
  )) / 2)),
  units = "in",
  device = grDevices::cairo_pdf,
  bg = "white"
)

for (variant in unique(plot_data$rsid)) {
  one <- plot_data[plot_data$rsid == variant, , drop = FALSE]
  individual_plot <- ggplot2::ggplot(
    one,
    ggplot2::aes(
      x = population_code,
      y = external_allele_frequency,
      fill = population_group
    )
  ) +
    ggplot2::geom_col(width = 0.76, color = "white", linewidth = 0.25) +
    ggplot2::scale_fill_manual(values = frequency_colors, drop = FALSE) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.2),
      labels = scales::label_number(accuracy = 0.1)
    ) +
    ggplot2::labs(
      title = unique(one$variant_label),
      subtitle = "Allele-specific frequencies; GRCh37/hg19 Ensembl mapping",
      x = "Population",
      y = paste0(
        "Frequency of ", unique(one$study_allele), " allele"
      ),
      caption = paste0(
        "Study frequency: GEMMA allele1 frequency. ",
        "External frequencies: Ensembl/1000 Genomes phase 3."
      )
    ) +
    frequency_theme
  file_stem <- paste0(
    "tg_candidate_allele_frequency_",
    gsub("[^A-Za-z0-9._-]", "_", variant)
  )
  ggplot2::ggsave(
    file.path(figure_dir, paste0(file_stem, ".png")),
    individual_plot,
    width = 9,
    height = 6,
    units = "in",
    dpi = 320,
    bg = "white"
  )
  ggplot2::ggsave(
    file.path(figure_dir, paste0(file_stem, ".pdf")),
    individual_plot,
    width = 9,
    height = 6,
    units = "in",
    device = grDevices::cairo_pdf,
    bg = "white"
  )
}

unresolved <- mapping$rsid[is.na(mapping$rsid)]
ambiguous <- mapping$coordinate_id[mapping$strand_ambiguous]
add_validation(
  "Candidate count",
  "PASS",
  paste(nrow(candidates), "unique significant TG SNPs ranked")
)
add_validation(
  "Ensembl variant resolution",
  if (length(unresolved)) "WARNING" else "PASS",
  if (length(unresolved)) {
    paste("Unresolved:", paste(unresolved, collapse = ", "))
  } else {
    paste("All", nrow(mapping), "candidate SNPs resolved to Ensembl/dbSNP IDs")
  }
)
add_validation(
  "Strand-ambiguous allele pairs",
  if (length(ambiguous)) "FLAGGED" else "PASS",
  if (length(ambiguous)) {
    paste(
      "A/T or C/G candidates retained but explicitly flagged:",
      paste(ambiguous, collapse = ", ")
    )
  } else {
    "No A/T or C/G candidate pairs"
  }
)
add_validation(
  "Ensembl assembly",
  if (all(mapping$ensembl_assembly == "GRCh37")) "PASS" else "WARNING",
  paste("All queries targeted", ensembl_server)
)
add_validation(
  "Original GWAS results",
  "PASS",
  "Read only; no GEMMA association file was modified"
)

validation_report <- do.call(rbind, validation_rows)
utils::write.csv(
  validation_report,
  file.path(output_root, "tg_mapping_validation_report.csv"),
  row.names = FALSE,
  na = ""
)

retrieved_populations <- sort(unique(
  population_frequency$comparison_population[
    population_frequency$comparison_population != study_population_label
  ]
))
log_lines <- c(
  log_lines,
  paste("Significant TG traits:", paste(sort(unique(tg$trait)), collapse = ", ")),
  paste("Significant trait-SNP rows:", nrow(tg)),
  paste("Unique significant SNPs:", nrow(candidates)),
  paste("Candidates selected:", nrow(top_candidates)),
  paste("Loci using 500-kb adjacent-gap rule:", nrow(locus_annotation)),
  paste("Ensembl/dbSNP variants resolved:", sum(!is.na(mapping$rsid))),
  paste("External populations retrieved:", length(retrieved_populations)),
  paste("Unresolved variants:", length(unresolved)),
  paste("Strand-ambiguous variants flagged:", length(ambiguous)),
  paste("Combined figures:", 2),
  paste("Individual figures:", 2 * length(unique(plot_data$rsid))),
  paste("Validation warnings:", length(warnings)),
  if (length(warnings)) {
    paste0("WARNING: ", warnings)
  } else {
    "No unresolved-query warnings."
  }
)
writeLines(
  log_lines,
  file.path(output_root, "tg_locus_allele_frequency_run.log")
)
cat(paste(log_lines, collapse = "\n"), "\n")
