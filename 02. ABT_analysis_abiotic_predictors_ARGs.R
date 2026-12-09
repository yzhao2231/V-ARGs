##ABT driver-ranking analysis

# ===== 0. Package loading / installation =====
packages <- c("vegan", "reshape2", "gbm", "dismo", "dplyr", "stringr")
for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p)
  }
}

library(vegan)
library(reshape2)
library(gbm)
library(dismo)
library(dplyr)
library(stringr)
library(gbm)

set.seed(123)

# ===== 1. User settings =====
input_env <- "01 soil_geochemistry.csv"
input_rel <- "01 ARG_MGE_relative_abundance.csv"

outdir <- "ABT_ARG_relative_signed_outputs"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

compartments_to_run <- c("Bulk soil", "Rhizosphere")

# Environmental predictors shown
predictor_order <- c(
  "V", "Mg", "As", "Cu", "Ba", "Al", "Ni", "Cd",
  "pH", "AP", "OM", "TN", "Lng", "Lat"
)

# ===== 2. Read data =====
env_raw <- read.csv(input_env, check.names = FALSE, stringsAsFactors = FALSE)
arg_rel <- read.csv(input_rel, check.names = FALSE, stringsAsFactors = FALSE)

# ===== 3. Prepare environmental table with figure-style short variable names =====
prepare_env_vars <- function(env) {
  required <- c(
    "sample_id", "compartment", "vanadium_mg_kg", "magnesium_mg_kg",
    "arsenic_mg_kg", "copper_mg_kg", "barium_mg_kg", "aluminum_mg_kg",
    "nickel_mg_kg", "cadmium_ug_kg", "ph", "available_phosphorus_mg_kg",
    "organic_matter_g_kg", "total_nitrogen_mg_kg",
    "longitude_decimal_degrees", "latitude_decimal_degrees"
  )
  missing <- setdiff(required, names(env))
  if (length(missing) > 0) {
    stop("Missing columns in soil_geochemistry.csv: ", paste(missing, collapse = ", "))
  }

  env2 <- env %>%
    transmute(
      sample_id = sample_id,
      compartment = compartment,
      V = vanadium_mg_kg,
      Mg = magnesium_mg_kg,
      As = arsenic_mg_kg,
      Cu = copper_mg_kg,
      Ba = barium_mg_kg,
      Al = aluminum_mg_kg,
      Ni = nickel_mg_kg,
      Cd = cadmium_ug_kg,
      pH = ph,
      AP = available_phosphorus_mg_kg,
      OM = organic_matter_g_kg,
      TN = total_nitrogen_mg_kg,
      Lng = longitude_decimal_degrees,
      Lat = latitude_decimal_degrees
    )

  rownames(env2) <- env2$sample_id
  env2[, predictor_order] <- lapply(env2[, predictor_order], as.numeric)
  return(env2)
}

env <- prepare_env_vars(env_raw)
write.csv(env, file.path(outdir, "environment_predictors_raw_values.csv"), row.names = FALSE)

# ===== 4. Prepare ARG relative-abundance matrix =====
prepare_arg_matrix <- function(dat, env) {
  type_col <- intersect(c("type", "Gene_type", "gene_type", "Type"), names(dat))[1]
  feature_col <- intersect(c("assay", "Assay", "gene_name", "Gene_name", "Gene_Name"), names(dat))[1]

  if (is.na(type_col)) stop("Cannot find ARG type column in ARG_MGE_relative_abundance.csv")
  if (is.na(feature_col)) stop("Cannot find ARG feature/name column in ARG_MGE_relative_abundance.csv")

  x <- dat[as.character(dat[[type_col]]) == "ARG", , drop = FALSE]
  sample_cols <- intersect(env$sample_id, names(x))

  if (length(sample_cols) == 0) {
    stop("No sample columns matched between ARG_MGE_relative_abundance.csv and soil_geochemistry.csv")
  }

  mat <- x[, sample_cols, drop = FALSE]
  mat[] <- lapply(mat, function(v) as.numeric(as.character(v)))
  rownames(mat) <- make.unique(as.character(x[[feature_col]]))

  # samples as rows, ARGs as columns
  otu <- as.data.frame(t(mat))
  otu[is.na(otu)] <- 0

  feature_list <- data.frame(
    feature_name = rownames(mat),
    original_type = x[[type_col]],
    stringsAsFactors = FALSE
  )
  write.csv(feature_list, file.path(outdir, "ARG_feature_list.csv"), row.names = FALSE)

  cat("ARG number:", ncol(otu), "\n")
  cat("Sample number in ARG matrix:", nrow(otu), "\n")

  return(otu)
}

otu_rel <- prepare_arg_matrix(arg_rel, env)

# ===== 5. Build ABT input: Bray-Curtis ARG distances + signed environmental differences =====
build_abt_data <- function(otu, env, compartment_name) {
  common <- intersect(rownames(otu), rownames(env))
  otu <- otu[common, , drop = FALSE]
  env_sub <- env[common, , drop = FALSE]

  env_sub <- env_sub[env_sub$compartment == compartment_name, , drop = FALSE]
  otu <- otu[rownames(env_sub), , drop = FALSE]
  env_vars <- env_sub[, predictor_order, drop = FALSE]

  ok <- complete.cases(env_vars) & rowSums(otu, na.rm = TRUE) > 0
  env_vars <- env_vars[ok, , drop = FALSE]
  otu <- otu[ok, , drop = FALSE]

  if (nrow(otu) < 5) stop("Too few samples after filtering for ", compartment_name)

  # Bray-Curtis dissimilarity of ARG relative abundance profiles.
  bray <- vegan::vegdist(otu, method = "bray")
  bray_mat <- as.matrix(bray)
  bray_long <- reshape2::melt(bray_mat)

  # Signed pairwise differences, matching the original student script:
  # env[M] - env[N], not abs(env[M] - env[N]).
  z <- c()
  for (O in seq_len(ncol(env_vars))) {
    x <- c()
    for (M in seq_len(nrow(env_vars))) {
      for (N in seq_len(nrow(env_vars))) {
        y <- env_vars[, O][M] - env_vars[, O][N]
        x <- c(x, y)
      }
    }
    z <- cbind(z, x)
  }
  colnames(z) <- colnames(env_vars)

  abt_data <- cbind(as.data.frame(z), resistome_bray = bray_long$value)
  abt_data <- as.data.frame(abt_data)

  meta <- data.frame(
    sample_n = nrow(otu),
    ARG_n = ncol(otu),
    pairwise_n = nrow(abt_data),
    compartment = compartment_name,
    matrix = "relative_ARG_raw",
    difference_type = "signed_difference",
    stringsAsFactors = FALSE
  )

  return(list(data = abt_data, meta = meta, otu = otu, env = env_vars))
}

# ===== 6. Run boosted regression tree / ABT =====
run_abt <- function(otu, env, compartment_name,
                    tree_complexity = 5,
                    learning_rate = 0.01,
                    bag_fraction = 0.5) {

  run_label <- paste("relative_raw", gsub(" ", "_", compartment_name), "signed", sep = "_")
  cat("\n============================================================\n")
  cat("Running:", run_label, "\n")

  bd <- build_abt_data(otu, env, compartment_name)
  abt_data <- bd$data

  cat("Samples:", bd$meta$sample_n,
      " | ARGs:", bd$meta$ARG_n,
      " | Pairwise rows:", bd$meta$pairwise_n, "\n")

  write.csv(abt_data, file.path(outdir, paste0("ABT_model_input_", run_label, ".csv")), row.names = FALSE)

  set.seed(123)
  fit <- dismo::gbm.step(
    data = abt_data,
    gbm.x = seq_len(length(predictor_order)),
    gbm.y = length(predictor_order) + 1,
    family = "laplace",
    tree.complexity = tree_complexity,
    learning.rate = learning_rate,
    bag.fraction = bag_fraction
  )

  s <- summary(fit, plotit = FALSE)
  s <- as.data.frame(s)
  names(s)[1:2] <- c("predictor", "relative_influence")
  s$matrix <- "relative_ARG_raw"
  s$compartment <- compartment_name
  s$difference_type <- "signed_difference"
  s$sample_n <- bd$meta$sample_n
  s$ARG_n <- bd$meta$ARG_n
  s$pairwise_n <- bd$meta$pairwise_n
  s$tree_complexity <- tree_complexity
  s$learning_rate <- learning_rate
  s$bag_fraction <- bag_fraction

  write.csv(s, file.path(outdir, paste0("ABT_summary_", run_label, ".csv")), row.names = FALSE)

  pdf(file.path(outdir, paste0("ABT_barplot_", run_label, ".pdf")), width = 6, height = 4)
  barplot(
    s$relative_influence,
    names.arg = s$predictor,
    las = 2,
    ylab = "Relative influence (%)",
    main = paste("ABT", compartment_name, "relative ARGs")
  )
  dev.off()

  return(s)
}

# ===== 7. Run final two models: Bulk soil and Rhizosphere =====
results <- list()
results[["Bulk_soil"]] <- run_abt(otu_rel, env, "Bulk soil")
results[["Rhizosphere"]] <- run_abt(otu_rel, env, "Rhizosphere")

combined <- dplyr::bind_rows(results)
write.csv(combined, file.path(outdir, "ABT_relative_signed_results_long.csv"), row.names = FALSE)

# Simple wide table without additional dependencies.
wide <- reshape(
  combined[, c("predictor", "compartment", "relative_influence")],
  idvar = "predictor",
  timevar = "compartment",
  direction = "wide"
)
write.csv(wide, file.path(outdir, "ABT_relative_signed_results_wide.csv"), row.names = FALSE)

cat("\n============================================================\n")
cat("Done. Output folder:", normalizePath(outdir), "\n")
cat("Main files:\n")
cat("  - ABT_relative_signed_results_long.csv\n")
cat("  - ABT_relative_signed_results_wide.csv\n")
cat("  - ABT_summary_relative_raw_Bulk_soil_signed.csv\n")
cat("  - ABT_summary_relative_raw_Rhizosphere_signed.csv\n")
cat("============================================================\n")
