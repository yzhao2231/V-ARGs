# V-ARG path analysis
#
# Required R packages:
# install.packages(c("readxl", "vegan", "boot"))
#
# Working directory:
#   Set the working directory to the folder that contains the subfolder "input".
#   The script writes CSV outputs to "results".

suppressPackageStartupMessages({
  library(readxl)
  library(vegan)
  library(boot)
})

input_dir <- "input"
output_dir <- "results"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# Helper functions
# -----------------------------
z <- function(x) as.numeric(scale(x))

read_numeric_matrix <- function(df, feature_col, sample_cols) {
  features <- unique(df[[feature_col]])
  out <- matrix(0, nrow = length(sample_cols), ncol = length(features))
  rownames(out) <- sample_cols
  colnames(out) <- features
  for (i in seq_along(features)) {
    sub <- df[df[[feature_col]] == features[i], sample_cols, drop = FALSE]
    sub[] <- lapply(sub, as.numeric)
    out[, i] <- colSums(as.matrix(sub), na.rm = TRUE)
  }
  out
}

pcoa_bray_hellinger <- function(mat) {
  rel <- decostand(mat, method = "total", MARGIN = 1)
  hel <- sqrt(rel)
  d <- vegdist(hel, method = "bray")
  pc <- cmdscale(d, eig = TRUE, k = nrow(hel) - 1)
  eig <- pc$eig[pc$eig > 1e-12]
  scores <- pc$points[, seq_along(eig), drop = FALSE]
  explained <- eig / sum(eig) * 100
  list(scores = scores, eig = eig, explained = explained)
}

fit_path_model <- function(dat, predictor_col = "log10V") {
  d <- dat[is.finite(dat[[predictor_col]]), , drop = FALSE]

  d$MGE_z <- z(d$MGE_PCoA1)
  d$HighRisk_z <- z(d$HighRisk70_PCoA1)
  d$V_z <- z(d[[predictor_col]])
  d$pH_z <- z(d$pH)
  d$AP_z <- z(d$AP_mg_kg)
  d$CoMetal_z <- z(d$CoMetal_PC1)

  mod_a <- lm(MGE_z ~ V_z + pH_z + AP_z + CoMetal_z, data = d)
  mod_b <- lm(HighRisk_z ~ MGE_z + V_z + pH_z + AP_z + CoMetal_z, data = d)

  list(data = d, mod_a = mod_a, mod_b = mod_b)
}

boot_indirect <- function(dat, indices) {
  d <- dat[indices, , drop = FALSE]
  fit <- fit_path_model(d, predictor_col = "log10V")
  coef(fit$mod_a)["V_z"] * coef(fit$mod_b)["MGE_z"]
}

coef_table <- function(model, compartment, model_name) {
  co <- summary(model)$coefficients
  data.frame(
    compartment = compartment,
    model = model_name,
    term = rownames(co),
    estimate = co[, "Estimate"],
    std_error = co[, "Std. Error"],
    t_value = co[, "t value"],
    p_value = co[, "Pr(>|t|)"],
    n = nobs(model),
    df_residual = df.residual(model),
    r_squared = summary(model)$r.squared,
    adjusted_r_squared = summary(model)$adj.r.squared,
    row.names = NULL
  )
}

# -----------------------------
# Load raw data
# -----------------------------
arg_mge_abs <- read.csv(file.path(input_dir, "01 ARG_MGE_absolute_abundance.csv"),
                        check.names = FALSE)
highrisk <- as.data.frame(read_excel(file.path(input_dir, "01 High-risk resistome absolute abundance Q1-Q2.xlsx")))
geo <- read.csv(file.path(input_dir, "01 soil_geochemistry.csv"),
                check.names = FALSE)

sample_cols <- colnames(arg_mge_abs)[6:ncol(arg_mge_abs)]
soil_samples <- intersect(sample_cols, geo$sample_id)
geo_soil <- geo[match(soil_samples, geo$sample_id), , drop = FALSE]

# -----------------------------
# Build MGE and high-risk ARG matrices
# -----------------------------
mge_df <- arg_mge_abs[arg_mge_abs$type == "MGE", , drop = FALSE]
mge_mat <- read_numeric_matrix(mge_df, feature_col = "gene_name", sample_cols = soil_samples)
highrisk_mat <- read_numeric_matrix(highrisk, feature_col = "Gene name", sample_cols = soil_samples)

# -----------------------------
# PCoA summaries
# -----------------------------
mge_pcoa <- pcoa_bray_hellinger(mge_mat)
hr_pcoa <- pcoa_bray_hellinger(highrisk_mat)

# Orient axes so that path coefficients are reproducible and interpretable.
V_raw <- geo_soil$vanadium_mg_kg
log10V <- ifelse(V_raw > 0, log10(V_raw), NA_real_)

MGE_PCoA1 <- mge_pcoa$scores[, 1]
if (cor(MGE_PCoA1, log10V, use = "complete.obs") < 0) MGE_PCoA1 <- -MGE_PCoA1

HighRisk70_PCoA1 <- hr_pcoa$scores[, 1]
if (cor(HighRisk70_PCoA1, MGE_PCoA1, use = "complete.obs") < 0) {
  HighRisk70_PCoA1 <- -HighRisk70_PCoA1
}

# -----------------------------
# Co-metal PC1
# -----------------------------
metal_cols <- c("magnesium_mg_kg", "arsenic_mg_kg", "copper_mg_kg", "barium_mg_kg",
                "aluminum_mg_kg", "nickel_mg_kg", "cadmium_ug_kg")
metal_mat <- as.matrix(geo_soil[, metal_cols])
CoMetal_pca <- prcomp(log10(metal_mat + 1), center = TRUE, scale. = TRUE)
CoMetal_PC1 <- CoMetal_pca$x[, 1]
if (cor(CoMetal_PC1, log10V, use = "complete.obs") < 0) CoMetal_PC1 <- -CoMetal_PC1

# -----------------------------
# Analysis table
# -----------------------------
scores <- data.frame(
  sample_id = soil_samples,
  compartment = geo_soil$compartment,
  region = geo_soil$region,
  V_mg_kg = V_raw,
  log10V = log10V,
  log10V_model_included = is.finite(log10V),
  V_status = ifelse(V_raw > 130, "VP", "CK"),
  pH = geo_soil$ph,
  AP_mg_kg = geo_soil$available_phosphorus_mg_kg,
  CoMetal_PC1 = CoMetal_PC1,
  MGE_PCoA1 = MGE_PCoA1,
  HighRisk70_PCoA1 = HighRisk70_PCoA1
)

# -----------------------------
# Fit models
# -----------------------------
model_summary <- list()
full_coeffs <- list()
boot_all <- list()
standardized_all <- list()

for (comp in c("Bulk soil", "Rhizosphere")) {
  dat <- scores[scores$compartment == comp, , drop = FALSE]
  fit <- fit_path_model(dat, predictor_col = "log10V")

  a <- summary(fit$mod_a)$coefficients["V_z", ]
  b <- summary(fit$mod_b)$coefficients["MGE_z", ]
  cprime <- summary(fit$mod_b)$coefficients["V_z", ]
  indirect <- coef(fit$mod_a)["V_z"] * coef(fit$mod_b)["MGE_z"]

  set.seed(20260928)
  boot_obj <- boot(fit$data, statistic = boot_indirect, R = 10000)
  ci <- quantile(boot_obj$t[, 1], probs = c(0.025, 0.975), na.rm = TRUE)

  model_summary[[comp]] <- data.frame(
    compartment = comp,
    model = c("a path", "b path", "c' direct path", "indirect effect"),
    path = c("log10(V) -> MGE composition",
             "MGE composition -> high-risk ARG composition",
             "Direct log10(V) -> high-risk ARG composition",
             "log10(V) -> MGE composition -> high-risk ARG composition"),
    coefficient_beta = c(a["Estimate"], b["Estimate"], cprime["Estimate"], indirect),
    p_value = c(a["Pr(>|t|)"], b["Pr(>|t|)"], cprime["Pr(>|t|)"], NA),
    n = nrow(fit$data),
    r_squared = c(summary(fit$mod_a)$r.squared,
                  summary(fit$mod_b)$r.squared,
                  summary(fit$mod_b)$r.squared,
                  NA),
    adjusted_r_squared = c(summary(fit$mod_a)$adj.r.squared,
                           summary(fit$mod_b)$adj.r.squared,
                           summary(fit$mod_b)$adj.r.squared,
                           NA),
    ci_lower_95 = c(NA, NA, NA, ci[1]),
    ci_upper_95 = c(NA, NA, NA, ci[2])
  )

  full_coeffs[[paste0(comp, "_a")]] <- coef_table(
    fit$mod_a, comp, "MGE_z ~ log10V_z + pH_z + AP_z + CoMetal_PC1_z"
  )
  full_coeffs[[paste0(comp, "_b")]] <- coef_table(
    fit$mod_b, comp, "HighRisk_z ~ MGE_z + log10V_z + pH_z + AP_z + CoMetal_PC1_z"
  )

  boot_all[[comp]] <- data.frame(
    compartment = comp,
    bootstrap_iteration = seq_len(nrow(boot_obj$t)),
    indirect_effect_ab = boot_obj$t[, 1]
  )

  standardized_all[[comp]] <- fit$data[, c("sample_id", "compartment", "region",
                                           "MGE_z", "HighRisk_z", "V_z",
                                           "pH_z", "AP_z", "CoMetal_z")]
  names(standardized_all[[comp]]) <- c("sample_id", "compartment", "region",
                                       "MGE_z", "HighRisk_z", "log10V_z",
                                       "pH_z", "AP_z", "CoMetal_PC1_z")
}

variance <- data.frame(
  metric = c("MGE_PCoA1_explained_pct",
             "HighRisk70_PCoA1_explained_pct",
             "CoMetal_PC1_explained_pct"),
  value = c(mge_pcoa$explained[1],
            hr_pcoa$explained[1],
            summary(CoMetal_pca)$importance[2, 1] * 100),
  basis = c("48 MGE assays; relative abundance -> Hellinger -> Bray-Curtis PCoA",
            "70 Q1-Q2 ARG assays; relative abundance -> Hellinger -> Bray-Curtis PCoA",
            "PCA of standardized log10(co-metal + 1) concentrations")
)

CoMetal_loadings <- data.frame(
  variable = metal_cols,
  loading_on_CoMetal_PC1 = CoMetal_pca$rotation[, 1],
  log10_plus_one_mean = colMeans(log10(metal_mat + 1)),
  log10_plus_one_sd = apply(log10(metal_mat + 1), 2, sd),
  row.names = NULL
)
if (cor(CoMetal_pca$x[, 1], CoMetal_PC1) < 0) {
  CoMetal_loadings$loading_on_CoMetal_PC1 <- -CoMetal_loadings$loading_on_CoMetal_PC1
}

highrisk_features <- highrisk[, c("Rank", "Gene name", "Drug.Class",
                                  "Resistance.Mechanism", "Assay")]
mge_features <- unique(mge_df[, c("gene_name", "type", "drug_class",
                                  "resistance_mechanism", "assay")])

# -----------------------------
# Write outputs
# -----------------------------
write.csv(scores, file.path(output_dir, "sample_scores_log10V.csv"), row.names = FALSE)
write.csv(do.call(rbind, model_summary), file.path(output_dir, "model_summary_log10V.csv"), row.names = FALSE)
write.csv(do.call(rbind, full_coeffs), file.path(output_dir, "full_model_coefficients.csv"), row.names = FALSE)
write.csv(do.call(rbind, boot_all), file.path(output_dir, "bootstrap_indirect.csv"), row.names = FALSE)
write.csv(do.call(rbind, standardized_all), file.path(output_dir, "standardized_model_data.csv"), row.names = FALSE)
write.csv(variance, file.path(output_dir, "PCoA_PCA_variance.csv"), row.names = FALSE)
write.csv(CoMetal_loadings, file.path(output_dir, "CoMetal_PC1_loadings.csv"), row.names = FALSE)
write.csv(highrisk_features, file.path(output_dir, "highrisk70_feature_list.csv"), row.names = FALSE)
write.csv(mge_features, file.path(output_dir, "MGE_feature_list.csv"), row.names = FALSE)

message("Finished. Key outputs written to: ", normalizePath(output_dir))
message("Main model summary:")
print(do.call(rbind, model_summary))
