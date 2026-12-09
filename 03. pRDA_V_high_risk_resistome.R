# pRDA analysis: main model plus region sensitivity
# Response: Q1-Q2 high-risk ARG composition
# Main model: Y_hellinger ~ log10(V) + Condition(pH + AP + CoMetal_PC1)

suppressPackageStartupMessages({
  library(readr)
  library(readxl)
  library(dplyr)
  library(tibble)
  library(vegan)
})

input_dir <- "input"
source_dir <- "Source Data"
dir.create(source_dir, showWarnings = FALSE, recursive = TRUE)

highrisk <- read_excel(file.path(input_dir, "01 High-risk resistome absolute abundance Q1-Q2.xlsx"))
geo <- read_csv(file.path(input_dir, "01 soil_geochemistry.csv"), show_col_types = FALSE)

metal7 <- c("magnesium_mg_kg", "arsenic_mg_kg", "copper_mg_kg", "barium_mg_kg",
            "aluminum_mg_kg", "nickel_mg_kg", "cadmium_ug_kg")

soil_samples <- intersect(colnames(highrisk)[6:ncol(highrisk)], geo$sample_id)
geo_soil <- geo %>% filter(sample_id %in% soil_samples) %>% arrange(match(sample_id, soil_samples))
soil_samples <- geo_soil$sample_id

make_matrix <- function(df, feature_col, sample_cols) {
  out <- df %>%
    select(all_of(feature_col), all_of(sample_cols)) %>%
    group_by(.data[[feature_col]]) %>%
    summarise(across(all_of(sample_cols), ~sum(as.numeric(.x), na.rm = TRUE)), .groups = "drop")
  mat <- as.data.frame(t(out[, sample_cols, drop = FALSE]))
  colnames(mat) <- out[[feature_col]]
  rownames(mat) <- sample_cols
  mat
}

prepare_response <- function(mat) {
  Y_rel <- decostand(mat, method = "total")
  Y_hel <- decostand(Y_rel, method = "hellinger")
  Y_hel <- Y_hel[, apply(Y_hel, 2, var) > 0, drop = FALSE]
  Y_hel
}

prepare_covariates <- function(dat) {
  metal_scaled <- scale(log10(as.matrix(dat[, metal7]) + 1))
  dat$CoMetal_PC1 <- prcomp(metal_scaled, center = FALSE, scale. = FALSE)$x[, 1]
  dat %>% mutate(
    log10_V = log10(vanadium_mg_kg),
    log10_V_z = as.numeric(scale(log10_V)),
    pH_z = as.numeric(scale(ph)),
    AP_z = as.numeric(scale(available_phosphorus_mg_kg)),
    CoMetal_PC1_z = as.numeric(scale(CoMetal_PC1)),
    region = factor(region)
  )
}

hr_mat <- make_matrix(highrisk, "Gene name", soil_samples)

run_prda <- function(compartment_name, include_region = FALSE, nperm = 9999) {
  dat <- geo_soil %>%
    filter(compartment == compartment_name, vanadium_mg_kg > 0) %>%
    prepare_covariates()
  Y <- hr_mat[dat$sample_id, , drop = FALSE] %>% prepare_response()
  if (include_region) {
    mod <- rda(Y ~ log10_V_z + Condition(pH_z + AP_z + CoMetal_PC1_z + region), data = dat)
    model_label <- "region_sensitivity"
  } else {
    mod <- rda(Y ~ log10_V_z + Condition(pH_z + AP_z + CoMetal_PC1_z), data = dat)
    model_label <- "main_no_region"
  }
  perm <- anova.cca(mod, permutations = nperm, model = "reduced")
  r2 <- RsquareAdj(mod)

  # Inertia attributable to V and residual inertia after conditioning.
  inertia_V <- mod$CCA$tot.chi
  inertia_residual <- mod$CA$tot.chi
  R2_partial_pct <- 100 * inertia_V / (inertia_V + inertia_residual)

  # Cross-check partial R-squared using the permutation ANOVA table.
  df_V <- perm$Df[1]
  df_residual <- perm$Df[nrow(perm)]
  F_V <- perm$F[1]
  R2_partial_from_F_pct <- 100 * F_V * df_V / (F_V * df_V + df_residual)
  stopifnot(isTRUE(all.equal(R2_partial_pct, R2_partial_from_F_pct,
                            tolerance = 1e-8)))
  scores_sites <- scores(mod, display = "sites", choices = 1:2)
  scores_df <- as.data.frame(scores_sites) %>%
    rownames_to_column("sample_id") %>%
    left_join(dat %>% select(sample_id, region, compartment, vanadium_mg_kg, log10_V, ph, available_phosphorus_mg_kg, CoMetal_PC1), by = "sample_id")
  list(
    summary = tibble(
      model = model_label,
      compartment = compartment_name,
      n = nrow(dat),
      features = ncol(Y),
      response = "sample-wise relative abundance + Hellinger",
      predictor = "standardized log10(V)",
      covariates = ifelse(include_region, "pH + AP + CoMetal_PC1 + region", "pH + AP + CoMetal_PC1"),
      R2_total_pct = 100 * r2$r.squared,
      R2_adjusted_pct = 100 * r2$adj.r.squared,
      R2_partial_pct = R2_partial_pct,
      inertia_V = inertia_V,
      inertia_residual = inertia_residual,
      df_V = df_V,
      df_residual = df_residual,
      permutations = nperm,
      F = F_V,
      P = perm$`Pr(>F)`[1]
    ),
    scores = scores_df,
    Y = as.data.frame(Y) %>% rownames_to_column("sample_id")
  )
}

models <- list(
  bulk_main = run_prda("Bulk soil", include_region = FALSE),
  rhizo_main = run_prda("Rhizosphere", include_region = FALSE),
  bulk_region = run_prda("Bulk soil", include_region = TRUE),
  rhizo_region = run_prda("Rhizosphere", include_region = TRUE)
)

summary_df <- bind_rows(lapply(models, `[[`, "summary"))
write_csv(summary_df, file.path(source_dir, "pRDA_model_summary_from_R.csv"))
# Figure 3e uses the unadjusted conditional (partial) R-squared, in percent.
fig3e_df <- summary_df %>%
  filter(model == "main_no_region") %>%
  select(compartment, n, R2_partial_pct, df_V, df_residual, F, P, permutations)
write_csv(fig3e_df, file.path(source_dir, "Fig3e_partial_R2_plot_data.csv"))
write_csv(bind_rows(models$bulk_main$scores, models$rhizo_main$scores), file.path(source_dir, "main_model_pRDA_site_scores.csv"))
write_csv(models$bulk_main$Y, file.path(source_dir, "bulk_hellinger_matrix_used.csv"))
write_csv(models$rhizo_main$Y, file.path(source_dir, "rhizosphere_hellinger_matrix_used.csv"))
