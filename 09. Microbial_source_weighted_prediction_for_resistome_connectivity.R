# ============================================================
# Microbial source contribution predicts predicted-observed resistome similarity
# ============================================================
# Main fractions:
#   Total ARGs
#   Q1-Q2 ARGs 
#   Total MGEs
#
# Prediction:
#   For each plant sink, identified FEAST soil-source weights are
#   renormalized after excluding Unknown:
#       Rhat_plant = sum_s (w_s / sum(w_s)) * R_s
#
# Prediction performance:
#       Similarity = 1 - Bray-Curtis(Rhat_plant, R_observed)
#
# Formal model:
#       Similarity_z ~ SoilDerivedContribution_z + System + Habitat
#
# Significance:
#       Freedman-Lane residual permutation, 99,999 permutations;
#       residuals permuted within System.
# ============================================================

required_pkgs <- c("readxl", "ggplot2", "svglite")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Install missing packages: ", paste(missing_pkgs, collapse = ", "))
}

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(svglite)
})

get_script_dir <- function() {
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(e) "")
    if (nzchar(p)) return(dirname(normalizePath(p, winslash = "/", mustWork = TRUE)))
  }
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) > 0) {
    p <- sub("^--file=", "", hit[1])
    return(dirname(normalizePath(p, winslash = "/", mustWork = TRUE)))
  }
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

BASE_DIR <- get_script_dir()
OUT_DIR <- file.path(BASE_DIR, "output_Fig")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

find_one <- function(filename_options) {
  for (filename in filename_options) {
    hits <- list.files(
      BASE_DIR,
      pattern = paste0("^", gsub("\\.", "\\\\.", filename), "$"),
      recursive = TRUE,
      full.names = TRUE,
      ignore.case = TRUE
    )
    if (length(hits) > 0) return(hits[1])
  }
  stop("Cannot find any of: ", paste(filename_options, collapse = "; "))
}

ARG_FILE <- find_one(c("01 ARG_MGE_relative_abundance.csv", "ARG_MGE_relative_abundance.csv"))
FEAST_FILE <- find_one(c("01 FEAST_v2_full_14source_contributions.csv", "FEAST_v2_full_14source_contributions.csv"))
HIGH_RISK_FILE <- find_one(c("01 High-risk resistome absolute abundance Q1-Q2.xlsx", "High-risk resistome absolute abundance Q1-Q2.xlsx"))

# ------------------------------------------------------------
# Matched system metadata
# ------------------------------------------------------------
system_map <- data.frame(
  System = 1:7,
  Region = c("Chengde", "Chengde", "Huaihua", "Huaihua", "Huaihua", "Panzhihua", "Panzhihua"),
  Rhizosphere = c("A1-5", "A1-12", "B1-13", "B1-9", "B1-7", "C1-11", "C1-16"),
  Bulk = c("A2-11", "A2-10", "B2-8", "B2-1", "B2-11", "C2-17", "C2-13"),
  stringsAsFactors = FALSE
)

source_cols <- character(0)
soil_samples <- character(0)
for (i in seq_len(nrow(system_map))) {
  rh <- system_map$Rhizosphere[i]
  bu <- system_map$Bulk[i]
  source_cols <- c(
    source_cols,
    paste0("S", i, "_Rhizosphere_", rh, "_S", i, "_Rhizosphere_", rh),
    paste0("S", i, "_Bulk_", bu, "_S", i, "_Bulk_", bu)
  )
  soil_samples <- c(soil_samples, rh, bu)
}

# ------------------------------------------------------------
# Read input data
# ------------------------------------------------------------
arg <- read.csv(ARG_FILE, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
feast <- read.csv(FEAST_FILE, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
high_risk <- as.data.frame(readxl::read_excel(HIGH_RISK_FILE))

if (!all(source_cols %in% names(feast))) stop("One or more expected FEAST source columns are missing.")
if (!all(soil_samples %in% names(arg))) stop("One or more soil samples are missing from the ARG/MGE matrix.")

for (nm in c(source_cols, "Unknown")) {
  feast[[nm]] <- suppressWarnings(as.numeric(feast[[nm]]))
}

row_totals <- rowSums(feast[, c(source_cols, "Unknown"), drop = FALSE], na.rm = TRUE)
if (median(row_totals, na.rm = TRUE) > 1.5) {
  feast[, c(source_cols, "Unknown")] <- feast[, c(source_cols, "Unknown")] / 100
}

q12_assays <- tolower(trimws(as.character(high_risk$Assay)))
q12_assays <- unique(q12_assays[!is.na(q12_assays) & nzchar(q12_assays)])

arg_type <- trimws(as.character(arg$Gene_type))
arg_assay_lower <- tolower(trimws(as.character(arg$Assay)))

fraction_masks <- list(
  "Total ARG" = arg_type == "ARG",
  "Q1+Q2 ARGs" = arg_type == "ARG" & arg_assay_lower %in% q12_assays,
  "Total MGEs" = arg_type == "MGE"
)

if (sum(fraction_masks[["Q1+Q2 ARGs"]]) != 70) {
  stop("Q1-Q2 mapping should contain 70 assays; detected ",
       sum(fraction_masks[["Q1+Q2 ARGs"]]), ".")
}

feature_audit <- data.frame(
  Fraction = names(fraction_masks),
  N_features = vapply(fraction_masks, sum, integer(1)),
  stringsAsFactors = FALSE
)
write.csv(feature_audit, file.path(OUT_DIR, "Fig_feature_audit.csv"), row.names = FALSE)

# ------------------------------------------------------------
# Bray-Curtis similarity
# ------------------------------------------------------------
bray_similarity <- function(a, b) {
  a <- as.numeric(a)
  b <- as.numeric(b)
  denominator <- sum(a + b, na.rm = TRUE)
  if (!is.finite(denominator) || denominator <= 0) return(NA_real_)
  1 - sum(abs(a - b), na.rm = TRUE) / denominator
}

# ------------------------------------------------------------
# Build source-weighted predicted profiles
# ------------------------------------------------------------
sink_type <- sub("-.*", "", feast$Sink)
feast <- feast[sink_type %in% c("SR", "SS", "SL", "ER", "ES", "EL"), , drop = FALSE]

out <- list()
k <- 1
for (i in seq_len(nrow(feast))) {
  sink <- feast$Sink[i]
  type <- sub("-.*", "", sink)
  system <- as.integer(sub(".*-", "", sink))
  habitat <- if (substr(type, 1, 1) == "S") "Phyllosphere" else "Endophyte"

  weights <- as.numeric(feast[i, source_cols, drop = TRUE])
  weights[is.na(weights)] <- 0
  identified_fraction <- sum(weights)
  if (!is.finite(identified_fraction) || identified_fraction <= 0) next

  w_norm <- weights / identified_fraction

  for (fraction in names(fraction_masks)) {
    mask <- fraction_masks[[fraction]]
    soil_matrix <- apply(arg[mask, soil_samples, drop = FALSE], 2, as.numeric)
    soil_matrix[is.na(soil_matrix)] <- 0

    observed <- as.numeric(arg[mask, sink])
    observed[is.na(observed)] <- 0

    predicted <- as.numeric(soil_matrix %*% w_norm)
    similarity <- bray_similarity(predicted, observed)

    out[[k]] <- data.frame(
      Sink = sink,
      System = system,
      Region = system_map$Region[system_map$System == system],
      Habitat = habitat,
      Fraction = fraction,
      N_features = sum(mask),
      Soil_derived_microbial_contribution_fraction = identified_fraction,
      Soil_derived_microbial_contribution_percent = identified_fraction * 100,
      Unknown_fraction = feast$Unknown[i],
      Predicted_observed_Bray_similarity = similarity,
      stringsAsFactors = FALSE
    )
    k <- k + 1
  }
}

source_data <- do.call(rbind, out)
write.csv(source_data, file.path(OUT_DIR, "Fig_source_data.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ------------------------------------------------------------
# Formal statistics for each fraction
# ------------------------------------------------------------
z <- function(x) as.numeric(scale(x))

fit_fraction <- function(dat, B = 99999, seed = 20260918) {
  d <- dat
  d$Similarity_z <- z(d$Predicted_observed_Bray_similarity)
  d$Contribution_z <- z(d$Soil_derived_microbial_contribution_percent)
  d$System <- factor(d$System)
  d$Habitat <- factor(d$Habitat, levels = c("Phyllosphere", "Endophyte"))

  full_model <- lm(Similarity_z ~ Contribution_z + System + Habitat, data = d)
  reduced_model <- lm(Similarity_z ~ System + Habitat, data = d)

  beta_obs <- unname(coef(full_model)["Contribution_z"])
  ci <- confint(full_model, "Contribution_z", level = 0.95)

  set.seed(seed)
  X_full <- model.matrix(full_model)
  X_red <- model.matrix(reduced_model)
  coef_map <- solve(crossprod(X_full), t(X_full))
  beta_row <- which(colnames(X_full) == "Contribution_z")
  fitted_red <- as.numeric(X_red %*% coef(reduced_model))
  residual_red <- resid(reduced_model)
  system_index <- split(seq_len(nrow(d)), d$System)
  beta_perm <- numeric(B)

  for (b in seq_len(B)) {
    perm_resid <- residual_red
    for (idx in system_index) {
      perm_resid[idx] <- sample(residual_red[idx], replace = FALSE)
    }
    y_perm <- fitted_red + perm_resid
    beta_perm[b] <- sum(coef_map[beta_row, ] * y_perm)
  }

  perm_p <- (sum(abs(beta_perm) >= abs(beta_obs) - 1e-12) + 1) / (B + 1)

  x_resid <- resid(lm(Contribution_z ~ System + Habitat, data = d))
  y_resid <- resid(lm(Similarity_z ~ System + Habitat, data = d))
  partial_r <- cor(x_resid, y_resid, method = "pearson")

  raw_spearman <- suppressWarnings(
    cor.test(
      d$Soil_derived_microbial_contribution_percent,
      d$Predicted_observed_Bray_similarity,
      method = "spearman",
      exact = FALSE
    )
  )

  data.frame(
    Fraction = unique(d$Fraction),
    N_plant_sinks = nrow(d),
    N_features = unique(d$N_features),
    Standardized_beta = beta_obs,
    Model_based_95CI_low = ci[1],
    Model_based_95CI_high = ci[2],
    Freedman_Lane_permutations = B,
    Within_system_permutation_P = perm_p,
    Partial_Pearson_r = partial_r,
    Raw_Spearman_rho = unname(raw_spearman$estimate),
    Raw_Spearman_asymptotic_P = raw_spearman$p.value,
    stringsAsFactors = FALSE
  )
}

stats_list <- lapply(
  c("Total ARG", "Q1+Q2 ARGs", "Total MGEs"),
  function(fr) fit_fraction(source_data[source_data$Fraction == fr, , drop = FALSE])
)

stats_out <- do.call(rbind, stats_list)
write.csv(stats_out, file.path(OUT_DIR, "Fig_statistics.csv"), row.names = FALSE)
print(stats_out)

# ------------------------------------------------------------
# Effect-size plot
# ------------------------------------------------------------
stats_out$Fraction <- factor(stats_out$Fraction, levels = c("Total MGEs", "Q1+Q2 ARGs", "Total ARG"))
stats_out$P_label <- ifelse(
  stats_out$Within_system_permutation_P < 0.001,
  "P < 0.001",
  paste0("P = ", sprintf("%.3f", stats_out$Within_system_permutation_P))
)

palette <- c("Total ARG" = "#B27697", "Q1+Q2 ARGs" = "#B85C5C", "Total MGEs" = "#78A85F")

p_E <- ggplot(stats_out, aes(y = Fraction, x = Standardized_beta, color = Fraction)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.55, color = "grey55") +
  geom_segment(aes(x = 0, xend = Standardized_beta, yend = Fraction), linewidth = 0.85, alpha = 0.75) +
  geom_errorbarh(aes(xmin = Model_based_95CI_low, xmax = Model_based_95CI_high), height = 0.14, linewidth = 0.80) +
  geom_point(size = 4.0) +
  geom_text(aes(x = Model_based_95CI_high + 0.035, label = P_label), hjust = 0, family = "Arial", size = 4.1, color = "black") +
  scale_color_manual(values = palette, guide = "none") +
  labs(x = expression("Standardized regression coefficient (" * beta * ")"), y = NULL) +
  coord_cartesian(
    xlim = c(min(0, min(stats_out$Model_based_95CI_low) - 0.05), max(stats_out$Model_based_95CI_high) + 0.22),
    clip = "off"
  ) +
  theme_bw(base_family = "Arial", base_size = 13) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "#E1E1E1", linewidth = 0.40),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.80),
    axis.text = element_text(color = "black", size = 12),
    axis.title.x = element_text(color = "black", size = 13.5),
    plot.margin = margin(8, 55, 6, 6)
  )

print(p_E)

ggsave(file.path(OUT_DIR, "Fig_effect_size.pdf"), p_E, width = 5.2, height = 2.4, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig_effect_size.svg"), p_E, width = 5.6, height = 2.4, units = "in", device = svglite::svglite)
ggsave(file.path(OUT_DIR, "Fig_effect_size.png"), p_E, width = 5.2, height = 2.4, units = "in", dpi = 600, bg = "white")

cat("\nDone. Outputs saved to:\n", OUT_DIR, "\n")
