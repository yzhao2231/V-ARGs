# ============================================================
# NMDS ordination and V-gradient fitting
# ============================================================#
# Main workflow:
#   nmds <- metaMDS(otu, distance = "bray", k = 2)
#   ordisurf(nmds, V_mg_kg, plot = FALSE, bs = "ds")
#   adonis2(otu ~ V_mg_kg, data = d, method = "bray", permutations = 9999)
# ============================================================

required_pkgs <- c("vegan", "ggplot2", "svglite")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_pkgs) > 0) {
  stop("Install missing packages first: ", paste(missing_pkgs, collapse = ", "))
}

suppressPackageStartupMessages({
  library(vegan)
  library(ggplot2)
  library(svglite)
})

has_metR <- requireNamespace("metR", quietly = TRUE)

# ------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------
# Safer than rstudioapi: use current working directory as package root.
# Before running, setwd() to the root folder of rawV_source_data_R_code.
BASE_DIR <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

# If the user runs from Code/ folder, move one level up.
if (basename(BASE_DIR) == "Code") {
  BASE_DIR <- dirname(BASE_DIR)
}

SD_DIR <- file.path(BASE_DIR, "Source Data")
OUT_DIR <- file.path(BASE_DIR, "results")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

find_one <- function(filename) {
  hits <- c(
    file.path(SD_DIR, filename),
    file.path(BASE_DIR, filename),
    list.files(
      BASE_DIR,
      pattern = paste0("^", gsub("\\.", "\\\\.", filename), "$"),
      recursive = TRUE,
      full.names = TRUE,
      ignore.case = TRUE
    )
  )
  hits <- hits[file.exists(hits)]
  if (length(hits) == 0) {
    cat("\nCannot find:", filename, "\n")
    cat("BASE_DIR:", BASE_DIR, "\n")
    cat("Visible CSV files:\n")
    print(list.files(BASE_DIR, pattern = "\\.csv$", recursive = TRUE))
    stop("Missing required file: ", filename)
  }
  hits[1]
}

ARG_FILE <- find_one("ARG_relative_abundance_feature_by_sample.csv")
META_FILE <- find_one("soil_metadata_included.csv")

cat("BASE_DIR:\n", BASE_DIR, "\n")
cat("ARG_FILE:\n", ARG_FILE, "\n")
cat("META_FILE:\n", META_FILE, "\n")

# ------------------------------------------------------------
# 1. Read source data
# ------------------------------------------------------------
arg <- read.csv(
  ARG_FILE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8"
)

meta <- read.csv(
  META_FILE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8"
)

required_meta <- c("sample_id", "compartment", "vanadium_mg_kg")
miss_meta <- setdiff(required_meta, names(meta))
if (length(miss_meta) > 0) {
  stop("Missing metadata columns: ", paste(miss_meta, collapse = ", "))
}

meta$V_mg_kg <- suppressWarnings(as.numeric(meta$vanadium_mg_kg))
meta$log10_V <- log10(meta$V_mg_kg)
meta$Type <- ifelse(meta$V_mg_kg > 130, "VP", "CK")
rownames(meta) <- meta$sample_id

if (!("Gene_type" %in% names(arg))) stop("Cannot find Gene_type column in ARG table.")
if (!("Assay" %in% names(arg))) stop("Cannot find Assay column in ARG table.")

arg <- arg[trimws(as.character(arg$Gene_type)) == "ARG", , drop = FALSE]

annotation_cols <- intersect(
  c("Gene_type", "Gene_name", "Drug_Class", "Resistance_Mechanism", "Assay"),
  names(arg)
)
sample_cols <- setdiff(names(arg), annotation_cols)

mat <- arg[, sample_cols, drop = FALSE]
mat[] <- lapply(mat, function(x) suppressWarnings(as.numeric(x)))

# Robust numerical cleanup
mat <- as.data.frame(mat, check.names = FALSE)
for (j in seq_len(ncol(mat))) {
  mat[[j]][!is.finite(mat[[j]])] <- NA_real_
}
mat[is.na(mat)] <- 0

rownames(mat) <- make.unique(as.character(arg$Assay))

# samples x ARGs
otu_all <- as.data.frame(t(mat), check.names = FALSE)

# ------------------------------------------------------------
# 2. Helper: robust PERMANOVA row extraction
# ------------------------------------------------------------
extract_predictor_row <- function(fit_df, predictor_name) {
  fit_df$term <- rownames(fit_df)

  hit <- which(fit_df$term == predictor_name)
  if (length(hit) == 0) {
    # Fallback for adonis2 outputs with unexpected term names:
    # take first non-Residual/non-Total row.
    hit <- which(!(fit_df$term %in% c("Residual", "Total")))
  }

  if (length(hit) == 0) {
    cat("\nadonis2 output was:\n")
    print(fit_df)
    stop("Cannot identify predictor row in adonis2 output.")
  }

  fit_df[hit[1], , drop = FALSE]
}

# ------------------------------------------------------------
# 3. Analysis function
# ------------------------------------------------------------
feature_filter_log <- list()

run_panel <- function(compartment_name, panel_letter) {
  d <- meta[meta$compartment == compartment_name, , drop = FALSE]
  common <- intersect(rownames(otu_all), d$sample_id)

  d <- d[match(common, d$sample_id), , drop = FALSE]
  otu <- otu_all[common, , drop = FALSE]

  # Filter invalid samples
  row_ok <- is.finite(d$V_mg_kg) & d$V_mg_kg > 0 & rowSums(otu, na.rm = TRUE) > 0
  d <- d[row_ok, , drop = FALSE]
  otu <- otu[row_ok, , drop = FALSE]

  # Key fix: remove ARGs that are all-zero within this compartment.
  col_totals <- colSums(otu, na.rm = TRUE)
  col_ok <- is.finite(col_totals) & col_totals > 0
  n_features_before <- ncol(otu)
  otu <- otu[, col_ok, drop = FALSE]
  n_features_after <- ncol(otu)

  # Additional sanity checks
  otu <- as.data.frame(otu, check.names = FALSE)
  for (j in seq_len(ncol(otu))) {
    otu[[j]][!is.finite(otu[[j]])] <- 0
  }

  if (any(!is.finite(as.matrix(otu)))) {
    stop("Non-finite values remain in otu after cleanup.")
  }
  if (any(rowSums(otu) <= 0)) {
    stop("All-zero sample remains after cleanup.")
  }
  if (any(colSums(otu) <= 0)) {
    stop("All-zero ARG feature remains after cleanup.")
  }

  cat("\nRunning panel ", panel_letter, ": ", compartment_name, "\n", sep = "")
  cat("n samples = ", nrow(otu), "\n", sep = "")
  cat("n ARGs before feature filtering = ", n_features_before, "\n", sep = "")
  cat("n ARGs after feature filtering = ", n_features_after, "\n", sep = "")

  feature_filter_log[[length(feature_filter_log) + 1]] <<- data.frame(
    Panel = panel_letter,
    Compartment = compartment_name,
    n_samples = nrow(otu),
    n_ARGs_before_filter = n_features_before,
    n_ARGs_after_filter = n_features_after,
    n_all_zero_ARGs_removed = n_features_before - n_features_after,
    stringsAsFactors = FALSE
  )

  # NMDS. Defaults retained.
  set.seed(20260929)
  nmds <- vegan::metaMDS(
    otu,
    distance = "bray",
    k = 2,
    trymax = 999,
    trace = FALSE
  )

  # Raw V surface, matching V(mg/kg) figure legend and contour labels.
  ordi <- vegan::ordisurf(
    nmds,
    d$V_mg_kg,
    plot = FALSE,
    bs = "ds"
  )

  grid <- ordi$grid
  surf <- expand.grid(
    NMDS1 = grid$x,
    NMDS2 = grid$y
  )
  surf$V_mg_kg <- as.vector(grid$z)
  surf <- data.frame(stats::na.omit(surf))
  surf$Panel <- panel_letter
  surf$Compartment <- compartment_name

  scores <- as.data.frame(vegan::scores(nmds, display = "sites"))
  scores$sample_id <- rownames(scores)
  scores$Panel <- panel_letter
  scores$Compartment <- compartment_name
  scores$V_mg_kg <- d$V_mg_kg[match(scores$sample_id, d$sample_id)]
  scores$log10_V <- d$log10_V[match(scores$sample_id, d$sample_id)]
  scores$Type <- d$Type[match(scores$sample_id, d$sample_id)]

  # PERMANOVA with raw V concentration.
  set.seed(20260929)
  fit_raw <- vegan::adonis2(
    otu ~ V_mg_kg,
    data = d,
    method = "bray",
    permutations = 9999
  )

  fit_raw_df0 <- as.data.frame(fit_raw)
  raw_row <- extract_predictor_row(fit_raw_df0, "V_mg_kg")

  fit_raw_df <- fit_raw_df0
  fit_raw_df$term <- rownames(fit_raw_df)
  fit_raw_df$Panel <- panel_letter
  fit_raw_df$Compartment <- compartment_name
  fit_raw_df$Predictor_scale <- "raw V (mg/kg)"
  rownames(fit_raw_df) <- NULL

  summary_raw <- data.frame(
    Panel = panel_letter,
    Compartment = compartment_name,
    n = nrow(otu),
    n_ARGs = ncol(otu),
    Predictor = "V_mg_kg",
    R2 = raw_row$R2,
    F = raw_row$F,
    P = raw_row$`Pr(>F)`,
    Continuous_V_effect = sprintf("R2=%.4f, F=%.2f", raw_row$R2, raw_row$F),
    P_label = ifelse(raw_row$`Pr(>F)` < 0.001,
                     "P < 0.001",
                     sprintf("P = %.4f", raw_row$`Pr(>F)`)),
    stringsAsFactors = FALSE
  )

  # PERMANOVA with log10 V concentration.
  set.seed(20260929)
  fit_log <- vegan::adonis2(
    otu ~ log10_V,
    data = d,
    method = "bray",
    permutations = 9999
  )

  fit_log_df <- as.data.frame(fit_log)
  fit_log_df$term <- rownames(fit_log_df)
  fit_log_df$Panel <- panel_letter
  fit_log_df$Compartment <- compartment_name
  fit_log_df$Predictor_scale <- "log10(V)"
  rownames(fit_log_df) <- NULL

  stress <- data.frame(
    Panel = panel_letter,
    Compartment = compartment_name,
    n_samples = nrow(otu),
    n_ARGs = ncol(otu),
    NMDS_stress = nmds$stress,
    stringsAsFactors = FALSE
  )

  list(
    scores = scores,
    surface = surf,
    permanova_raw = fit_raw_df,
    permanova_log_audit = fit_log_df,
    summary = summary_raw,
    stress = stress
  )
}

bulk <- run_panel("Bulk soil", "a")
rhizo <- run_panel("Rhizosphere", "b")

scores_all <- rbind(bulk$scores, rhizo$scores)
surface_all <- rbind(bulk$surface, rhizo$surface)
permanova_raw <- rbind(bulk$permanova_raw, rhizo$permanova_raw)
permanova_log_audit <- rbind(bulk$permanova_log_audit, rhizo$permanova_log_audit)
summary_raw <- rbind(bulk$summary, rhizo$summary)
stress_all <- rbind(bulk$stress, rhizo$stress)
feature_log <- do.call(rbind, feature_filter_log)

write.csv(scores_all, file.path(OUT_DIR, "NMDS_scores_rawV.csv"), row.names = FALSE)
write.csv(surface_all, file.path(OUT_DIR, "ordisurf_surface_grid_rawV.csv"), row.names = FALSE)
write.csv(permanova_raw, file.path(OUT_DIR, "PERMANOVA_rawV.csv"), row.names = FALSE)
write.csv(permanova_log_audit, file.path(OUT_DIR, "PERMANOVA_log10V.csv"), row.names = FALSE)
write.csv(summary_raw, file.path(OUT_DIR, "continuous_V_effect_summary_rawV.csv"), row.names = FALSE)
write.csv(stress_all, file.path(OUT_DIR, "NMDS_stress_rawV.csv"), row.names = FALSE)
write.csv(feature_log, file.path(OUT_DIR, "feature_filter_log_rawV.csv"), row.names = FALSE)

# ------------------------------------------------------------
# 4. Plot
# ------------------------------------------------------------
scores_all$Panel_name <- ifelse(scores_all$Panel == "a", "Bulk soil", "Rhizosphere")
surface_all$Panel_name <- ifelse(surface_all$Panel == "a", "Bulk soil", "Rhizosphere")
scores_all$Panel_name <- factor(scores_all$Panel_name, levels = c("Bulk soil", "Rhizosphere"))
surface_all$Panel_name <- factor(surface_all$Panel_name, levels = c("Bulk soil", "Rhizosphere"))
scores_all$Type <- factor(scores_all$Type, levels = c("CK", "VP"))

breaks_v <- pretty(range(surface_all$V_mg_kg, na.rm = TRUE), n = 7)

p <- ggplot() +
  stat_contour(
    data = surface_all,
    aes(x = NMDS1, y = NMDS2, z = V_mg_kg, color = after_stat(level)),
    linewidth = 0.45,
    breaks = breaks_v
  ) +
  geom_point(
    data = scores_all,
    aes(x = NMDS1, y = NMDS2, fill = Type),
    shape = 21,
    size = 2.25,
    color = "black",
    stroke = 0.25
  ) +
  facet_wrap(~Panel_name, nrow = 1, scales = "free") +
  scale_fill_manual(values = c("CK" = "#65C6C1", "VP" = "#EC7C7D"), name = "Type") +
  scale_color_gradient(low = "#5FA9EA", high = "#1B3F6B", name = "V(mg/kg)") +
  labs(x = "NMDS1", y = "NMDS2") +
  theme_bw(base_family = "Times New Roman", base_size = 13) +
  theme(
    panel.grid = element_blank(),
    legend.key = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    strip.background = element_blank(),
    strip.text = element_blank(),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black")
  )

if (has_metR) {
  p <- p +
    metR::geom_text_contour(
      data = surface_all,
      aes(x = NMDS1, y = NMDS2, z = V_mg_kg, color = after_stat(level)),
      size = 3.2,
      family = "Times New Roman",
      stroke = 0.15,
      breaks = breaks_v
    )
}

ggsave(file.path(OUT_DIR, "ordination_rawV.pdf"),
       p, width = 7.6, height = 3.4, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "ordination_rawV.svg"),
       p, width = 7.6, height = 3.4, device = svglite::svglite)
ggsave(file.path(OUT_DIR, "ordination_rawV.png"),
       p, width = 7.6, height = 3.4, dpi = 600, bg = "white")

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo_rawV.txt"))

cat("\nDone. Outputs saved to:\n", OUT_DIR, "\n")
print(summary_raw)
print(stress_all)
print(feature_log)
