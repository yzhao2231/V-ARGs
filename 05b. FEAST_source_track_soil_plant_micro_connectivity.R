# FEAST
# Goal:
#   For each plant sample, estimate contributions from:
#   - its matched rhizosphere soil
#   - its matched bulk soil
#   - all unmatched soils
#   - Unknown
#
# Required package:
#   devtools::install_github("cozygene/FEAST")
# Then:
#   library(FEAST)

script_dir <- function() {
  frames <- sys.frames()
  if (length(frames)) {
    for (i in rev(seq_along(frames))) {
      p <- frames[[i]]$ofile
      if (!is.null(p) && nzchar(p)) return(dirname(normalizePath(p)))
    }
  }
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit)) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}

base_dir <- script_dir()
local_library <- file.path(dirname(base_dir), "R_library")
if (dir.exists(local_library)) .libPaths(c(local_library, .libPaths()))
if (!requireNamespace("FEAST", quietly = TRUE)) {
  stop("FEAST is not available. Expected local library: ", local_library, call. = FALSE)
}
setwd(base_dir)

count_path <- "FEAST_v2_all_soils_counts.tsv"
meta_path  <- "FEAST_v2_all_soils_metadata.tsv"
map_path   <- "FEAST_v2_system_mapping.tsv"

C <- read.table(
  count_path,
  header = TRUE,
  row.names = 1,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

metadata <- read.table(
  meta_path,
  header = TRUE,
  row.names = 1,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE
)

system_map <- read.table(
  map_path,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE
)

# ---------- Basic checks ----------
stopifnot(all(c("Env","SourceSink","id") %in% colnames(metadata)))
stopifnot(all(rownames(metadata) %in% rownames(C)))

# FEAST requires integer counts
if (any(C != round(C), na.rm = TRUE)) {
  stop("Count matrix contains non-integer values.")
}
C <- as.matrix(C)
storage.mode(C) <- "integer"

source_rows <- rownames(metadata)[metadata$SourceSink == "Source"]
sink_rows   <- rownames(metadata)[metadata$SourceSink == "Sink"]

cat("Number of sources:", length(source_rows), "\n")
cat("Number of sinks:", length(sink_rows), "\n")
cat("Minimum source depth:", min(rowSums(C[source_rows, , drop=FALSE])), "\n")
cat("Minimum sink depth:", min(rowSums(C[sink_rows, , drop=FALSE])), "\n")

# ---------- Run FEAST ----------
# Same 14 sources are used for every sink:
# therefore different_sources_flag = 0
# Source ids are blank/NA; only sinks have ids.
out_prefix <- "FEAST_v2_all_soils"
raw_file <- file.path(base_dir, paste0(out_prefix, "_source_contributions_matrix.txt"))

if (!file.exists(raw_file)) {
  FEAST::FEAST(
    C = C,
    metadata = metadata,
    EM_iterations = 1000,
    COVERAGE = NULL,
    different_sources_flag = 0,
    dir_path = base_dir,
    outfile = out_prefix
  )
} else {
  cat("Reusing existing FEAST output:", raw_file, "\n")
}

# FEAST writes the contribution matrix to disk.
# Reading the saved file is more robust than relying on FEAST's return-object structure.
if (!file.exists(raw_file)) {
  stop(paste("Expected FEAST output file was not created:", raw_file))
}

raw <- read.table(
  raw_file,
  header = TRUE,
  row.names = 1,
  sep = "\t",
  check.names = FALSE,
  quote = "\"",
  comment.char = ""
)

# FEAST names rows as "<SampleID>_<Env>".
# Because sink Env == sink SampleID here, row names are typically "SR-1_SR-1".
# Recover the original sink sample id robustly.
recover_sink_id <- function(x) {
  sinks <- sink_rows
  hit <- sinks[sapply(sinks, function(s) startsWith(x, paste0(s, "_")))]
  if (length(hit) == 1) return(hit)
  # fallback if FEAST version labels rows differently
  hit2 <- sinks[sapply(sinks, function(s) grepl(s, x, fixed = TRUE))]
  if (length(hit2) >= 1) return(hit2[1])
  return(x)
}

sink_id <- vapply(rownames(raw), recover_sink_id, character(1))

# Map FEAST source columns to the 14 source SampleIDs.
# FEAST usually names columns "<SourceSampleID>_<Env>".
source_col_for <- function(source_id) {
  hits <- colnames(raw)[startsWith(colnames(raw), paste0(source_id, "_"))]
  if (length(hits) == 1) return(hits)
  hits2 <- colnames(raw)[grepl(source_id, colnames(raw), fixed = TRUE)]
  if (length(hits2) >= 1) return(hits2[1])
  return(NA_character_)
}

source_cols <- setNames(vapply(source_rows, source_col_for, character(1)), source_rows)

if (any(is.na(source_cols))) {
  cat("Could not automatically match these source columns:\n")
  print(names(source_cols)[is.na(source_cols)])
  cat("Available FEAST columns are:\n")
  print(colnames(raw))
  stop("Source-column matching failed.")
}

if (!("Unknown" %in% colnames(raw))) {
  stop("FEAST output does not contain an Unknown column.")
}

# ---------- Build summarized output ----------
summary_list <- vector("list", nrow(raw))

for (i in seq_len(nrow(raw))) {
  sname <- sink_id[i]
  system_id <- as.integer(sub(".*-", "", sname))

  m <- system_map[system_map$System == system_id, , drop = FALSE]
  if (nrow(m) != 1) stop(paste("No unique system mapping for", sname))

  matched_rhizo_id <- m$Matched_Rhizosphere_Source
  matched_bulk_id  <- m$Matched_Bulk_Source

  rhizo_val <- as.numeric(raw[i, source_cols[[matched_rhizo_id]]])
  bulk_val  <- as.numeric(raw[i, source_cols[[matched_bulk_id]]])

  all_source_vals <- as.numeric(raw[i, source_cols])
  matched_total <- rhizo_val + bulk_val
  unmatched_total <- sum(all_source_vals, na.rm = TRUE) - matched_total
  unknown_val <- as.numeric(raw[i, "Unknown"])

  # classify plant compartment
  prefix <- sub("-.*", "", sname)
  plant_part <- switch(
    prefix,
    SR = "surface",
    SS = "surface",
    SL = "surface",
    ER = "endophyte",
    ES = "endophyte",
    EL = "endophyte",
    prefix
  )

  summary_list[[i]] <- data.frame(
    Sink = sname,
    System = system_id,
    Region = m$Region,
    Crop = m$Crop,
    Plant_compartment = plant_part,
    Matched_Rhizosphere = rhizo_val,
    Matched_Bulk = bulk_val,
    Matched_Total = matched_total,
    Unmatched_Soils = unmatched_total,
    Unknown = unknown_val,
    Sum_Check = matched_total + unmatched_total + unknown_val,
    stringsAsFactors = FALSE
  )
}

summary_df <- do.call(rbind, summary_list)

# Preserve the full 14-source matrix with simple row labels too
full_df <- data.frame(Sink = sink_id, raw, check.names = FALSE)

write.table(
  full_df,
  "FEAST_v2_full_14source_contributions.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.csv(
  full_df,
  "FEAST_v2_full_14source_contributions.csv",
  row.names = FALSE
)
write.table(
  summary_df,
  "FEAST_v2_matched_vs_unmatched_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ---------- QC ----------
tol <- 1e-6
bad <- which(abs(summary_df$Sum_Check - 1) > tol)

if (length(bad) == 0) {
  cat("\nQC PASSED: all summarized source fractions sum to 1 within tolerance.\n")
} else {
  cat("\nWARNING: these rows do not sum to 1 within tolerance:\n")
  print(summary_df[bad, c("Sink","Sum_Check")])
}

# ---------- System-level summary ----------
system_summary <- aggregate(
  cbind(Matched_Rhizosphere, Matched_Bulk, Matched_Total, Unmatched_Soils, Unknown) ~
    System + Region + Crop,
  data = summary_df,
  FUN = mean
)

write.table(
  system_summary,
  "FEAST_v2_system_level_mean_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ---------- Compartment-level summary ----------
compartment_summary <- aggregate(
  cbind(Matched_Rhizosphere, Matched_Bulk, Matched_Total, Unmatched_Soils, Unknown) ~
    Plant_compartment,
  data = summary_df,
  FUN = function(x) c(
    n = length(x),
    mean = mean(x, na.rm = TRUE),
    median = median(x, na.rm = TRUE)
  )
)

capture.output(
  compartment_summary,
  file = "FEAST_v2_compartment_summary.txt"
)

cat("\nDone.\n")
cat("Key output files:\n")
cat("  FEAST_v2_full_14source_contributions.tsv\n")
cat("  FEAST_v2_matched_vs_unmatched_summary.tsv\n")
cat("  FEAST_v2_system_level_mean_summary.tsv\n")
cat("  FEAST_v2_compartment_summary.txt\n")
