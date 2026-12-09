required <- c("optparse", "edgeR", "limma")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0L) {
  stop("Adapter CLI test requires: ", paste(missing, collapse = ", "))
}

root <- tempfile("omix-deg-cli-")
dir.create(root, recursive = TRUE)
set.seed(42)
samples <- c("A1", "A2", "A3", "B1", "B2", "B3")
metadata <- data.frame(
  Sample = samples,
  Group = rep(c("A", "B"), each = 3L),
  Batch = rep(c("Run1", "Run2"), 3L),
  stringsAsFactors = FALSE
)
counts <- matrix(stats::rpois(300L * length(samples), lambda = 60), ncol = length(samples))
counts[seq_len(40L), 4:6] <- counts[seq_len(40L), 4:6] + 70
colnames(counts) <- samples

mode_specs <- list(
  raw_counts = list(filename = "Pseudobulk_Counts.csv", matrix_type = "raw_integer_counts", values = counts),
  harmony_mean_expression = list(
    filename = "Harmony_Mean_Expression.csv",
    matrix_type = "harmony_corrected_mean_expression",
    values = log2(counts + 1)
  ),
  sct_mean_expression = list(
    filename = "SCT_Mean_Log2_Expression.csv",
    matrix_type = "sctransform_mean_log2_expression",
    values = log2(counts + 1)
  )
)

for (mode in names(mode_specs)) {
  spec <- mode_specs[[mode]]
  bundle <- file.path(root, mode)
  output <- file.path(root, paste0(mode, "-results"))
  dir.create(bundle)
  matrix_table <- data.frame(GeneName = paste0("Gene", seq_len(nrow(counts))), spec$values, check.names = FALSE)
  utils::write.csv(matrix_table, file.path(bundle, spec$filename), row.names = FALSE)
  utils::write.csv(metadata, file.path(bundle, "Pseudobulk_Sample_Metadata.csv"), row.names = FALSE)
  write.dcf(data.frame(matrix_type = spec$matrix_type), file.path(bundle, "Pseudobulk_Manifest.dcf"))

  log <- suppressWarnings(system2(
    command = file.path(R.home("bin"), "Rscript"),
    args = c(
      file.path("code", "main.R"),
      "--input_type", "table",
      "--analysis_mode", mode,
      "--pseudobulk_manifest", file.path(bundle, "Pseudobulk_Manifest.dcf"),
      "--output_dir", output
    ),
    stdout = TRUE,
    stderr = TRUE
  ))
  status <- attr(log, "status")
  if (!is.null(status) && status != 0L) {
    stop("Adapter CLI failed for ", mode, ":\n", paste(log, collapse = "\n"))
  }
  stopifnot(all(file.exists(file.path(output, c(
    "DEG_Analysis.csv",
    "Sample_Metadata.csv",
    "run_summary.txt"
  )))))
  summary <- readLines(file.path(output, "run_summary.txt"))
  stopifnot(
    any(summary == paste("analysis mode:", mode)),
    any(summary == paste("input matrix type:", spec$matrix_type)),
    any(grepl("Pseudobulk_Manifest.dcf", summary, fixed = TRUE)),
    any(summary == paste(
      "voom trend span:",
      if (identical(mode, "raw_counts")) "0.5" else "not applicable"
    )),
    any(summary == paste(
      "voom adaptive span:",
      if (identical(mode, "raw_counts")) "false" else "not applicable"
    ))
  )
  diagnostics <- file.path(output, c(
    "normalization_boxplots.png",
    "normalization_densities.png",
    "voom_mean_variance.png"
  ))
  stopifnot(if (identical(mode, "raw_counts")) all(file.exists(diagnostics)) else !any(file.exists(diagnostics)))
}

# Auto batch selection must permit raw-count metadata without a Batch column,
# while an explicitly requested missing batch column remains a strict error.
auto_batch_bundle <- file.path(root, "raw-counts-without-batch")
dir.create(auto_batch_bundle)
raw_matrix <- data.frame(
  GeneName = paste0("Gene", seq_len(nrow(counts))),
  counts,
  check.names = FALSE
)
metadata_without_batch <- metadata[, c("Sample", "Group"), drop = FALSE]
counts_path <- file.path(auto_batch_bundle, "counts.csv")
metadata_path <- file.path(auto_batch_bundle, "metadata.csv")
utils::write.csv(raw_matrix, counts_path, row.names = FALSE)
utils::write.csv(metadata_without_batch, metadata_path, row.names = FALSE)

run_raw_without_batch <- function(output, batch_effect_columns = "auto") {
  suppressWarnings(system2(
    command = file.path(R.home("bin"), "Rscript"),
    args = c(
      file.path("code", "main.R"),
      "--input_type", "table",
      "--analysis_mode", "raw_counts",
      "--counts", counts_path,
      "--metadata", metadata_path,
      "--batch_effect_columns", batch_effect_columns,
      "--write_normalization_diagnostics", "false",
      "--output_dir", output
    ),
    stdout = TRUE,
    stderr = TRUE
  ))
}

auto_output <- file.path(root, "raw-counts-without-batch-results")
auto_log <- run_raw_without_batch(auto_output)
auto_status <- attr(auto_log, "status")
stopifnot(
  is.null(auto_status) || identical(auto_status, 0L),
  all(file.exists(file.path(auto_output, c(
    "DEG_Analysis.csv",
    "Sample_Metadata.csv",
    "run_summary.txt"
  ))))
)

# Constant automatic batch terms, including a different batch only in unused
# metadata, must produce the same results as an absent Batch column.
metadata_one_batch <- transform(metadata, Batch = "Run1")
metadata_one_batch <- rbind(metadata_one_batch, data.frame(Sample = "unused", Group = "A", Batch = "Run2"))
utils::write.csv(metadata_one_batch, metadata_path, row.names = FALSE)
one_batch_output <- file.path(root, "one-batch-results")
one_batch_log <- run_raw_without_batch(one_batch_output)
one_batch_status <- attr(one_batch_log, "status")
stopifnot(
  is.null(one_batch_status) || identical(one_batch_status, 0L),
  identical(
    utils::read.csv(file.path(one_batch_output, "DEG_Analysis.csv"), check.names = FALSE),
    utils::read.csv(file.path(auto_output, "DEG_Analysis.csv"), check.names = FALSE)
  )
)
utils::write.csv(metadata_without_batch, metadata_path, row.names = FALSE)

explicit_output <- file.path(root, "explicit-missing-batch-results")
explicit_log <- run_raw_without_batch(explicit_output, "Batch")
explicit_status <- attr(explicit_log, "status")
stopifnot(
  !is.null(explicit_status) && explicit_status != 0L,
  grepl(
    "Metadata_Table is missing required column(s): Batch",
    paste(explicit_log, collapse = "\n"),
    fixed = TRUE
  )
)

whole_output <- file.path(root, "whole-matrix-results")
whole_log <- suppressWarnings(system2(
  command = file.path(R.home("bin"), "Rscript"),
  args = c(file.path("code", "main.R"), "--counts", counts_path,
           "--metadata", metadata_path, "--normalization_scope", "supplied_matrix",
           "--low_count_filter", "none", "--write_normalization_diagnostics", "false",
           "--output_dir", whole_output), stdout = TRUE, stderr = TRUE
))
whole_status <- attr(whole_log, "status")
if (!is.null(whole_status) && whole_status != 0L) stop(paste(whole_log, collapse = "\n"))
whole_summary <- readLines(file.path(whole_output, "run_summary.txt"))
stopifnot(any(whole_summary == "requested contrasts: <blank>"),
          any(whole_summary == "resolved contrasts: B-A"),
          any(whole_summary == "contrast source: inferred"),
          any(whole_summary == "normalization scope: supplied_matrix"),
          any(grepl("no filter: counts declared pre-filtered", whole_summary, fixed = TRUE)))

factors_path <- file.path(root, "factors.csv")
factors <- edgeR::calcNormFactors(edgeR::DGEList(counts = counts))
utils::write.csv(data.frame(Sample = colnames(counts),
                            library_size = factors$samples$lib.size,
                            norm_factor = factors$samples$norm.factors), factors_path, row.names = FALSE)
factors_output <- file.path(root, "factors-results")
factors_log <- suppressWarnings(system2(
  command = file.path(R.home("bin"), "Rscript"),
  args = c(file.path("code", "main.R"), "--counts", counts_path,
           "--metadata", metadata_path, "--normalization_factors", factors_path,
           "--write_normalization_diagnostics", "false", "--output_dir", factors_output),
  stdout = TRUE, stderr = TRUE
))
factors_status <- attr(factors_log, "status")
if (!is.null(factors_status) && factors_status != 0L) stop(paste(factors_log, collapse = "\n"))
whole_result <- utils::read.csv(file.path(whole_output, "DEG_Analysis.csv"), check.names = FALSE)
factors_result <- utils::read.csv(file.path(factors_output, "DEG_Analysis.csv"), check.names = FALSE)
stopifnot(isTRUE(all.equal(whole_result, factors_result, tolerance = 1e-10)))

canonical_cli <- Sys.getenv("OMIX_CANONICAL_DEG_CLI", unset = "")
if (nzchar(canonical_cli)) {
  canonical_output <- file.path(root, "canonical-results")
  canonical_log <- suppressWarnings(system2(
    command = file.path(R.home("bin"), "Rscript"),
    args = c(canonical_cli, "--counts", counts_path, "--metadata", metadata_path,
             "--normalization_scope", "supplied_matrix", "--low_count_filter", "none",
             "--write_normalization_diagnostics", "false", "--output_dir", canonical_output),
    stdout = TRUE, stderr = TRUE
  ))
  canonical_status <- attr(canonical_log, "status")
  if (!is.null(canonical_status) && canonical_status != 0L) stop(paste(canonical_log, collapse = "\n"))
  canonical_result <- utils::read.csv(file.path(canonical_output, "DEG_Analysis.csv"), check.names = FALSE)
  stopifnot(isTRUE(all.equal(whole_result, canonical_result, tolerance = 1e-10)))
  message("Canonical and adapter whole-matrix DEG tables agree")
}

unlink(root, recursive = TRUE)
message("OMIX DEG adapter CLI passed three-mode bundle and automatic batch-selection tests")
