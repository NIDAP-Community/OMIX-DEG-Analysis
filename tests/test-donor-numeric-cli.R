args <- commandArgs(trailingOnly = TRUE)
entrypoint <- if (length(args)) args[[1L]] else file.path("code", "main.R")
root <- tempfile("deg-donor-numeric-")
dir.create(root)
set.seed(7311)
samples <- paste0("R", 1:12)
counts <- matrix(stats::rnbinom(300L * 12L, mu = 120, size = 6), ncol = 12L,
                 dimnames = list(paste0("Gene", 1:300), samples))
counts[1:40, 7:12] <- counts[1:40, 7:12] * 3
metadata <- data.frame(Sample = samples, Condition = rep(c("A", "B"), each = 6L),
                       Donor = paste0("D", rep(1:6, times = 2L)),
                       Integrity = c(70, 65, 72, 68, 71, 66, 60, 74, 63, 69, 67, 73))
selected <- c("R1", "R2", "R3", "R4", "R7", "R8", "R9", "R10")
meta <- metadata[match(selected, metadata$Sample), ]
counts_path <- file.path(root, "counts.csv")
metadata_path <- file.path(root, "metadata.csv")
output_dir <- file.path(root, "results")
utils::write.csv(data.frame(Gene = rownames(counts), counts, check.names = FALSE),
                 counts_path, row.names = FALSE)
utils::write.csv(metadata, metadata_path, row.names = FALSE)
log <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
  args = c(shQuote(entrypoint), "--counts", shQuote(counts_path), "--metadata", shQuote(metadata_path),
           "--gene_names_column", "Gene", "--contrast_variable_columns", "Condition",
           "--samples_to_include", paste(selected, collapse = ","), "--contrasts", "B-A",
           "--donor_variable_column", "Donor", "--covariate_columns", "Integrity",
           "--numeric_covariate_columns", "Integrity", "--filter_low_expression", "false",
           "--return_batch_corrected_values", "false", "--write_normalization_diagnostics", "false",
           "--output_dir", shQuote(output_dir)), stdout = TRUE, stderr = TRUE))
status <- attr(log, "status")
if (!is.null(status) && status != 0L) stop(paste(log, collapse = "\n"))
observed <- utils::read.csv(file.path(output_dir, "DEG_Analysis.csv"), check.names = FALSE)
design <- cbind(A = as.numeric(meta$Condition == "A"), B = as.numeric(meta$Condition == "B"),
                covariate_1 = as.numeric(scale(meta$Integrity)))
donor <- factor(meta$Donor)
dge <- edgeR::calcNormFactors(edgeR::DGEList(counts[, selected, drop = FALSE]))
first <- limma::voom(dge, design, normalize.method = "none", span = 0.5, adaptive.span = FALSE)
cor1 <- limma::duplicateCorrelation(first, design, block = donor)$consensus.correlation
second <- limma::voom(dge, design, normalize.method = "none", block = donor, correlation = cor1,
                      span = 0.5, adaptive.span = FALSE)
cor2 <- limma::duplicateCorrelation(second, design, block = donor)$consensus.correlation
contrast <- limma::makeContrasts(contrasts = "B-A", levels = design)
refit_design <- limma::contrastAsCoef(design, contrast[, 1L], first = TRUE)$design
reference <- limma::topTable(limma::eBayes(limma::lmFit(second, refit_design, block = donor,
                                                        correlation = cor2)),
                             coef = 1L, number = Inf, sort.by = "none")
stopifnot(isTRUE(all.equal(observed[["B-A_logFC"]], reference$logFC, tolerance = 1e-10)),
          isTRUE(all.equal(observed[["B-A_tstat"]], reference$t, tolerance = 1e-10)),
          isTRUE(all.equal(observed[["B-A_pval"]], reference$P.Value, tolerance = 1e-10)),
          isTRUE(all.equal(observed[["B-A_adjpval"]], reference$adj.P.Val, tolerance = 1e-10)))
unlink(root, recursive = TRUE)
message("DEG donor/numeric CLI matches blocked limma reference")
