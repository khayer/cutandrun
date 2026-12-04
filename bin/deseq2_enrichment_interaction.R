#!/usr/bin/env Rscript
# =============================================================================
# deseq2_enrichment_interaction.R
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.0.0
# Date:    2026-12-04
#
# Does a peak's enrichment OVER ITS CONTROL ANTIBODY change between two
# conditions? Fits, over the four groups target/treated, target/untreated,
# control/treated and control/untreated:
#
#     ~ antibody + treatment + antibody:treatment
#
# The interaction coefficient is
#     log2( (target_treated / control_treated) / (target_untreated / control_untreated) )
# so anything that moves the target and its control antibody together cancels:
# more non-specific DNA released by the treated cells, a different amount of
# material in the tube, a different library yield. It needs no spike-in.
#
# WHAT IT CANNOT DO. Libraries are normalised internally (median of ratios), so
# a change shared by every peak is absorbed. This answers "does this peak change
# more than the average peak does", not "did total binding go up or down". The
# second question still needs an anchor that does not move with the treatment.
#
# Input : the same merged-peak count table as DESEQ2_PEAK_ANALYSIS, the
#         samplesheet, the called peaks and a GTF.
# Output: <prefix>_enrichment_interaction.csv         every peak tested
#         <prefix>_enrichment_interaction_significant.csv
#         <prefix>_enrichment_interaction_summary.tsv  counts and main effects
#         <prefix>_enrichment_interaction_ma_plot.pdf / .png
#
# Only standard ASCII characters are used in this file.
# =============================================================================

# Package bootstrap, as in deseq2_peak_analysis.R: the container does not always
# carry these, so install into a writable temporary library when they are absent.
system("apt-get update -qq && apt-get install -y -qq libcurl4-openssl-dev libxml2-dev libssl-dev zlib1g-dev 2>/dev/null || true")
tmplib <- file.path(tempdir(), "r_packages")
dir.create(tmplib, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(R_LIBS_USER = tmplib, R_LIBS = tmplib)
.libPaths(c(tmplib, .libPaths()))
for (pkg in c("DESeq2", "GenomicRanges", "rtracklayer", "optparse")) {
  if (!require(pkg, quietly = TRUE, character.only = TRUE)) {
    cat("Installing missing package:", pkg, "\n")
    if (pkg == "optparse") {
      install.packages(pkg, lib = tmplib, repos = "http://cran.r-project.org", quiet = TRUE)
    } else {
      if (!require("BiocManager", quietly = TRUE, character.only = TRUE)) {
        install.packages("BiocManager", lib = tmplib, repos = "http://cran.r-project.org", quiet = TRUE)
      }
      BiocManager::install(pkg, site_repository = NULL, ask = FALSE, update = FALSE,
                           lib = tmplib, force = TRUE, quiet = TRUE)
    }
  }
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(GenomicRanges)
  library(rtracklayer)
  library(optparse)
})

VERSION <- "1.0.0"
TARGET_COLOUR <- "#7A3E9D"
CONTROL_COLOUR <- "#2E8B57"
MUTED <- "#555555"
INK <- "#1A1A1A"

option_list <- list(
  make_option(c("--counts-table"), type = "character", help = "multiBamSummary raw counts over the merged peaks"),
  make_option(c("--samplesheet"), type = "character", help = "Samplesheet CSV"),
  make_option(c("--gtf-file"), type = "character", help = "GTF used for the nearest gene"),
  make_option(c("--peak-dir"), type = "character", help = "Directory with <sample>.macs2_peaks.narrowPeak"),
  make_option(c("--treated-group"), type = "character", help = "Target antibody, treated condition"),
  make_option(c("--untreated-group"), type = "character", help = "Target antibody, untreated condition"),
  make_option(c("--control-treated-group"), type = "character", default = NULL,
              help = "Control antibody, treated condition. Default: the control column of the samplesheet."),
  make_option(c("--control-untreated-group"), type = "character", default = NULL,
              help = "Control antibody, untreated condition. Default: the control column of the samplesheet."),
  make_option(c("--output-prefix"), type = "character", help = "Prefix for output files"),
  make_option(c("--exclude-contigs"), type = "character", default = NULL,
              help = "Regular expression; peaks on matching contigs are left out"),
  make_option(c("--min-control-count"), type = "integer", default = 10,
              help = "Flag peaks with fewer than this many control-antibody reads in total [default %default]"),
  make_option(c("--padj"), type = "double", default = 0.05, help = "Cut-off for the significant file [default %default]"),
  make_option(c("--version"), action = "store_true", default = FALSE, help = "Print the version and exit")
)
args <- parse_args(OptionParser(option_list = option_list))
if (isTRUE(args$version)) { cat(VERSION, "\n"); quit(save = "no", status = 0) }

for (need in c("counts-table", "samplesheet", "gtf-file", "peak-dir",
               "treated-group", "untreated-group", "output-prefix")) {
  if (is.null(args[[need]])) stop("--", need, " is required")
}

# -----------------------------------------------------------------------------
# groups
# -----------------------------------------------------------------------------
samplesheet <- read.csv(args$samplesheet, stringsAsFactors = FALSE)
colnames(samplesheet) <- tolower(colnames(samplesheet))
if (!all(c("group", "replicate") %in% colnames(samplesheet))) {
  stop("the samplesheet needs a group and a replicate column")
}

control_of <- function(g) {
  if (!("control" %in% colnames(samplesheet))) return(NA_character_)
  v <- unique(trimws(samplesheet$control[samplesheet$group == g]))
  v <- v[!is.na(v) & nzchar(v)]
  if (length(v) == 1) v else NA_character_
}

ctrl_treated <- args$`control-treated-group`
ctrl_untreated <- args$`control-untreated-group`
if (is.null(ctrl_treated)) ctrl_treated <- control_of(args$`treated-group`)
if (is.null(ctrl_untreated)) ctrl_untreated <- control_of(args$`untreated-group`)

# A contrast without a control antibody in BOTH conditions cannot be tested. That
# is a fact about the design, not a failure: say so in a file and stop quietly,
# so that the rest of the run goes on.
skip <- function(msg) {
  cat("SKIPPED:", msg, "\n")
  writeLines(c("This contrast was not tested for a change in enrichment over the control antibody.",
               "", msg, "",
               "The test compares target over control antibody between two conditions, so it needs",
               "the control antibody (IgG) in BOTH conditions, each with at least one replicate."),
             paste0(args$`output-prefix`, "_enrichment_interaction_SKIPPED.txt"))
  quit(save = "no", status = 0)
}

if (is.na(ctrl_treated) || is.na(ctrl_untreated)) {
  skip(paste0("No control antibody group could be worked out from the samplesheet for ",
              args$`treated-group`, " or ", args$`untreated-group`, "."))
}
if (identical(ctrl_treated, ctrl_untreated)) {
  skip(paste0("Both conditions share one control group (", ctrl_treated,
              "), so the control antibody does not vary with the treatment."))
}

cells <- list(
  list(group = args$`treated-group`,   antibody = "target",  treatment = "treated"),
  list(group = args$`untreated-group`, antibody = "target",  treatment = "untreated"),
  list(group = ctrl_treated,           antibody = "control", treatment = "treated"),
  list(group = ctrl_untreated,         antibody = "control", treatment = "untreated")
)
if (length(unique(vapply(cells, function(x) x$group, ""))) != 4) {
  skip(paste0("The four groups are not distinct: ",
              paste(vapply(cells, function(x) x$group, ""), collapse = ", "), "."))
}

cat("=== Enrichment interaction ===\n")
for (c0 in cells) cat(sprintf("  %-9s %-9s %s\n", c0$antibody, c0$treatment, c0$group))

samples_of <- function(g) {
  rows <- samplesheet[samplesheet$group == g, ]
  if (nrow(rows) == 0) stop("no samples in the samplesheet for group: ", g)
  if ("id" %in% colnames(rows) && all(!is.na(rows$id) & nzchar(rows$id))) {
    sample_names <- as.character(rows$id)
  } else {
    tech_rep <- ave(seq_len(nrow(rows)), rows$replicate, FUN = seq_along)
    sample_names <- paste0(rows$group, "_R", rows$replicate, "_T", tech_rep)
  }
  data.frame(sample = sample_names, bio_sample = paste0(rows$group, "_R", rows$replicate),
             stringsAsFactors = FALSE)
}

design_df <- do.call(rbind, lapply(cells, function(c0) {
  s <- samples_of(c0$group)
  data.frame(s, group = c0$group, antibody = c0$antibody,
             treatment = c0$treatment, stringsAsFactors = FALSE)
}))

# -----------------------------------------------------------------------------
# counts
# -----------------------------------------------------------------------------
header_cols <- strsplit(readLines(args$`counts-table`, n = 1), "\t")[[1]]
header_cols <- gsub("['\"]", "", header_cols)
# Column names may carry a technical replicate suffix (group_R1_T1), as the
# Python steps of this pipeline also allow.
match_column <- function(sample) {
  hit <- which(header_cols == sample)
  if (length(hit) == 0) {
    hit <- grep(paste0("^", gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", sample), "(_T[0-9]+)?$"),
                header_cols)
  }
  if (length(hit) == 0) NA_integer_ else hit[1]
}
design_df$column <- vapply(design_df$sample, match_column, integer(1))
if (anyNA(design_df$column)) {
  cat("Available columns:", paste(header_cols[-(1:3)], collapse = ", "), "\n")
  stop("these samples have no column in the count table: ",
       paste(design_df$sample[is.na(design_df$column)], collapse = ", "))
}

counts_df <- read.delim(args$`counts-table`, skip = 1)
exclude_rx <- args$`exclude-contigs`
if (!is.null(exclude_rx) && nzchar(exclude_rx)) {
  drop_rows <- grepl(exclude_rx, as.character(counts_df[, 1]), perl = TRUE)
  cat("Excluded contigs (", exclude_rx, "): ", sum(drop_rows), " of ", nrow(counts_df), " peaks\n", sep = "")
  if (all(drop_rows)) stop("--exclude-contigs removed every peak; check the expression")
  counts_df <- counts_df[!drop_rows, , drop = FALSE]
}

read_narrowpeak <- function(sample_name, peak_dir) {
  fp <- file.path(peak_dir, paste0(sample_name, ".macs2_peaks.narrowPeak"))
  if (!file.exists(fp)) { warning("file not found: ", fp); return(NULL) }
  df <- read.delim(fp, header = FALSE, stringsAsFactors = FALSE)
  if (nrow(df) == 0) return(NULL)
  GRanges(seqnames = as.character(df[, 1]), ranges = IRanges(df[, 2] + 1, df[, 3]))
}
read_peak_union <- function(sample_names, peak_dir) {
  pl <- lapply(sample_names, function(x) read_narrowpeak(x, peak_dir))
  pl <- pl[!vapply(pl, is.null, TRUE)]
  if (length(pl) == 0) stop("no narrowPeak files loaded for: ", paste(sample_names, collapse = ", "))
  IRanges::reduce(Reduce(c, pl))
}

# Peaks called by the TARGET antibody in either condition. The control antibody
# does not define the set: it is the denominator, not a peak caller.
target_samples <- design_df$sample[design_df$antibody == "target"]
target_union <- read_peak_union(target_samples, args$`peak-dir`)
cat("Peaks called by the target antibody (union):", length(target_union), "\n")

merged_gr <- GRanges(seqnames = as.character(counts_df[, 1]),
                     ranges = IRanges(counts_df[, 2] + 1, counts_df[, 3]))
keep <- unique(queryHits(findOverlaps(merged_gr, target_union)))
if (length(keep) == 0) stop("no peak of the count table overlaps a called target peak")
counts_df <- counts_df[keep, , drop = FALSE]
cat("Peaks tested:", nrow(counts_df), "\n")

chrom <- as.character(counts_df[, 1]); start <- counts_df[, 2]; end <- counts_df[, 3]
counts_mat <- as.matrix(counts_df[, design_df$column, drop = FALSE])
mode(counts_mat) <- "numeric"
colnames(counts_mat) <- design_df$sample
rownames(counts_mat) <- paste(chrom, start, end, sep = ":")

# Technical libraries from the same biological replicate are summed before
# fitting the model; they are not independent biological replicates.
bio_samples <- unique(design_df$bio_sample)
if (length(bio_samples) < nrow(design_df)) {
  cat("Summing technical libraries into", length(bio_samples), "biological replicates\n")
  counts_mat <- vapply(bio_samples, function(s) {
    rowSums(counts_mat[, design_df$bio_sample == s, drop = FALSE])
  }, numeric(nrow(counts_mat)))
  design_df <- design_df[match(bio_samples, design_df$bio_sample), , drop = FALSE]
  design_df$sample <- bio_samples
  colnames(counts_mat) <- bio_samples
}

# -----------------------------------------------------------------------------
# model
# -----------------------------------------------------------------------------
col_data <- data.frame(
  antibody = factor(design_df$antibody, levels = c("control", "target")),
  treatment = factor(design_df$treatment, levels = c("untreated", "treated")),
  group = design_df$group,
  row.names = design_df$sample
)
n_per_cell <- table(col_data$antibody, col_data$treatment)
print(n_per_cell)
if (any(n_per_cell == 0)) skip("One of the four antibody by treatment cells has no sample.")
if (nrow(col_data) <= 4) {
  skip(paste0("Only ", nrow(col_data), " libraries. The model has four coefficients, so nothing ",
              "is left to estimate the spread from; at least one cell needs a replicate."))
}
if (any(n_per_cell == 1)) {
  cat("WARNING: at least one cell has a single replicate; the spread is carried by the others\n")
}

dds <- DESeqDataSetFromMatrix(countData = round(counts_mat), colData = col_data,
                              design = ~ antibody + treatment + antibody:treatment)
dds <- DESeq(dds)
cat("Coefficients:", paste(resultsNames(dds), collapse = ", "), "\n")
inter_name <- grep("^antibody.*\\.treatment", resultsNames(dds), value = TRUE)
if (length(inter_name) != 1) stop("could not find the interaction coefficient among: ",
                                  paste(resultsNames(dds), collapse = ", "))
res <- results(dds, name = inter_name)

norm_counts <- counts(dds, normalized = TRUE)
cell_mean <- function(ab, tr) {
  s <- rownames(col_data)[col_data$antibody == ab & col_data$treatment == tr]
  rowMeans(norm_counts[, s, drop = FALSE])
}

# -----------------------------------------------------------------------------
# nearest gene (same fields and alias as deseq2_peak_analysis.R)
# -----------------------------------------------------------------------------
get_gene_label <- function(gene_features) {
  mc <- mcols(gene_features)
  out <- rep(NA_character_, length(gene_features))
  for (f in c("gene_name", "gene", "Name", "locus_tag", "gene_id", "ID")) {
    if (!(f %in% colnames(mc))) next
    v <- as.character(mc[[f]])
    fill <- (is.na(out) | out == "") & !is.na(v) & v != ""
    out[fill] <- v[fill]
  }
  out
}

peak_ranges <- GRanges(seqnames = sub("^HSV17$", "HSV", chrom), ranges = IRanges(start + 1, end))
gtf <- rtracklayer::import(args$`gtf-file`)
if (sum(mcols(gtf)$type == "gene") == 0) {
  exons <- gtf[mcols(gtf)$type == "exon"]
  if (length(exons) == 0) stop("no gene or exon features in the GTF")
  gene_features <- exons[!duplicated(as.data.frame(mcols(exons))$gene_id)]
} else {
  gene_features <- gtf[mcols(gtf)$type == "gene"]
}
gene_label <- get_gene_label(gene_features)
nearest_idx <- GenomicRanges::nearest(peak_ranges, gene_features)
nearest_gene <- rep(NA_character_, length(peak_ranges))
nearest_distance <- rep(NA_integer_, length(peak_ranges))
ok <- !is.na(nearest_idx)
if (any(ok)) {
  nearest_gene[ok] <- gene_label[nearest_idx[ok]]
  nearest_distance[ok] <- GenomicRanges::distance(peak_ranges[ok], gene_features[nearest_idx[ok]])
}

# -----------------------------------------------------------------------------
# output
# -----------------------------------------------------------------------------
ctrl_total <- rowSums(counts_mat[, design_df$sample[design_df$antibody == "control"], drop = FALSE])
out <- data.frame(
  peak_id = rownames(counts_mat), chrom = chrom, start = start, end = end,
  nearest_gene = nearest_gene, nearest_gene_distance = nearest_distance,
  display_label = ifelse(is.na(nearest_gene) | nearest_gene == "", rownames(counts_mat), nearest_gene),
  log2FoldChange = res$log2FoldChange, lfcSE = res$lfcSE, stat = res$stat,
  pvalue = res$pvalue, padj = res$padj,
  target_treated = signif(cell_mean("target", "treated"), 5),
  target_untreated = signif(cell_mean("target", "untreated"), 5),
  control_treated = signif(cell_mean("control", "treated"), 5),
  control_untreated = signif(cell_mean("control", "untreated"), 5),
  control_antibody_reads = ctrl_total,
  control_antibody_reads_ok = ifelse(ctrl_total >= args$`min-control-count`, "yes", "no"),
  stringsAsFactors = FALSE
)
out <- out[order(out$padj, -abs(out$log2FoldChange), na.last = TRUE), ]
write.csv(out, paste0(args$`output-prefix`, "_enrichment_interaction.csv"), row.names = FALSE)

sig <- out[!is.na(out$padj) & out$padj < args$padj, ]
write.csv(sig, paste0(args$`output-prefix`, "_enrichment_interaction_significant.csv"), row.names = FALSE)

main_ab <- results(dds, name = grep("^antibody_", resultsNames(dds), value = TRUE)[1])
main_tr <- results(dds, name = grep("^treatment_", resultsNames(dds), value = TRUE)[1])
summary_rows <- rbind(
  data.frame(quantity = "peaks tested", value = as.character(nrow(out))),
  data.frame(quantity = "peaks with a usable control", value = as.character(sum(out$control_antibody_reads_ok == "yes"))),
  data.frame(quantity = paste0("significant at padj < ", args$padj), value = as.character(nrow(sig))),
  data.frame(quantity = "  of which enrichment UP in the treated condition", value = as.character(sum(sig$log2FoldChange > 0))),
  data.frame(quantity = "  of which enrichment DOWN in the treated condition", value = as.character(sum(sig$log2FoldChange < 0))),
  data.frame(quantity = "median interaction log2 fold change", value = sprintf("%.3f", median(out$log2FoldChange, na.rm = TRUE))),
  data.frame(quantity = "median target over control antibody (untreated)", value = sprintf("%.3f", median(main_ab$log2FoldChange, na.rm = TRUE))),
  data.frame(quantity = "median treated over untreated (control antibody)", value = sprintf("%.3f", median(main_tr$log2FoldChange, na.rm = TRUE))),
  data.frame(quantity = "median control-antibody reads per peak", value = sprintf("%.0f", median(out$control_antibody_reads))),
  data.frame(quantity = "note", value = "internal normalisation: a shift shared by every peak is absorbed and cannot be seen here")
)
if (median(out$control_antibody_reads) < 20) {
  summary_rows <- rbind(summary_rows, data.frame(
    quantity = "WARNING",
    value = paste0("the control antibody carries few reads at these peaks (median ",
                   sprintf("%.0f", median(out$control_antibody_reads)),
                   " across all control libraries); a peak that is not significant may be untestable rather than unchanged")))
}
write.table(summary_rows, paste0(args$`output-prefix`, "_enrichment_interaction_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n"); print(summary_rows, right = FALSE)

ma_font <- ""
for (f in c("Calibri", "Carlito")) {
  if (f %in% names(pdfFonts())) { ma_font <- f; break }
}

draw_ma <- function() {
  keep_p <- !is.na(out$log2FoldChange)
  base_mean <- pmax(rowMeans(cbind(out$target_treated, out$target_untreated,
                                   out$control_treated, out$control_untreated)), 0.1)
  is_sig <- !is.na(out$padj) & out$padj < args$padj
  par(mar = c(4.6, 4.6, 3.0, 1.2), family = ma_font, cex = 1.0, cex.axis = 1.0, cex.lab = 1.0)
  plot(base_mean[keep_p], out$log2FoldChange[keep_p], log = "x", pch = 16, cex = 0.45,
       col = ifelse(is_sig[keep_p], TARGET_COLOUR, "#C8C8C8"),
       xlab = "Mean normalised reads at the peak",
       ylab = "log2 change in enrichment over the control antibody",
       main = "", col.axis = INK, col.lab = INK, bty = "n")
  abline(h = 0, col = CONTROL_COLOUR, lwd = 2)
  title(main = paste0(args$`treated-group`, " against ", args$`untreated-group`,
                      ", each over its own control antibody"),
        adj = 0, font.main = 1, col.main = INK, cex.main = 1.0)
  mtext(paste0(sum(is_sig), " of ", nrow(out), " peaks at padj < ", args$padj,
               ". Above 0: enrichment higher in ", args$`treated-group`, "."),
        side = 3, adj = 0, line = 0.2, col = MUTED, cex = 0.95)
}

pdf(paste0(args$`output-prefix`, "_enrichment_interaction_ma_plot.pdf"), width = 7.5, height = 5.6,
    pointsize = 12, useDingbats = FALSE)
draw_ma(); invisible(dev.off())
png(paste0(args$`output-prefix`, "_enrichment_interaction_ma_plot.png"), width = 7.5, height = 5.6,
    units = "in", res = 200, pointsize = 12)
draw_ma(); invisible(dev.off())

cat("\nDone. Interaction coefficient:", inter_name, "\n")
