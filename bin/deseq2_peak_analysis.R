#!/usr/bin/env Rscript

# DESeq2 Peak Differential Abundance Analysis
# For use in Nextflow pipeline
# Requires: DESeq2, GenomicRanges, tidyverse, rtracklayer, optparse

# Attempt to install system dependencies if running in container with apt
system_cmd <- "apt-get update -qq && apt-get install -y -qq libcurl4-openssl-dev libxml2-dev libssl-dev zlib1g-dev 2>/dev/null || true"
system(system_cmd)

# Create a writable temporary library directory for package installation
tmplib <- file.path(tempdir(), "r_packages")
if (!dir.exists(tmplib)) {
    dir.create(tmplib, recursive = TRUE, showWarnings = FALSE)
}
# Set environment variables to force installation to temp library
Sys.setenv(R_LIBS_USER = tmplib)
Sys.setenv(R_LIBS = tmplib)

# Prepend temp library to library search path
.libPaths(c(tmplib, .libPaths()))

cat("R library paths:\n")
for (path in .libPaths()) cat("  ", path, "\n")
cat("Temp library directory:", tmplib, "\n\n")

# Auto-install missing packages from Bioconductor or CRAN
required_packages <- c("DESeq2", "tidyverse", "GenomicRanges", "rtracklayer", "optparse")

for (pkg in required_packages) {
    if (!require(pkg, quietly = TRUE, character.only = TRUE)) {
        cat("Installing missing package:", pkg, "\n")
        tryCatch({
            if (pkg %in% c("DESeq2", "GenomicRanges", "rtracklayer")) {
                # Load BiocManager first
                if (!require("BiocManager", quietly = TRUE, character.only = TRUE)) {
                    install.packages("BiocManager", lib = tmplib, repos = "http://cran.r-project.org", quiet = TRUE)
                    library(BiocManager)
                }
                # Use BiocManager with explicit library path
                BiocManager::install(pkg, site_repository = NULL, ask = FALSE, update = FALSE, 
                                   lib = tmplib, force = TRUE, quiet = TRUE)
            } else {
                install.packages(pkg, lib = tmplib, repos = "http://cran.r-project.org", quiet = TRUE)
            }
            cat("Successfully installed:", pkg, "\n")
        }, error = function(e) {
            cat("ERROR installing", pkg, ":", conditionMessage(e), "\n")
            stop("Failed to install required package: ", pkg)
        })
    }
}

suppressPackageStartupMessages({
    library(DESeq2)
    library(tidyverse)
    library(GenomicRanges)
    library(rtracklayer)
    library(optparse)
})

# Parse command-line arguments
option_list <- list(
  make_option(c("--counts-table"), type = "character", help = "Path to merged peaks count table"),
  make_option(c("--peak-dir"), type = "character", help = "Path to directory with narrowPeak files"),
  make_option(c("--gtf-file"), type = "character", help = "Path to GTF annotation file"),
  make_option(c("--samplesheet"), type = "character", help = "Path to samplesheet CSV file"),
  make_option(c("--treatment-group"), type = "character", help = "Treatment group name from samplesheet"),
  make_option(c("--control-group"), type = "character", help = "Control group name from samplesheet"),
  make_option(c("--output-prefix"), type = "character", help = "Prefix for output files"),
  make_option(c("--exclude-contigs"), type = "character", default = NULL,
              help = "Optional regular expression; peaks on matching contigs are left out before testing (unplaced scaffolds, chrM)."),
  make_option(c("--spikein-table"), type = "character", default = NULL,
              help = "Optional TSV, no header: sample<TAB>spike-in aligned reads. Adds a second analysis with spike-in size factors.")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

# Read samplesheet to find samples in each group
samplesheet <- read.csv(args$samplesheet, stringsAsFactors = FALSE)
colnames(samplesheet) <- tolower(colnames(samplesheet))

treatment_rows <- samplesheet[samplesheet$group == args$`treatment-group`, ]
control_rows <- samplesheet[samplesheet$group == args$`control-group`, ]

if (nrow(treatment_rows) == 0) {
  stop(paste("No samples found for treatment group:", args$`treatment-group`))
}
if (nrow(control_rows) == 0) {
  stop(paste("No samples found for control group:", args$`control-group`))
}

# Create sample IDs: groupname_R{replicate}
treatment_samples <- paste0(treatment_rows$group, "_R", treatment_rows$replicate)
control_samples <- paste0(control_rows$group, "_R", control_rows$replicate)

cat("Treatment samples found:", paste(treatment_samples, collapse=", "), "\n")
cat("Control samples found:", paste(control_samples, collapse=", "), "\n")

# Read all_samples.tab header to find column indices
counts_header <- readLines(args$`counts-table`, n = 1)
header_cols <- strsplit(counts_header, "\t")[[1]]
header_cols <- gsub("'", "", header_cols) # remove single quotes added by deeptools
header_cols <- gsub("\"", "", header_cols) # remove double quotes just in case

# Find column indices for our samples (columns 1-3 are chr, start, end)
treatment_indices <- which(header_cols %in% treatment_samples)
control_indices <- which(header_cols %in% control_samples)

if (length(treatment_indices) == 0) {
  cat("Available columns:", paste(header_cols[4:min(10, length(header_cols))], collapse=", "), "...\n")
  stop(paste("Could not find columns for treatment samples:", paste(treatment_samples, collapse=", ")))
}
if (length(control_indices) == 0) {
  cat("Available columns:", paste(header_cols[4:min(10, length(header_cols))], collapse=", "), "...\n")
  stop(paste("Could not find columns for control samples:", paste(control_samples, collapse=", ")))
}

cat("Treatment column indices:", paste(treatment_indices, collapse=", "), "\n")
cat("Control column indices:", paste(control_indices, collapse=", "), "\n")

# Read narrowPeak files
read_narrowpeak <- function(sample_name, peak_dir) {
  file_path <- file.path(peak_dir, paste0(sample_name, ".macs2_peaks.narrowPeak"))
  if (!file.exists(file_path)) {
    warning(paste("File not found:", file_path))
    return(NULL)
  }
  df <- read.delim(file_path, header = FALSE, stringsAsFactors = FALSE)
  GRanges(seqnames = df[, 1], ranges = IRanges(df[, 2] + 1, df[, 3]))
}

# Read peak union for a set of samples
read_peak_union <- function(sample_names, peak_dir) {
  peak_list <- lapply(sample_names, function(x) read_narrowpeak(x, peak_dir))
  peak_list <- peak_list[!sapply(peak_list, is.null)]
  if (length(peak_list) == 0) {
    stop(paste("No narrowPeak files were loaded for:", paste(sample_names, collapse=", ")))
  }
  IRanges::reduce(Reduce(c, peak_list))
}

# Get gene label from annotation features.
# v1.1 (2026-12-01, Katharina E. Hayer, co-created with Claude): a GTF (GENCODE,
# Ensembl, UCSC) stores the symbol in gene_name and the identifier in gene_id; only
# GFF3 files use gene / Name / locus_tag / ID. Before this change only the GFF3
# fields were read, so nearest_gene was NA for every peak with a GTF annotation.
# The first field that has a value wins, per feature.
get_gene_label <- function(gene_features) {
  mc <- mcols(gene_features)
  fields <- c("gene_name", "gene", "Name", "locus_tag", "gene_id", "ID")
  gene_label <- rep(NA_character_, length(gene_features))
  for (f in fields) {
    if (!(f %in% colnames(mc))) next
    v <- as.character(mc[[f]])
    fill <- (is.na(gene_label) | gene_label == "") & !is.na(v) & v != ""
    gene_label[fill] <- v[fill]
  }
  if (all(is.na(gene_label))) {
    cat("WARNING: none of", paste(fields, collapse = ", "),
        "found in the annotation; nearest_gene will be NA\n")
  }
  gene_label
}

# Annotate peaks with nearest genes
annotate_peaks_with_genes <- function(res_df, chrom_filt, start_filt, end_filt, peak_ids, gtf_file) {
  peak_ranges <- GRanges(
    seqnames = sub("^HSV17$", "HSV", as.character(chrom_filt)),
    ranges = IRanges(start_filt + 1, end_filt),
    peak_id = peak_ids
  )

  gtf <- rtracklayer::import(gtf_file)
  
  # If no "gene" type entries exist, use exons and group by gene_id
  if (sum(mcols(gtf)$type == "gene") == 0) {
    cat("No 'gene' type features found. Using exons grouped by gene_id...\n")
    exons <- gtf[mcols(gtf)$type == "exon"]
    
    if (length(exons) == 0) {
      stop("No exon features found in GTF file")
    }
    
    # Extract gene_id and gene_name from exons
    exon_metadata <- as.data.frame(mcols(exons))
    
    # Get unique genes by taking first exon per gene_id
    unique_gene_ids <- !duplicated(exon_metadata$gene_id)
    gene_features <- exons[unique_gene_ids]
    
    gene_label <- get_gene_label(gene_features)
  } else {
    # Original behavior if gene entries exist
    gene_features <- gtf[mcols(gtf)$type == "gene"]
    gene_label <- get_gene_label(gene_features)
  }

  nearest_gene_idx <- GenomicRanges::nearest(peak_ranges, gene_features)
  
  # Handle NAs (peaks on contigs with no genes)
  nearest_gene <- rep(NA_character_, length(peak_ranges))
  nearest_distance <- rep(NA_integer_, length(peak_ranges))
  
  valid_idx <- !is.na(nearest_gene_idx)
  
  if (any(valid_idx)) {
    nearest_gene[valid_idx] <- gene_label[nearest_gene_idx[valid_idx]]
    nearest_distance[valid_idx] <- GenomicRanges::distance(peak_ranges[valid_idx], gene_features[nearest_gene_idx[valid_idx]])
  }

  res_df$chrom <- chrom_filt
  res_df$start <- start_filt
  res_df$end <- end_filt
  res_df$nearest_gene <- nearest_gene
  res_df$nearest_gene_distance <- nearest_distance
  res_df$display_label <- ifelse(is.na(res_df$nearest_gene) | res_df$nearest_gene == "", res_df$peak_id, res_df$nearest_gene)

  res_df[, c(
    "peak_id", "chrom", "start", "end", "nearest_gene", "nearest_gene_distance",
    "display_label", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"
  )]
}

# Write bedGraph for significant peaks
write_significant_bedgraph <- function(res_df, prefix) {
  sig_df <- res_df[!is.na(res_df$pvalue) & res_df$pvalue < 0.05, ]
  bedgraph_file <- paste0(prefix, "_significant_log2fc.bedGraph")
  if (nrow(sig_df) == 0) {
    file.create(bedgraph_file)
    return(invisible(bedgraph_file))
  }

  bedgraph_df <- data.frame(
    chrom = sig_df$chrom,
    start = pmax(sig_df$start - 1, 0),
    end = sig_df$end,
    log2FoldChange = sig_df$log2FoldChange
  )
  write.table(
    bedgraph_df,
    file = bedgraph_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  invisible(bedgraph_file)
}

# Main analysis
cat("\n=== Running DESeq2 Peak Analysis ===\n")
cat("Treatment:", args$`treatment-group`, "\n")
cat("Control:", args$`control-group`, "\n")

# Read peak unions
treatment_union <- read_peak_union(treatment_samples, args$`peak-dir`)
control_union <- read_peak_union(control_samples, args$`peak-dir`)

cat(args$`treatment-group`, "union peaks:", length(treatment_union), "\n")
cat(args$`control-group`, "union peaks:", length(control_union), "\n")

final_peaks <- IRanges::reduce(c(treatment_union, control_union))
cat("Peaks in either group (union):", length(final_peaks), "\n")

# Load count table
counts_df <- read.delim(args$`counts-table`, skip = 1, header = FALSE)
# v1.1 (2026-12-01): leave out peaks on contigs matching --exclude-contigs.
# Unplaced and alternate scaffolds collect multi-mapping reads and produced the
# strongest "significant" peaks in a real contrast; they are not interpretable.
exclude_rx <- args$`exclude-contigs`
if (!is.null(exclude_rx) && nzchar(exclude_rx)) {
  drop_rows <- grepl(exclude_rx, as.character(counts_df[, 1]), perl = TRUE)
  cat("Excluded contigs (", exclude_rx, "): ", sum(drop_rows), " of ", nrow(counts_df),
      " peaks on ", length(unique(counts_df[drop_rows, 1])), " contigs\n", sep = "")
  if (all(drop_rows)) stop("--exclude-contigs removed every peak; check the expression")
  writeLines(
    c("contig\tpeaks_excluded",
      if (any(drop_rows)) {
        tab <- sort(table(as.character(counts_df[drop_rows, 1])), decreasing = TRUE)
        paste(names(tab), as.integer(tab), sep = "\t")
      }),
    paste0(args$`output-prefix`, "_excluded_contigs.tsv")
  )
  counts_df <- counts_df[!drop_rows, , drop = FALSE]
}
chrom <- counts_df[, 1]
start <- counts_df[, 2]
end <- counts_df[, 3]
merged_gr <- GRanges(seqnames = as.character(chrom), ranges = IRanges(start + 1, end))

# Find overlapping peaks
overlaps <- findOverlaps(merged_gr, final_peaks)
keep_indices <- unique(queryHits(overlaps))
cat("Peaks from merged table matching consensus:", length(keep_indices), "\n")

counts_df_filtered <- counts_df[keep_indices, ]
chrom_filt <- counts_df_filtered[, 1]
start_filt <- counts_df_filtered[, 2]
end_filt <- counts_df_filtered[, 3]

# Extract counts for treatment and control samples
all_samples <- c(treatment_samples, control_samples)
all_indices <- c(treatment_indices, control_indices)

counts_subset <- as.data.frame(apply(counts_df_filtered[, all_indices], 2, as.integer))
colnames(counts_subset) <- all_samples
peak_ids <- paste(chrom_filt, start_filt, end_filt, sep = ":")
rownames(counts_subset) <- peak_ids
cat("Final peaks in DESeq2 analysis:", nrow(counts_subset), "\n")

# Create metadata
sample_metadata <- data.frame(
  sample = colnames(counts_subset),
  condition = c(
    rep(args$`treatment-group`, length(treatment_samples)),
    rep(args$`control-group`, length(control_samples))
  ),
  row.names = colnames(counts_subset)
)

# Run DESeq2
dds <- DESeqDataSetFromMatrix(
  countData = round(counts_subset),
  colData = sample_metadata,
  design = ~ condition
)
dds$condition <- relevel(dds$condition, ref = args$`control-group`)

cat("Running DESeq2 analysis...\n")
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", args$`treatment-group`, args$`control-group`))

# Process results
res_df <- as.data.frame(res)
res_df$peak_id <- rownames(res_df)
res_df <- annotate_peaks_with_genes(res_df, chrom_filt, start_filt, end_filt, peak_ids, args$`gtf-file`)

# Write outputs
prefix <- args$`output-prefix`
write.csv(res_df, file = paste0(prefix, "_results.csv"), row.names = FALSE)

res_sig <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05, ]
write.csv(res_sig, file = paste0(prefix, "_significant.csv"), row.names = FALSE)

write_significant_bedgraph(res_df, prefix)

# Generate plots (both PDF and PNG for faster web display)

# MA Plot
pdf(paste0(prefix, "_ma_plot.pdf"), width = 8, height = 6)
plotMA(res, ylim = c(-3, 3))
dev.off()

png(paste0(prefix, "_ma_plot.png"), width = 800, height = 600, res = 100)
plotMA(res, ylim = c(-3, 3))
dev.off()

# Volcano Plot
pdf(paste0(prefix, "_volcano_plot.pdf"), width = 8, height = 6)
volcano_y <- -log10(res_df$pvalue + 1e-300)
plot(
  res_df$log2FoldChange,
  volcano_y,
  main = paste0("Volcano Plot: ", args$`treatment-group`, " vs ", args$`control-group`),
  xlab = "log2 Fold Change",
  ylab = "-log10(p-value)",
  pch = 19,
  cex = 0.7,
  col = ifelse(!is.na(res_df$padj) & res_df$padj < 0.05, "red", "black")
)
abline(v = c(-1, 1), h = -log10(0.05), lty = 2, col = "blue")

positive_df <- res_df[res_df$log2FoldChange > 0 & !is.na(res_df$pvalue), ]
positive_df <- positive_df[order(positive_df$pvalue), ]
positive_df <- head(positive_df, min(5, nrow(positive_df)))

negative_df <- res_df[res_df$log2FoldChange < 0 & !is.na(res_df$pvalue), ]
negative_df <- negative_df[order(negative_df$pvalue), ]
negative_df <- head(negative_df, min(5, nrow(negative_df)))

label_df <- unique(rbind(positive_df, negative_df))
if (nrow(label_df) > 0) {
  for (i in seq_len(nrow(label_df))) {
    point_x <- label_df$log2FoldChange[i]
    point_y <- -log10(label_df$pvalue[i] + 1e-300)
    point_label <- paste0(label_df$display_label[i], "\n", label_df$peak_id[i])
    text(
      point_x,
      point_y,
      labels = point_label,
      pos = ifelse(point_x >= 0, 4, 2),
      cex = 0.65,
      offset = 0.4
    )
  }
}

legend("topright", legend = "padj < 0.05", col = "red", pch = 19, bty = "n")
dev.off()

# Generate PNG version of volcano plot
png(paste0(prefix, "_volcano_plot.png"), width = 800, height = 600, res = 100)
volcano_y <- -log10(res_df$pvalue + 1e-300)
plot(
  res_df$log2FoldChange,
  volcano_y,
  main = paste0("Volcano Plot: ", args$`treatment-group`, " vs ", args$`control-group`),
  xlab = "log2 Fold Change",
  ylab = "-log10(p-value)",
  pch = 19,
  cex = 0.7,
  col = ifelse(!is.na(res_df$padj) & res_df$padj < 0.05, "red", "black")
)
abline(v = c(-1, 1), h = -log10(0.05), lty = 2, col = "blue")

if (nrow(label_df) > 0) {
  for (i in seq_len(nrow(label_df))) {
    point_x <- label_df$log2FoldChange[i]
    point_y <- -log10(label_df$pvalue[i] + 1e-300)
    point_label <- paste0(label_df$display_label[i], "\n", label_df$peak_id[i])
    text(
      point_x,
      point_y,
      labels = point_label,
      pos = ifelse(point_x >= 0, 4, 2),
      cex = 0.65,
      offset = 0.4
    )
  }
}

legend("topright", legend = "padj < 0.05", col = "red", pch = 19, bty = "n")
dev.off()

# Print summary
cat("\n=== DESeq2 Summary ===\n")
cat("Total peaks analyzed:", nrow(res_df), "\n")
cat("Significant peaks (padj < 0.05):", nrow(res_sig), "\n")
cat("Upregulated in", args$`treatment-group`, "(log2FC > 0):", sum(res_df$log2FoldChange > 0 & res_df$padj < 0.05, na.rm = TRUE), "\n")
cat("Downregulated in", args$`treatment-group`, "(log2FC < 0):", sum(res_df$log2FoldChange < 0 & res_df$padj < 0.05, na.rm = TRUE), "\n")
cat("Results saved with prefix:", prefix, "\n\n")

# =============================================================================
# Second analysis: spike-in size factors
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.0.0  |  Date: 2026-12-01
#
# Why it exists. DESeq() above estimates size factors by median-of-ratios,
# which assumes most peaks do not change and rescales every sample so the
# typical peak has a fold change of zero. A treatment that moves ALL peaks the
# same way is therefore normalised away, and "nothing significant" cannot tell
# "no change" from "everything changed together".
#
# Spike-in size factors come from reads on the spike-in genome instead:
#     size factor = spike-in reads / geometric mean of spike-in reads
# so a sample with fewer spike-in reads for its depth is scaled UP. That is
# the same direction as the pipeline's bigWig spike-in factor (C / spike-in
# reads). It does not use target-genome totals, so viral load does not enter.
#
# What it assumes: the same amount of spike-in DNA reached every reaction and
# the same number of cells went in. If either is false the global shift below
# is an artefact of that, and the median-of-ratios result is the safer one.
#
# This block only ADDS files. The results written above are not touched. If
# it fails, it says so loudly and leaves <prefix>_spikein_FAILED.txt, so the
# first analysis is never lost to a problem in the second.
# =============================================================================
run_spikein_analysis <- function() {
  spike_tab <- read.delim(args$`spikein-table`, header = FALSE, stringsAsFactors = FALSE)
  if (ncol(spike_tab) < 2) {
    stop("spike-in table needs two tab-separated columns: sample, spike-in reads")
  }
  colnames(spike_tab)[1:2] <- c("sample", "spikein_reads")
  spike_tab$spikein_reads <- suppressWarnings(as.numeric(spike_tab$spikein_reads))

  # Take the sample of each count column from the count-table header itself.
  # colnames(counts_subset) are assigned in samplesheet order, which need not
  # be the header order within a group; a spike-in count attached to the wrong
  # replicate would be a silent error.
  true_names <- header_cols[all_indices]
  spike <- spike_tab$spikein_reads[match(true_names, spike_tab$sample)]
  if (any(is.na(spike)) || any(spike <= 0)) {
    stop(paste0(
      "no usable spike-in read count for: ",
      paste(true_names[is.na(spike) | spike <= 0], collapse = ", ")
    ))
  }

  sf_spike <- spike / exp(mean(log(spike)))
  sf_median <- as.numeric(sizeFactors(dds))
  conditions <- as.character(sample_metadata$condition)

  dds_spike <- DESeqDataSetFromMatrix(
    countData = round(counts_subset),
    colData = sample_metadata,
    design = ~ condition
  )
  dds_spike$condition <- relevel(dds_spike$condition, ref = args$`control-group`)
  sizeFactors(dds_spike) <- sf_spike
  cat("\nRunning DESeq2 with spike-in size factors...\n")
  dds_spike <- DESeq(dds_spike)
  res_spike <- results(
    dds_spike,
    contrast = c("condition", args$`treatment-group`, args$`control-group`)
  )

  res_spike_df <- as.data.frame(res_spike)
  res_spike_df$peak_id <- rownames(res_spike_df)
  res_spike_df <- annotate_peaks_with_genes(
    res_spike_df, chrom_filt, start_filt, end_filt, peak_ids, args$`gtf-file`
  )
  write.csv(res_spike_df, file = paste0(prefix, "_results_spikein.csv"), row.names = FALSE)
  res_spike_sig <- res_spike_df[!is.na(res_spike_df$padj) & res_spike_df$padj < 0.05, ]
  write.csv(res_spike_sig, file = paste0(prefix, "_significant_spikein.csv"), row.names = FALSE)

  # ---- per-sample table ------------------------------------------------------
  counts_in_peaks <- as.numeric(colSums(round(counts_subset)))
  sf_table <- data.frame(
    sample = true_names,
    condition = conditions,
    spikein_reads = spike,
    size_factor_spikein = signif(sf_spike, 5),
    size_factor_median_ratio = signif(sf_median, 5),
    counts_in_peaks = counts_in_peaks,
    counts_in_peaks_per_1000_spikein = signif(1000 * counts_in_peaks / spike, 5),
    stringsAsFactors = FALSE
  )
  write.table(sf_table, file = paste0(prefix, "_size_factors.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # ---- global shift ------------------------------------------------------------
  # The two analyses differ by one constant per contrast: the log2 ratio of
  # (treatment / control) size factors under each scheme. offset_expected is
  # that constant computed from the size factors alone; the difference between
  # the two median log2 fold changes should match it closely. If it does not,
  # something other than normalisation differs between the runs.
  geo <- function(x) exp(mean(log(x)))
  is_trt <- conditions == args$`treatment-group`
  offset_expected <- log2(geo(sf_median[is_trt]) / geo(sf_median[!is_trt])) -
    log2(geo(sf_spike[is_trt]) / geo(sf_spike[!is_trt]))

  describe <- function(df, label) {
    lfc <- df$log2FoldChange[!is.na(df$log2FoldChange)]
    data.frame(
      normalisation = label,
      peaks_tested = length(lfc),
      median_log2FC = signif(stats::median(lfc), 4),
      pct_peaks_log2FC_below_0 = round(100 * mean(lfc < 0), 1),
      significant_up = sum(df$log2FoldChange > 0 & df$padj < 0.05, na.rm = TRUE),
      significant_down = sum(df$log2FoldChange < 0 & df$padj < 0.05, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
  shift <- rbind(describe(res_df, "median_ratio"), describe(res_spike_df, "spikein"))
  shift$treatment <- args$`treatment-group`
  shift$control <- args$`control-group`
  shift$log2_offset_expected_from_size_factors <- signif(offset_expected, 4)
  shift$log2_offset_observed <- signif(
    shift$median_log2FC[shift$normalisation == "spikein"] -
      shift$median_log2FC[shift$normalisation == "median_ratio"], 4
  )
  write.table(shift, file = paste0(prefix, "_global_shift.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # ---- MA plot, with the median fold change marked -----------------------------
  med_spike <- shift$median_log2FC[shift$normalisation == "spikein"]
  draw_ma <- function() {
    plotMA(res_spike, ylim = c(-4, 4),
           main = paste0(args$`treatment-group`, " vs ", args$`control-group`,
                         " - spike-in size factors"))
    abline(h = med_spike, col = "blue", lty = 2, lwd = 2)
    legend("topright", bty = "n", lty = 2, lwd = 2, col = "blue",
           legend = paste0("median log2FC = ", med_spike))
  }
  pdf(paste0(prefix, "_ma_plot_spikein.pdf"), width = 8, height = 6)
  draw_ma()
  dev.off()
  png(paste0(prefix, "_ma_plot_spikein.png"), width = 800, height = 600, res = 100)
  draw_ma()
  dev.off()

  cat("\n=== Spike-in size factors ===\n")
  print(sf_table, row.names = FALSE)
  cat("\n=== Global shift ===\n")
  print(shift, row.names = FALSE)
  cat("\nRead median_log2FC under 'spikein'. Near 0: no global change. Clearly below or\n")
  cat("above 0 with most peaks on one side: a global change, IF the spike-in assumptions hold.\n")
  invisible(TRUE)
}

if (!is.null(args$`spikein-table`) && nzchar(args$`spikein-table`)) {
  if (!file.exists(args$`spikein-table`)) {
    stop(paste("spike-in table not found:", args$`spikein-table`))
  }
  tryCatch(
    run_spikein_analysis(),
    error = function(e) {
      msg <- conditionMessage(e)
      while (grDevices::dev.cur() > 1) grDevices::dev.off()
      cat("\n**********************************************************************\n")
      cat("SPIKE-IN ANALYSIS FAILED:", msg, "\n")
      cat("The median-of-ratios results above are complete and unaffected.\n")
      cat("**********************************************************************\n")
      writeLines(
        c("The spike-in size-factor analysis failed. The other results in this folder are unaffected.",
          paste("Error:", msg)),
        paste0(prefix, "_spikein_FAILED.txt")
      )
    }
  )
}
