#!/usr/bin/env Rscript
# ==============================================================================
# 07_wgcna.R
# Purpose : Coexpression network (WGCNA) and enrichment of differential methylation in its modules and hubs.
# Paper   : Fig. 9, Fig. S13 (file by file in README.md).
# Input   : Tables and objects written by 01_genome_toolkit, 02_landscape, 03_promoters, 05_differential.
#           Cluster files: the 4 lines marked "cluster path" below.
# Output  : 07_wgcna/data (tables), 07_wgcna/objects (cached R objects), 07_wgcna/figures/main and
#           figures/supplementary (only the figure files the manuscript includes).
# Run     : sbatch 07_wgcna/jobs/07_wgcna.slurm from the repository root; bash run_all.slurm runs all steps
#           in order.
# Needs   : R 4.4.1 with bsseq, clusterProfiler, data.table, DESeq2, GenomicRanges, ggplot2, ggrepel,
#           patchwork, RSQLite, svglite, WGCNA. Versions as last run are in software_versions/.
# ==============================================================================
# Question: do the methylation changes of tail regeneration (DMPs and DMRs from 05_differential) follow
# the architecture of the coexpression network (modules and hubs) rather than individual loci?
#
# Sections
#   0a      Setup: seed, packages, threads
#   0b      Paths and output directories
#   0c      Shared style and figure savers
#   1       Sample map from file names
#   2       Counts, gene universe, low-count filter, VST
#   3       Sample clustering and outlier removal
#   3b      Variance filter sweep
#   4       Soft-threshold power
#   5       Modules (network cached in objects/wgcna.rds)
#   6       Module DMP enrichment (Fisher)
#   6b      Module DMP enrichment stratified by gene length; fig7a_module_dmp_fisher
#   6c      Module DMP enrichment stratified by baseline methylation and by movable CpGs
#   6d      Module DMP enrichment split by direction
#   6e      Expression breadth vs gene-body methylation
#   6f      Unadjusted vs length-adjusted module test
#   6b-DMR  Module DMR enrichment (Fisher)
#   6c-HCP  Module HCP-gene enrichment (Fisher); selection of the enriched modules
#   7       GO and KEGG enrichment of the enriched modules; fig7b_module_go_enrichment
#   8       Eigengene scores, tail control vs amputated; fig7c_eigengene_scores_tail
#   9       Module-trait heatmap
#   10      Module sizes
#   11      Module membership (kME) and hub genes
#   11b     Hub genes vs DMP and DMR carriage
#   11c     Hub DMRs: methylation change vs expression change
#   11e     Transcription factor content of the hubs
#   12      GO enrichment for all modules
#   end     Reproducibility: record the exact package versions this run used
#
# Method notes
#   Network: signed WGCNA network learned on all recognised libraries (44; 40 after outlier removal),
#     because robust modules need many samples. The count set has no intestine libraries. The regeneration
#     readout (section 8) uses tail control vs amputated only.
#   Seed: 20260426.
#   Gene universe: the genes in 01_genome_toolkit/objects/gff_chrmt.rds (chr1-31 plus the mitochondrial
#     scaffold), so no chromosome filter is applied here.
#   Variance filter: chosen by a sweep (section 3b). The largest variance quantile whose best
#     soft-threshold fit still meets the scale-free criterion (R^2 >= 0.85 at power <= 20) is used.
#   Module tests: the interpreted test is the unadjusted two-sided Fisher's exact test (section 6). The
#     Cochran-Mantel-Haenszel stratifications (sections 6b and 6c) are sensitivity analyses. The enriched
#     modules used in sections 7 and 8 have FDR < 0.05 and OR > 1 in the unadjusted test.
#   GO and KEGG: D. laeve has no OrgDb, so terms come from the STRING version 12 enrichment-terms file.
#   Cluster files: HTSeq gene counts (EviAnn annotation), STRING enrichment terms, JASPAR2024 sqlite (TF
#     names only, section 11e) and eggNOG-mapper annotations.
#   Statistical tests: each test is named in a "# STAT TEST:" comment at the call.
#   Log tags: sections 6b-DMR and 6c-HCP print the tags [6b] and [6c].

# ---- 0a. Setup: seed, packages, threads --------------------------------------
# bsseq, patchwork and RSQLite are attached where first used; clusterProfiler, ggrepel and svglite are
# called with `::`. The full environment is written to sessionInfo_07_wgcna.txt at the end of the run.
set.seed(20260426)                      # fixed seed for the run
suppressPackageStartupMessages({
  library(data.table); library(DESeq2); library(WGCNA)
  library(GenomicRanges); library(ggplot2)
})
options(stringsAsFactors = FALSE)
# Use every CPU that SLURM allocates; 4 threads when SLURM_CPUS_PER_TASK is not set.
enableWGCNAThreads(nThreads = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")))

# ---- 0b. Paths and output directories ----------------------------------------
PIPE   <- Sys.getenv("METH_PIPE"); stopifnot("set METH_PIPE to the repository root" = nzchar(Sys.getenv("METH_PIPE")))
HTSEQ  <- "/mnt/data/alfredvar/jmiranda/20-Transcriptomic_Bulk/25-metaAnalysisTranscriptome/counts_HTseq_EviAnn"  # cluster path: edit to run elsewhere
STRING <- "/mnt/data/alfredvar/30-Genoma/31-Alternative_Annotation_EviAnn/STRING.protein.enrichment.terms.v12.0.txt"  # cluster path: edit to run elsewhere
# Gene universe: chr1-31 plus the mitochondrial scaffold.
GFF_RDS <- file.path(PIPE, "01_genome_toolkit/objects/gff_chrmt.rds")
DMP_TSV <- file.path(PIPE, "05_differential/data/dmps_annotated.tsv")
DMR_TSV <- file.path(PIPE, "05_differential/data/dmrs_annotated.tsv")
# TF reference for the hub TF census in section 11e. The TF list is built from source here, because a
# step reads only the outputs of earlier steps and 08_motifs runs later. Only TF names are queried from
# the sqlite; motif scanning is done in 08_motifs.
JASPAR_SQLITE <- "/mnt/data/alfredvar/rlopezt/meth_paper/tools/jaspar/JASPAR2024.sqlite"  # cluster path: edit to run elsewhere
EMAPPER <- "/mnt/data/alfredvar/30-Genoma/31-Alternative_Annotation_EviAnn/eggnog_mapper/dlasi_proteome.emapper.annotations"  # cluster path: edit to run elsewhere
BATCH <- file.path(PIPE, "07_wgcna")
OBJ  <- file.path(BATCH, "objects")
DAT  <- file.path(BATCH, "data")
FIGM <- file.path(BATCH, "figures/main")
FIGS <- file.path(BATCH, "figures/supplementary")
for (d in c(OBJ, DAT, FIGM, FIGS)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
# Empty the figure directories first, so that no file from an earlier run remains.
unlink(list.files(c(FIGM, FIGS), full.names = TRUE))

# ---- 0c. Shared style and figure savers --------------------------------------
COL_COND <- c(Control = "#0072B2", Amputated = "#D55E00")   # Okabe-Ito colours, used across the paper
theme_pub <- function() theme_classic(base_size = 9, base_family = "sans") +
  theme(plot.title = element_text(size = 10, face = "bold"),
        plot.subtitle = element_text(size = 8, colour = "grey30"))
# ggplot saver: each figure is written as .pdf, .png and .svg.
# Figure files of this step that the manuscript includes. The save functions write only these;
# plots built for other figures are not written.
PAPER_FIGURES <- c("fig7a_module_dmp_fisher", "fig7c_eigengene_scores_tail", "fig7b_module_go_enrichment")
save_gg <- function(p, dir, name, w, h) {
  if (!(name %in% PAPER_FIGURES)) return(invisible(NULL))   # not in the manuscript: not written
  # cairo_pdf renders the β glyph.
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(dir, paste0(name, ".png")), p, width = w, height = h, dpi = 150)
  ggsave(file.path(dir, paste0(name, ".svg")), p, width = w, height = h)
  cat(sprintf("  saved %s\n", name))
}
# Base-graphics saver (WGCNA dendrograms and labeledHeatmap are base plots).
save_base <- function(dir, name, w, h, FUN) {
  if (!(name %in% PAPER_FIGURES)) return(invisible(NULL))   # not in the manuscript: not written
  pdf(file.path(dir, paste0(name, ".pdf")), width = w, height = h); FUN(); dev.off()
  png(file.path(dir, paste0(name, ".png")), width = w, height = h,
      units = "in", res = 150); FUN(); dev.off()
  svglite::svglite(file.path(dir, paste0(name, ".svg")), width = w, height = h); FUN(); dev.off()
  cat(sprintf("  saved %s\n", name))
}

# ---- 1. Sample map from file names -------------------------------------------
# Tissue, condition and experiment group are derived from the library names of all tissues; no metadata
# table is read. Writes data/sample_map.tsv.
cat("[1] sample map\n")
files <- list.files(HTSEQ, pattern = "_htseq_gene_counts.txt$")
base  <- sub("\\.Aligned\\.out\\.bam_htseq_gene_counts\\.txt$", "", files)
base  <- sub("_htseq_gene_counts\\.txt$", "", base)
# The third element returned by classify() is the experiment group. `condition` labels nine body-wall
# libraries "control" across two different experiments (dcrep*: irradiation; fungicide_l0*: fungicide),
# so `group`, never `condition`, feeds the WGCNA metadata, the clustering colours and the module-trait
# matrix.
classify <- function(b) {                         # order matters (C#S# before C#)
  if (grepl("^C[0-9]+S[0-9]+", b))  return(c("tail",      "control",    "TailControl"))
  if (grepl("^T[0-9]+S[0-9]+", b))  return(c("tail",      "amputated",  "TailAmputated"))
  if (grepl("^R[0-9]+$", b))        return(c("eye",       "amputated",  "EyeAmputated"))
  if (grepl("^C[0-9]+$", b))        return(c("eye",       "control",    "EyeControl"))
  if (grepl("^dcrep", b))           return(c("bodywall",  "control",    "IrradiatedControl"))
  if (grepl("^fungicide_l0", b))    return(c("bodywall",  "control",    "FungicideControl"))
  if (grepl("^fungicide_l30", b))   return(c("bodywall",  "fungicide",  "FungicideTreated"))
  if (grepl("^irrep", b))           return(c("bodywall",  "irradiated", "IrradiatedTreated"))
  if (grepl("Head", b))             return(c("head",      "control",    "Head"))
  if (grepl("Juv", b))              return(c("juvenile",  "control",    "Juvenile"))
  if (grepl("Ovo", b))              return(c("ovotestis", "control",    "Ovotestis"))
  c("other", "unknown", "Other")
}
cls  <- t(vapply(base, classify, character(3)))
meta <- data.table(file = files, orig_sample = base,
                   tissue = cls[, 1], condition = cls[, 2], group = cls[, 3])
meta <- meta[tissue != "other"]                   # keep only recognised libraries
# Readable sample names: <Group><n>, numbered 1..N within each group in a deterministic order (by
# original library name). Ovotestis, Juvenile and Head take no condition suffix because those tissues
# have no experimental condition.
setorder(meta, group, orig_sample)
meta[, sample := paste0(group, seq_len(.N)), by = group]
fwrite(meta, file.path(DAT, "sample_map.tsv"), sep = "\t")
cat(sprintf("  %d libraries across %d tissues, %d experiment groups\n",
            nrow(meta), uniqueN(meta$tissue), uniqueN(meta$group)))
print(meta[, .N, by = group][order(group)])
# Convert to a plain data.frame so that rows can be indexed by sample name below (data.table ignores row
# names).
meta <- as.data.frame(meta); rownames(meta) <- meta$sample

# ---- 2. Counts, gene universe, low-count filter, VST -------------------------
# Every gene that passes the low-count filter is kept here; the variance filter is applied in section
# 3b, after outlier removal.
cat("[2] counts + VST\n")
cl  <- lapply(meta$file, function(f) {
  x <- fread(file.path(HTSEQ, f), header = FALSE, col.names = c("gene_id", "count"))
  x[!startsWith(gene_id, "__")]                   # drop the HTSeq summary rows (__no_feature etc.)
})
ids <- cl[[1]]$gene_id
cm  <- sapply(cl, function(x) x$count[match(ids, x$gene_id)])
rownames(cm) <- ids; colnames(cm) <- meta$sample

# Gene universe: the genes in 01_genome_toolkit's gff_chrmt.rds (chr1-31 plus the mitochondrial
# scaffold; the chromosome filter is already applied there). The mitochondrial scaffold carries no
# EviAnn genes.
gff <- readRDS(GFF_RDS)
chr_genes <- unique(gff$ID[gff$type == "gene"])
cm <- cm[rownames(cm) %in% chr_genes, , drop = FALSE]
cat(sprintf("  %d genes on chr1-31\n", nrow(cm)))

cm  <- cm[rowSums(cm >= 10) >= 3, , drop = FALSE]  # >=10 reads in >=3 libraries
cat(sprintf("  %d genes pass the low-count filter\n", nrow(cm)))
vsd <- vst(DESeqDataSetFromMatrix(cm, meta[colnames(cm), ], ~ 1), blind = TRUE)
datExpr <- t(assay(vsd))                           # samples x genes

# ---- 3. Sample clustering and outlier removal --------------------------------
# Figures: fig7_s1_sample_clustering, fig7_s2_sample_clustering_no_outliers. Not reported in the paper.
cat("[3] sample clustering / outliers\n")
gsg <- goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]

# Colour by experiment group, not `condition`: condition would paint the irradiation and fungicide
# controls with the same colour and hide that they are two experiments.
trait_colors <- function(m) data.frame(
  tissue = labels2colors(as.numeric(factor(m$tissue))),
  group  = labels2colors(as.numeric(factor(m$group))))

tree1 <- hclust(dist(datExpr), method = "average")   # Euclidean distance, average linkage
save_base(FIGS, "fig7_s1_sample_clustering", 12, 6, function()
  plotDendroAndColors(tree1, trait_colors(meta[rownames(datExpr), ]),
    groupLabels = c("tissue", "group"),
    main = "Sample clustering (outliers marked)", cex.dendroLabels = 0.7))

# Four outlier libraries, identified by eye on the tree above, are removed. They are given by original
# library name (T1S5, dcrep4, R6, irrep7) and translated to the new sample names, so that the renaming
# cannot drop the wrong samples.
outlier_orig <- c("T1S5", "dcrep4", "R6", "irrep7")
outliers <- meta$sample[match(outlier_orig, meta$orig_sample)]
stopifnot(!anyNA(outliers))
cat(sprintf("  removing outliers: %s\n",
            paste(sprintf("%s (was %s)", outliers, outlier_orig), collapse = ", ")))
datExpr <- datExpr[!rownames(datExpr) %in% outliers, ]
meta    <- meta[rownames(datExpr), ]

tree2 <- hclust(dist(datExpr), method = "average")
save_base(FIGS, "fig7_s2_sample_clustering_no_outliers", 12, 6, function()
  plotDendroAndColors(tree2, trait_colors(meta[rownames(datExpr), ]),
    groupLabels = c("tissue", "group"),
    main = "Sample clustering (outliers removed)", cex.dendroLabels = 0.7))

# ---- 3b. Variance filter sweep -----------------------------------------------
# Per-gene variance is computed on datExpr after outlier removal, and low-variance genes are dropped
# before soft-thresholding. The cutoff is chosen by a sweep over variance quantiles: the largest
# quantile whose best soft-threshold fit still meets the WGCNA scale-free criterion (R^2 >= 0.85 at
# power <= 20) is kept. Writes data/variance_filter_sweep.tsv.
# Figure: fig7_s2b_variance_cutoff. Not reported in the paper.
cat("[3b] variance pre-filter sweep (largest cutoff keeping scale-free topology)\n")
SFT_CUT  <- 0.85
powers   <- c(1:10, seq(12, 20, 2))
gene_var <- apply(datExpr, 2, var)
q_grid   <- seq(0.20, 0.60, by = 0.05)
sweep <- rbindlist(lapply(q_grid, function(q) {
  keep <- gene_var > quantile(gene_var, q)
  s  <- pickSoftThreshold(datExpr[, keep, drop = FALSE], powerVector = powers,
                          networkType = "signed", verbose = 0)
  fi <- s$fitIndices
  ok <- which(fi$SFT.R.sq >= SFT_CUT)
  data.table(q = q, n_genes = sum(keep),
             best_r2 = max(fi$SFT.R.sq, na.rm = TRUE),
             power   = if (length(ok)) fi$Power[ok[1]] else NA_integer_)
}))
fwrite(sweep, file.path(DAT, "variance_filter_sweep.tsv"), sep = "\t")
print(sweep)
good <- sweep[!is.na(power)]
if (!nrow(good)) stop("no variance cutoff reaches the scale-free criterion (R^2 >= 0.85)")
sel     <- good[which.max(q)]                        # largest quantile that still meets the criterion
var_q   <- sel$q
var_cut <- quantile(gene_var, var_q)
cat(sprintf("  chosen variance quantile = %.2f -> %d genes (best R2 = %.3f at power %d)\n",
            var_q, sel$n_genes, sel$best_r2, sel$power))
save_base(FIGS, "fig7_s2b_variance_cutoff", 10, 4.5, function() {
  par(mfrow = c(1, 2))
  hist(log10(gene_var), breaks = 50, col = "lightblue", border = "white",
       main = "Gene-variance distribution (log10)", xlab = "log10(variance)")
  abline(v = log10(var_cut), col = "red", lty = 2, lwd = 2)
  legend("topright", legend = sprintf("chosen cutoff (q = %.2f)", var_q),
         col = "red", lty = 2, lwd = 2, bty = "n")
  plot(sweep$q, sweep$best_r2, type = "b", pch = 19, col = "grey30",
       xlab = "variance quantile dropped", ylab = "best scale-free R^2",
       main = "Scale-free fit vs variance filter",
       ylim = range(c(sweep$best_r2, SFT_CUT), na.rm = TRUE))
  abline(h = SFT_CUT, col = "red", lty = 2)
  points(var_q, sel$best_r2, col = "red", pch = 19, cex = 1.6)
  legend("bottomleft", legend = c("scale-free criterion", "chosen"),
         col = "red", lty = c(2, NA), pch = c(NA, 19), bty = "n")
})
keep_var <- gene_var > var_cut                       # strictly greater than the cutoff
cat(sprintf("  %d -> %d genes after variance filter\n", ncol(datExpr), sum(keep_var)))
# Matrix after outlier removal and before the variance filter, kept for the tau test in section 6e.
expr_all <- datExpr
datExpr <- datExpr[, keep_var, drop = FALSE]

# ---- 4. Soft-threshold power -------------------------------------------------
# Figure: fig7_s3_soft_threshold. Not reported in the paper.
cat("[4] soft threshold\n")
powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed", verbose = 0)
soft_power <- sft$powerEstimate
if (is.na(soft_power)) soft_power <- 14            # fallback when no power reaches R^2 = 0.85
cat(sprintf("  chosen soft power = %d\n", soft_power))
fi <- sft$fitIndices
save_base(FIGS, "fig7_s3_soft_threshold", 10, 5, function() {
  par(mfrow = c(1, 2))
  plot(fi[, 1], -sign(fi[, 3]) * fi[, 2], type = "n",
       xlab = "Soft threshold (power)", ylab = expression("Scale-free topology " * R^2),
       main = "Scale independence")
  text(fi[, 1], -sign(fi[, 3]) * fi[, 2], labels = powers, col = "red", cex = 0.9)
  abline(h = 0.85, col = "red", lty = 2)
  plot(fi[, 1], fi[, 5], type = "n",
       xlab = "Soft threshold (power)", ylab = "Mean connectivity",
       main = "Mean connectivity")
  text(fi[, 1], fi[, 5], labels = powers, col = "red", cex = 0.9)
})

# ---- 5. Modules (network cached in objects/wgcna.rds) ------------------------
# The saved network is reused when objects/wgcna.rds exists, which skips the topological overlap
# computation (about 2 h). The check below covers the expression matrix and the soft power only: delete
# objects/wgcna.rds by hand after any other change that affects the network.
# Figure: fig7_s4_module_dendrogram. Not reported in the paper.
cat("[5] modules (reuse cached wgcna.rds if present)\n")
wgcna_rds <- file.path(OBJ, "wgcna.rds")
if (file.exists(wgcna_rds)) {
  W <- readRDS(wgcna_rds); net <- W$net; modColors <- W$modColors; MEs <- W$MEs
  # The cache must match the current matrix (gene identity, dimensions, sum of the values) and the
  # soft power fitted above. A mismatch means the input changed: delete the cache and rerun.
  stopifnot(identical(W$genes, colnames(datExpr)), identical(W$dim, dim(datExpr)),
            isTRUE(all.equal(W$expr_sum, sum(datExpr))), identical(W$soft_power, soft_power))
  cat("  reused cached network — blockwiseModules skipped (fast)\n")
} else {
  # blockwiseModules calls cor() unqualified; WGCNA::cor takes extra arguments that stats::cor
  # rejects, so cor is masked here and restored right after.
  cor <- WGCNA::cor
  net <- blockwiseModules(datExpr,
    power = soft_power, networkType = "signed", TOMType = "signed",
    minModuleSize = 20, reassignThreshold = 0, mergeCutHeight = 0.25,
    numericLabels = TRUE, pamRespectsDendro = FALSE,
    maxBlockSize = 25000, saveTOMs = FALSE, verbose = 0)  # single block
  cor <- stats::cor
  stopifnot(length(net$dendrograms) == 1)          # if this fails, raise maxBlockSize
  modColors <- labels2colors(net$colors)
  MEs <- orderMEs(moduleEigengenes(datExpr, modColors)$eigengenes)
  MEs <- MEs[, colnames(MEs) != "MEgrey", drop = FALSE]
  saveRDS(list(net = net, modColors = modColors, MEs = MEs, genes = colnames(datExpr), meta = meta,
               soft_power = soft_power, dim = dim(datExpr), expr_sum = sum(datExpr)), wgcna_rds)
}
mod_dt <- data.table(gene_id = colnames(datExpr), module = modColors)
fwrite(mod_dt, file.path(DAT, "module_assignments.tsv"), sep = "\t")
mods <- setdiff(sort(unique(modColors)), "grey")   # real modules (grey = unassigned)
cat(sprintf("  %d modules (+ grey); %d genes unassigned\n",
            length(mods), sum(modColors == "grey")))

# Gene dendrogram with module colours.
save_base(FIGS, "fig7_s4_module_dendrogram", 10, 6, function()
  plotDendroAndColors(net$dendrograms[[1]], modColors[net$blockGenes[[1]]],
    "Module", dendroLabels = FALSE, hang = 0.03, addGuide = TRUE,
    guideHang = 0.05, main = "Gene dendrogram and module colours"))

# ---- 6. Module DMP enrichment (Fisher) ---------------------------------------
# Unadjusted test. Its results are drawn in fig7a_module_dmp_fisher, at the end of section 6b.
cat("[6] module DMP-burden Fisher test\n")
dmp_genes <- unique(fread(DMP_TSV)$gene_id)
dmp_genes <- dmp_genes[!is.na(dmp_genes) & dmp_genes != ""]
univ <- mod_dt$gene_id                             # universe: all network genes, grey included
enr <- rbindlist(lapply(mods, function(m) {
  inmod <- mod_dt$gene_id[mod_dt$module == m]
  a <- sum(inmod %in% dmp_genes)                   # in-module & DMP
  b <- length(inmod) - a                           # in-module & not-DMP
  c_ <- sum(univ %in% dmp_genes) - a               # out-module & DMP
  d <- length(univ) - length(inmod) - c_           # out-module & not-DMP
  # STAT TEST: two-sided Fisher's exact test on the 2x2 (module members vs rest of network)
  ft <- fisher.test(matrix(c(a, b, c_, d), 2))
  data.table(module = m, n_genes = length(inmod), n_dmp = a,
             OR = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2],
             p = ft$p.value)
}))
enr[, fdr := p.adjust(p, "BH")]
enr <- enr[order(-OR)]
fwrite(enr, file.path(DAT, "module_dmp_enrichment.tsv"), sep = "\t")

# ---- 6b. Module DMP enrichment stratified by gene length; fig7a_module_dmp_fisher ----
# Gene length is a confounder: longer genes carry more CpGs and collect DMPs by target size alone, and
# the enriched modules here skew long. (In 05_differential, stratifying by gene length removes the
# coding vs lncRNA enrichment.) Every module test is therefore repeated as a Cochran-Mantel-Haenszel
# common odds ratio across gene-length quintiles: a module that stays significant is not enriched
# through gene size.
cat("[6b] module DMP enrichment, stratified by gene-length quintile\n")
gn8b <- gff[gff$type == "gene"]          # gff is loaded in section 2; gene_gr8 is built in section 11b
glen <- data.table(gene_id = sub(";.*", "", as.character(gn8b$ID)), len = width(gn8b))
mod_len <- merge(mod_dt[, .(gene_id, module)], glen, by = "gene_id")
mod_len[, lenq := cut(len, quantile(len, seq(0, 1, 0.2)), include.lowest = TRUE, labels = FALSE)]
mod_len[, is_dmp := gene_id %in% dmp_genes]
enr_adj <- rbindlist(lapply(mods, function(m) {
  x <- copy(mod_len)[, inmod := module == m]
  tb <- table(factor(x$inmod, c(TRUE, FALSE)), factor(x$is_dmp, c(TRUE, FALSE)), x$lenq)
  # drop length strata with an empty margin (CMH cannot use them)
  keep <- apply(tb, 3, function(s) all(rowSums(s) > 0) && all(colSums(s) > 0))
  if (sum(keep) < 2) return(data.table(module = m, OR_adj = NA_real_, lo_adj = NA_real_,
                                       hi_adj = NA_real_, p_adj_test = NA_real_))
  # STAT TEST: Cochran-Mantel-Haenszel common odds ratio (mantelhaen.test) across gene-length quintiles
  ct <- mantelhaen.test(tb[, , keep, drop = FALSE])
  data.table(module = m, OR_adj = unname(ct$estimate), lo_adj = ct$conf.int[1],
             hi_adj = ct$conf.int[2], p_adj_test = ct$p.value)
}))
enr_adj[, fdr_adj := p.adjust(p_adj_test, "BH")]
enr2 <- merge(enr, enr_adj, by = "module")[order(-OR)]
fwrite(enr2, file.path(DAT, "module_dmp_enrichment_length_adjusted.tsv"), sep = "\t")
cat("  module            raw OR   raw FDR | length-adj OR  adj FDR   survives?\n")
for (i in seq_len(nrow(enr2))) with(enr2[i], cat(sprintf(
  "  %-16s %6.2f %9.2g | %11.2f %9.2g   %s\n", module, OR, fdr, OR_adj, fdr_adj,
  if (!is.na(fdr_adj) && fdr_adj < 0.05) "YES" else "no")))

# fig7a_module_dmp_fisher (lollipop): x = odds ratio (effect size), fill = FDR < 0.05, size = number of
# genes with a DMP, reference line at OR = 1. The panel plots the unadjusted Fisher test (enr: OR, lo,
# hi, fdr), consistent with the unadjusted DMP and DMR gene-set tests in 05_differential. The
# gene-length-stratified CMH (enr2) is a sensitivity analysis, written to
# module_dmp_enrichment_length_adjusted.tsv and drawn in figS7_module_dmp_enrichment_forest and
# figS7_length_adjustment_effect. The two tests can give different sets of significant modules; section
# 6f lists the modules whose verdict changes.
enr_fig <- copy(enr)
setorder(enr_fig, OR)
enr_fig[, module := factor(module, levels = module)]
p_fisher <- ggplot(enr_fig, aes(module, OR)) +
  geom_segment(aes(xend = module, y = 1, yend = OR), colour = "grey85", linewidth = 0.3) +
  geom_segment(aes(xend = module, y = lo, yend = hi), colour = "grey45", linewidth = 0.45) +   # 95% CI
  # Modules with FDR < 0.05 are filled with their own WGCNA colour, the others grey; no colour legend.
  geom_point(aes(size = n_dmp, fill = I(ifelse(fdr < 0.05, as.character(module), "grey80"))),
             shape = 21, colour = "grey15", stroke = 0.35, alpha = 0.95) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "#C0392B", linewidth = 0.4) +
  guides(size = guide_legend(override.aes = list(fill = "grey80"))) +
  scale_size_continuous(name = "Genes with ≥1 DMP", range = c(2, 9)) +
  scale_y_log10(breaks = c(0.25, 0.5, 1, 2, 4)) +   # odds ratios with their CIs on a log axis
  coord_flip() +
  labs(x = "WGCNA module",
       y = "Odds ratio and 95% CI, Fisher's exact test\n(module vs rest of network)",
       title = "DMP enrichment per WGCNA module") +
  theme_pub() + theme(axis.text.y = element_text(size = 7),
                      axis.title.x = element_text(size = 8),
                      plot.title = element_text(size = 9, face = "bold"))
# Width leaves room for the title, axis label and legend.
save_gg(p_fisher, FIGM, "fig7a_module_dmp_fisher", 4.2, 2.8)

# ---- 6c. Module DMP enrichment stratified by baseline methylation and by movable CpGs ----
# Control for baseline methylation: a CpG can only move by >= 0.10 if it does not sit at 0 or at 1, so
# modules whose gene bodies sit at intermediate methylation carry more "movable" CpGs whatever their
# biology. Two more Cochran-Mantel-Haenszel stratifications of the same 2x2: (i) gene-length quintile x
# pooled gene-body beta quintile (per-gene beta from 02_landscape; strata with an empty margin are
# dropped); (ii) quintile of the number of movable CpGs per gene (pooled beta within [0.10, 0.90] over
# the gene body + 2 kb upstream, the DMP assignment window). Genes without a beta, or without a covered
# CpG in that window, cannot enter the stratified table and are dropped from it (n reported).
# Figure: figS7_module_dmp_enrichment_forest. Not reported in the paper.
cat("[6c] module DMP enrichment stratified by baseline methylation and by movable CpGs\n")
GB_TSV <- file.path(PIPE, "02_landscape/data/genebody_methylation_per_gene.tsv")
BSSEQ  <- file.path(PIPE, "02_landscape/objects/bsseq_cov5_chrmt.rds")
gb <- fread(GB_TSV)[, .(gene_id, beta)]
suppressPackageStartupMessages(library(bsseq))
bs7 <- readRDS(BSSEQ)
beta_pool <- rowSums(as.matrix(getCoverage(bs7, type = "M"))) / pmax(rowSums(as.matrix(getCoverage(bs7, type = "Cov"))), 1)
cpg7 <- granges(bs7); rm(bs7); invisible(gc())
mov <- cpg7[beta_pool >= 0.10 & beta_pool <= 0.90]                # CpGs that can move by >= 0.10 either way
win7 <- gn8b; s7 <- as.character(strand(gn8b))                   # gene body + 2 kb upstream
start(win7)[s7 != "-"] <- pmax(1L, start(win7)[s7 != "-"] - 2000L)
end(win7)[s7 == "-"] <- end(win7)[s7 == "-"] + 2000L
# Same chromosome names as the bsseq object; trim() clips the 2 kb overhangs.
win7 <- suppressWarnings(trim(win7))
movdt <- data.table(gene_id = sub(";.*", "", as.character(gn8b$ID)),
                    n_covered = countOverlaps(win7, cpg7), n_movable = countOverlaps(win7, mov))
fwrite(movdt, file.path(DAT, "movable_cpgs_per_gene.tsv"), sep = "\t")
ml <- merge(mod_len, gb, by = "gene_id", all.x = TRUE)
ml <- merge(ml, movdt, by = "gene_id", all.x = TRUE)
ml[!is.na(beta), betaq := cut(beta, unique(quantile(beta, seq(0, 1, 0.2))), include.lowest = TRUE, labels = FALSE)]
ml[!is.na(betaq), len_beta := (lenq - 1L) * 5L + betaq]         # 25 joint strata
ml[!is.na(n_movable) & n_covered > 0, movq := cut(n_movable, unique(quantile(n_movable, seq(0, 1, 0.2))), include.lowest = TRUE, labels = FALSE)]
cmh_by <- function(col, label) {
  out <- rbindlist(lapply(mods, function(m) {
    x <- ml[!is.na(get(col))]; x[, inmod := module == m]
    tb <- table(factor(x$inmod, c(TRUE, FALSE)), factor(x$is_dmp, c(TRUE, FALSE)), x[[col]])
    keep <- apply(tb, 3, function(s) all(rowSums(s) > 0) && all(colSums(s) > 0))
    if (sum(keep) < 2) return(data.table(module = m, stratification = label, OR = NA_real_, lo = NA_real_,
                                         hi = NA_real_, p = NA_real_, n_genes = nrow(x), n_strata = sum(keep)))
    # STAT TEST: Cochran-Mantel-Haenszel common odds ratio (mantelhaen.test) across the strata
    ct <- mantelhaen.test(tb[, , keep, drop = FALSE])
    data.table(module = m, stratification = label, OR = unname(ct$estimate), lo = ct$conf.int[1],
               hi = ct$conf.int[2], p = ct$p.value, n_genes = nrow(x), n_strata = sum(keep))
  }))
  out[, fdr := p.adjust(p, "BH")]; out
}
strat <- rbind(
  enr_adj[, .(module, stratification = "Gene length (quintiles)", OR = OR_adj, lo = lo_adj, hi = hi_adj,
              p = p_adj_test, n_genes = nrow(mod_len), n_strata = NA_integer_, fdr = fdr_adj)],
  cmh_by("len_beta", "Gene length x gene-body methylation (5 x 5)"),
  cmh_by("movq", "Movable CpGs per gene (quintiles)"))
fwrite(strat, file.path(DAT, "module_dmp_enrichment_length_meth_adjusted.tsv"), sep = "\t")
cat("  module            length-adj OR  FDR   | length x beta OR  FDR   | movable-CpG OR  FDR\n")
for (m in enr2$module) {
  r1 <- strat[module == m & stratification == "Gene length (quintiles)"]
  r2 <- strat[module == m & stratification == "Gene length x gene-body methylation (5 x 5)"]
  r3 <- strat[module == m & stratification == "Movable CpGs per gene (quintiles)"]
  cat(sprintf("  %-16s %8.2f %8.2g | %8.2f %8.2g | %8.2f %8.2g\n", m, r1$OR, r1$fdr, r2$OR, r2$fdr, r3$OR, r3$fdr))
}
# Forest plot: the three stratifications with 95% CIs; modules in the same order as in
# fig7a_module_dmp_fisher.
sf <- strat[!is.na(OR)]
sf[, module := factor(module, levels = levels(enr_fig$module))]
sf[, stratification := factor(stratification, levels = unique(strat$stratification))]
# group = stratification: one dodge group for points and CIs
p_forest <- ggplot(sf, aes(OR, module, colour = stratification, group = stratification)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "#C0392B", linewidth = 0.4) +
  # geom_linerange, because geom_segment dodges only one end
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), linewidth = 0.45) +
  geom_point(aes(shape = fdr < 0.05), position = position_dodge(width = 0.6), size = 1.9) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "FDR < 0.05") +
  scale_colour_manual(values = c("#2C7FB8", "#D55E00", "#009E73"), name = "Stratified by") +
  scale_x_log10() +
  labs(x = "CMH common odds ratio, DMP-bearing genes (95% CI)", y = "WGCNA module",
       title = "Module DMP enrichment under three stratifications") +
  theme_pub() + theme(axis.text.y = element_text(size = 7), legend.position = "right",
                      legend.text = element_text(size = 7), plot.title = element_text(size = 9, face = "bold"))
save_gg(p_forest, FIGS, "figS7_module_dmp_enrichment_forest", 7.0, 4.6)

# ---- 6d. Module DMP enrichment split by direction ----------------------------
# The GO split (projection genes gain, adhesion genes lose methylation) predicts that the module
# enrichment should split by direction too. Same length-stratified CMH as in section 6b, on the genes
# carrying at least one hypermethylated DMP and, separately, at least one hypomethylated DMP (a gene can
# be in both sets).
# Figure: figS7_module_dmp_direction. Not reported in the paper.
cat("[6d] module DMP enrichment split by direction (length-stratified CMH)\n")
dmp_dir <- fread(DMP_TSV)[!is.na(gene_id) & gene_id != "", .(gene_id, direction)]
dir_sets <- list(Hyper = unique(dmp_dir[direction == "Hyper", gene_id]),
                 Hypo  = unique(dmp_dir[direction == "Hypo",  gene_id]))
enr_dir <- rbindlist(lapply(names(dir_sets), function(dn) {
  x0 <- copy(mod_len)[, is_dir := gene_id %in% dir_sets[[dn]]]
  rbindlist(lapply(mods, function(m) {
    x <- copy(x0)[, inmod := module == m]
    tb <- table(factor(x$inmod, c(TRUE, FALSE)), factor(x$is_dir, c(TRUE, FALSE)), x$lenq)
    keep <- apply(tb, 3, function(s) all(rowSums(s) > 0) && all(colSums(s) > 0))
    if (sum(keep) < 2) return(data.table(module = m, direction = dn, n_genes_dir = sum(x$is_dir),
                                         n_in_module = sum(x$inmod & x$is_dir), OR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
    # STAT TEST: Cochran-Mantel-Haenszel common odds ratio across gene-length quintiles
    ct <- mantelhaen.test(tb[, , keep, drop = FALSE])
    data.table(module = m, direction = dn, n_genes_dir = sum(x$is_dir), n_in_module = sum(x$inmod & x$is_dir),
               OR = unname(ct$estimate), lo = ct$conf.int[1], hi = ct$conf.int[2], p = ct$p.value)
  }))
}))
enr_dir[, fdr := p.adjust(p, "BH"), by = direction]
fwrite(enr_dir[order(direction, -OR)], file.path(DAT, "module_dmp_enrichment_by_direction.tsv"), sep = "\t")
cat("  module            hyper OR  FDR     | hypo OR  FDR\n")
for (m in enr2$module) {
  h <- enr_dir[module == m & direction == "Hyper"]; l <- enr_dir[module == m & direction == "Hypo"]
  cat(sprintf("  %-16s %7.2f %8.2g | %7.2f %8.2g\n", m, h$OR, h$fdr, l$OR, l$fdr))
}
ed <- enr_dir[!is.na(OR)]
ed[, module := factor(module, levels = levels(enr_fig$module))]
p_dir <- ggplot(ed, aes(OR, module, colour = direction, group = direction)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "#C0392B", linewidth = 0.4) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.55), linewidth = 0.45) +
  geom_point(aes(shape = fdr < 0.05), position = position_dodge(width = 0.55), size = 1.9) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "FDR < 0.05") +
  scale_colour_manual(values = c(Hyper = "#C0392B", Hypo = "#0072B2"), name = "DMP direction") +
  scale_x_log10() +
  labs(x = "CMH common odds ratio, stratified by gene length (95% CI)", y = "WGCNA module",
       title = "Module enrichment of hyper- and hypomethylated DMP genes") +
  theme_pub() + theme(axis.text.y = element_text(size = 7), legend.text = element_text(size = 7),
                      plot.title = element_text(size = 9, face = "bold"))
save_gg(p_dir, FIGS, "figS7_module_dmp_direction", 6.4, 4.4)

# ---- 6e. Expression breadth vs gene-body methylation -------------------------
# The classic invertebrate pattern: methylated gene bodies belong to broadly and stably expressed genes,
# unmethylated ones to tissue-specific genes. Breadth = tau (Yanai et al. 2005) on the mean VST
# expression per experiment group (11 groups; libraries are never pooled across experiments): tau =
# sum(1 - x_i / max x) / (n - 1) on VST values shifted to a zero floor; 0 = uniform, 1 = one group only.
# Also the coefficient of variation across the 40 libraries. Both are compared with the pooled gene-body
# beta from 02_landscape (>= 5 CpGs), and between DMP-bearing and other genes.
# Figure: figS7_expression_breadth_vs_genebody_meth. Not reported in the paper.
cat("[6e] expression breadth (tau) vs gene-body methylation\n")
# Computed on expr_all (every gene passing the low-count filter, before the variance filter): the
# variance filter drops the evenly expressed, low-tau genes, which are the ones this test is about.
grp <- meta[rownames(expr_all), "group"]
gm  <- t(apply(expr_all, 2, function(v) tapply(v, grp, mean)))         # genes x groups
gm0 <- gm - min(gm, na.rm = TRUE)                                          # zero floor for tau
tau <- apply(gm0, 1, function(v) { mx <- max(v); if (!is.finite(mx) || mx <= 0) return(NA_real_); sum(1 - v / mx) / (length(v) - 1) })
cv  <- apply(expr_all, 2, function(v) sd(v) / mean(v))
br <- data.table(gene_id = colnames(expr_all), tau = tau, cv = cv)
# gb: gene_id + pooled gene-body beta (section 6c).
br <- merge(br, gb, by = "gene_id")
br[, is_dmp := gene_id %in% dmp_genes]
br[, module := mod_dt$module[match(gene_id, mod_dt$gene_id)]]
# STAT TEST: Spearman rank correlation of tau (and CV) with gene-body beta; Mann-Whitney U
# (rank-biserial r) of tau in DMP-bearing vs other genes.
ct_tau <- cor.test(br$tau, br$beta, method = "spearman", exact = FALSE)
ct_cv  <- cor.test(br$cv,  br$beta, method = "spearman", exact = FALSE)
mw <- wilcox.test(tau ~ is_dmp, data = br)
rb <- 1 - 2 * unname(mw$statistic) / (sum(!br$is_dmp) * sum(br$is_dmp))
br[, tau_decile := cut(tau, quantile(tau, seq(0, 1, 0.1), na.rm = TRUE), include.lowest = TRUE, labels = FALSE)]
breadth_summ <- data.table(
  n_genes = nrow(br), spearman_tau_beta = unname(ct_tau$estimate), p_tau = ct_tau$p.value,
  spearman_cv_beta = unname(ct_cv$estimate), p_cv = ct_cv$p.value,
  median_tau_dmp = median(br[is_dmp == TRUE, tau], na.rm = TRUE), median_tau_other = median(br[is_dmp == FALSE, tau], na.rm = TRUE),
  mannwhitney_p = mw$p.value, rank_biserial_r = rb)
fwrite(breadth_summ, file.path(DAT, "expression_breadth_vs_genebody_methylation.tsv"), sep = "\t")
fwrite(br[, .(gene_id, module, tau, cv, beta, is_dmp)], file.path(DAT, "expression_breadth_per_gene.tsv"), sep = "\t")
fwrite(br[!is.na(tau_decile), .(n = .N, median_beta = median(beta), mean_beta = mean(beta),
                                 pct_dmp = 100 * mean(is_dmp)), by = tau_decile][order(tau_decile)],
       file.path(DAT, "expression_breadth_deciles.tsv"), sep = "\t")
print(breadth_summ)
p_br1 <- ggplot(br[!is.na(tau_decile)], aes(factor(tau_decile), beta)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3, fill = "grey92") +
  labs(x = "Expression breadth decile (tau; 1 = broadest, 10 = most group specific)", y = "Gene-body methylation (β)",
       title = sprintf("Spearman rho = %.2f", ct_tau$estimate)) + theme_pub()
p_br2 <- ggplot(br, aes(is_dmp, tau, fill = is_dmp)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3, width = 0.55) +
  scale_x_discrete(labels = c(`FALSE` = "Other genes", `TRUE` = "DMP-bearing")) +
  scale_fill_manual(values = c(`FALSE` = "grey85", `TRUE` = "#D55E00"), guide = "none") +
  labs(x = NULL, y = "Expression breadth (tau)", title = sprintf("rank-biserial r = %.2f, P = %.2g", rb, mw$p.value)) +
  theme_pub()
# The `+` between two ggplots needs patchwork attached.
suppressPackageStartupMessages(library(patchwork))
save_gg(p_br1 + p_br2 + plot_layout(widths = c(1.6, 1)), FIGS, "figS7_expression_breadth_vs_genebody_meth", 7.2, 3.0)

# ---- 6f. Unadjusted vs length-adjusted module test ---------------------------
# The same module test without and with the gene-length stratification, side by side, so that the
# difference is visible, and why it matters: modules differ in gene length, and the share of genes
# carrying a DMP climbs with length.
# Figure: figS7_length_adjustment_effect. Not reported in the paper.
cat("[6f] raw Fisher vs length-adjusted CMH per module + why\n")
cmp <- rbind(enr2[, .(module, test = "Fisher, unadjusted", OR, lo, hi, fdr)],
             enr2[, .(module, test = "CMH, gene-length quintiles", OR = OR_adj, lo = lo_adj, hi = hi_adj, fdr = fdr_adj)])
cmp <- cmp[!is.na(OR)]
med_len <- mod_len[, .(median_len = as.numeric(median(len)), n_genes = .N, pct_dmp = 100 * mean(is_dmp)), by = module]
eff <- merge(enr2[, .(module, OR_raw = OR, fdr_raw = fdr, OR_adj, fdr_adj)], med_len, by = "module")
eff[, verdict_raw := fifelse(fdr_raw < 0.05, fifelse(OR_raw > 1, "enriched", "depleted"), "n.s.")]
eff[, verdict_adj := fifelse(!is.na(fdr_adj) & fdr_adj < 0.05, fifelse(OR_adj > 1, "enriched", "depleted"), "n.s.")]
eff[, verdict_changes := verdict_raw != verdict_adj]
fwrite(eff[order(-OR_adj)], file.path(DAT, "length_adjustment_effect.tsv"), sep = "\t")
cat(sprintf("  verdict changes with the length adjustment for %d of %d modules: %s\n", sum(eff$verdict_changes), nrow(eff),
            paste(eff[verdict_changes == TRUE, sprintf("%s (%s -> %s)", module, verdict_raw, verdict_adj)], collapse = "; ")))
share_q <- mod_len[, .(pct_with_dmp = 100 * mean(is_dmp), n = .N, median_len = as.numeric(median(len))), by = lenq][order(lenq)]
fwrite(share_q, file.path(DAT, "dmp_share_by_length_quintile_network.tsv"), sep = "\t")
cmp[, module := factor(module, levels = levels(enr_fig$module))]
cmp[, test := factor(test, levels = c("Fisher, unadjusted", "CMH, gene-length quintiles"))]
p_cmp <- ggplot(cmp, aes(OR, module, colour = test, group = test)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "#C0392B", linewidth = 0.4) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), linewidth = 0.45) +
  geom_point(aes(shape = fdr < 0.05), position = position_dodge(width = 0.6), size = 2) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "FDR < 0.05") +
  scale_colour_manual(values = c(`Fisher, unadjusted` = "grey45", `CMH, gene-length quintiles` = "#2C7FB8"), name = NULL) +
  scale_x_log10() +
  labs(x = "Odds ratio, DMP-bearing genes (95% CI)", y = "WGCNA module", title = "Same test, without and with gene length matching") +
  theme_pub() + theme(axis.text.y = element_text(size = 7), legend.position = "bottom", legend.text = element_text(size = 7),
                      plot.title = element_text(size = 9, face = "bold"))
ml_plot <- copy(mod_len)[, module := factor(module, levels = levels(enr_fig$module))][!is.na(module)]
p_len <- ggplot(ml_plot, aes(module, len / 1000, fill = module)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3) +
  geom_hline(yintercept = median(mod_len$len) / 1000, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  # module colours are their names (mod_pal is defined later)
  scale_fill_manual(values = setNames(levels(ml_plot$module), levels(ml_plot$module)), guide = "none") +
  scale_y_log10() + coord_flip() +
  labs(x = NULL, y = "Gene length (kb, log scale)", title = "Modules differ in gene length") +
  theme_pub() + theme(axis.text.y = element_text(size = 7), plot.title = element_text(size = 9, face = "bold"))
p_share <- ggplot(share_q, aes(factor(lenq), pct_with_dmp)) +
  geom_col(width = 0.65, fill = "#D55E00") +
  geom_text(aes(label = sprintf("%.1f%%", pct_with_dmp)), vjust = -0.4, size = 2.4) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Gene-length quintile (1 = shortest)", y = "Genes with a DMP (%)", title = "DMP carriage rises with gene length") +
  theme_pub() + theme(plot.title = element_text(size = 9, face = "bold"))
save_gg(p_cmp + p_len + p_share + plot_layout(widths = c(1.4, 1, 0.9)), FIGS, "figS7_length_adjustment_effect", 10.5, 4.4)

# ---- 6b-DMR. Module DMR enrichment (Fisher) ----------------------------------
# Same 2x2 test as in section 6, on DMR genes. The log line below prints the tag [6b].
# Figure: fig7d_module_dmr_fisher. Not reported in the paper.
cat("[6b] module DMR-burden Fisher test\n")
dmr_genes <- unique(fread(DMR_TSV)$gene_id); dmr_genes <- dmr_genes[!is.na(dmr_genes) & dmr_genes != ""]
enr_dmr <- rbindlist(lapply(mods, function(m) {
  inmod <- mod_dt$gene_id[mod_dt$module == m]
  a <- sum(inmod %in% dmr_genes); b <- length(inmod) - a
  c_ <- sum(univ %in% dmr_genes) - a; d <- length(univ) - length(inmod) - c_
  # STAT TEST: two-sided Fisher's exact test on the 2x2 (module members vs rest of network)
  ft <- fisher.test(matrix(c(a, b, c_, d), 2))
  data.table(module = m, n_genes = length(inmod), n_dmr = a,
             OR = unname(ft$estimate), p = ft$p.value)
}))
enr_dmr[, fdr := p.adjust(p, "BH")]
fwrite(enr_dmr[order(fdr)], file.path(DAT, "module_dmr_enrichment.tsv"), sep = "\t")
setorder(enr_dmr, OR)
enr_dmr[, module := factor(module, levels = module)]
p_dmr <- ggplot(enr_dmr, aes(module, OR)) +                 # odds ratio on the axis (effect size)
  geom_segment(aes(xend = module, y = 1, yend = OR), colour = "grey85", linewidth = 0.3) +
  geom_point(aes(size = n_dmr, colour = fdr < 0.05), alpha = 0.9) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "#C0392B", linewidth = 0.4) +
  scale_colour_manual(values = c(`TRUE` = "#1B9E9E", `FALSE` = "grey65"), name = "FDR < 0.05") +
  scale_size_continuous(name = "Genes with ≥1 DMR", range = c(2, 9)) +
  coord_flip() +
  labs(x = "WGCNA module", y = "Odds ratio (module vs rest of network)",
       title = "DMR enrichment per WGCNA module") +
  theme_pub() + theme(axis.text.y = element_text(size = 7))
save_gg(p_dmr, FIGM, "fig7d_module_dmr_fisher", 7.0, 5.0)

# ---- 6c-HCP. Module HCP-gene enrichment (Fisher); selection of the enriched modules ----
# Same Fisher test as for the DMP and DMR genes, with the HCP promoter class from 03_promoters as the
# gene set. Asks whether the rare CpG-island genes of D. laeve concentrate in any coexpression module.
# The log line below prints the tag [6c].
# Figure: fig7_s13_module_hcp_enrichment. Not reported in the paper.
cat("[6c] HCP-gene module enrichment (Fisher)\n")
WEBER_TSV <- file.path(PIPE, "03_promoters/data/promoter_weber_classification.tsv")
hcp_genes <- unique(fread(WEBER_TSV)[weber_class == "HCP", gene_id])
hcp_genes <- intersect(hcp_genes, univ)                       # HCP genes that are in the network
enr_hcp <- rbindlist(lapply(mods, function(m) {
  inmod <- mod_dt$gene_id[mod_dt$module == m]
  a <- sum(inmod %in% hcp_genes); b <- length(inmod) - a
  c_ <- sum(univ %in% hcp_genes) - a; d <- length(univ) - length(inmod) - c_
  # STAT TEST: two-sided Fisher's exact test on the 2x2 (module members vs rest of network)
  ft <- fisher.test(matrix(c(a, b, c_, d), 2))
  data.table(module = m, n_genes = length(inmod), n_hcp = a,
             OR = unname(ft$estimate), p = ft$p.value)
}))
enr_hcp[, fdr := p.adjust(p, "BH")]
fwrite(enr_hcp[order(fdr)], file.path(DAT, "module_hcp_enrichment.tsv"), sep = "\t")
cat(sprintf("  %d HCP genes in the network; modules enriched (FDR<0.05, OR>1): %s\n",
            length(hcp_genes), paste(enr_hcp[fdr < 0.05 & OR > 1]$module, collapse = ", ")))
setorder(enr_hcp, OR)
enr_hcp[, module := factor(module, levels = module)]
p_hcp <- ggplot(enr_hcp, aes(module, OR)) +                 # odds ratio on the axis (effect size)
  geom_segment(aes(xend = module, y = 1, yend = OR), colour = "grey85", linewidth = 0.3) +
  geom_point(aes(size = n_hcp, colour = fdr < 0.05), alpha = 0.9) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "#C0392B", linewidth = 0.4) +
  scale_colour_manual(values = c(`TRUE` = "#117733", `FALSE` = "grey65"), name = "FDR < 0.05") +
  scale_size_continuous(name = "HCP genes", range = c(2, 9)) +
  coord_flip() +
  labs(x = "WGCNA module", y = "Odds ratio (module vs rest of network)",
       title = "HCP (CpG-island) gene enrichment per WGCNA module") +
  theme_pub() + theme(axis.text.y = element_text(size = 7))
save_gg(p_hcp, FIGS, "fig7_s13_module_hcp_enrichment", 7.0, 5.0)

# Module selection for sections 7 and 8: enriched modules only, defined as FDR < 0.05 and OR > 1 on the
# unadjusted Fisher test (enr). OR > 1 is required because a module with a significant depletion is not
# DMP-enriched. Modules are selected and interpreted on the unadjusted test, as for the other gene-set
# tests in the paper: stratifying by gene length assumes that methylation changes land in proportion to
# gene size. The CMH results (enr2) remain as a sensitivity table. If no module qualifies, the single
# most significant module is used, so that the result is never empty.
enriched <- as.character(enr$module[which(enr$fdr < 0.05 & enr$OR > 1)])
if (!length(enriched)) enriched <- as.character(enr$module[which.min(enr$fdr)])
cat(sprintf("  enriched modules: %s\n", paste(enriched, collapse = ", ")))

# ---- 7. GO and KEGG enrichment of the enriched modules; fig7b_module_go_enrichment ----
# No OrgDb exists for D. laeve, so GO and KEGG terms come from the STRING enrichment-terms file (joined
# on LOC ids) as a hand-built TERM2GENE/TERM2NAME, tested with clusterProfiler::enricher (hypergeometric
# test, BH adjustment), as in 05_differential. KEGG terms come from the same STRING file (category label
# below).
cat("[7] GO enrichment of enriched modules\n")
go_raw <- fread(STRING, header = TRUE, sep = "\t", quote = "")
setnames(go_raw, 1:4, c("protein", "category", "term", "description"))
go_raw[, gene := sub("^[^.]+\\.", "", protein)]    # STRG0A31YWK.LOC_x -> LOC_x
onto_map <- c("Biological Process (Gene Ontology)" = "BP",
              "Molecular Function (Gene Ontology)" = "MF",
              "Cellular Component (Gene Ontology)" = "CC",
              "KEGG (Kyoto Encyclopedia of Genes and Genomes)" = "KEGG")
go <- unique(go_raw[category %in% names(onto_map),
                    .(gene, term, description, ontology = onto_map[category])])
universe  <- intersect(colnames(datExpr), unique(go$gene))   # network genes with a GO or KEGG term
go_u      <- go[gene %in% universe]
N         <- length(universe)
term_size <- table(go_u$term)
term_desc <- unique(go_u[, .(term, description, ontology)])
cat(sprintf("  %d/%d network genes carry a GO term\n", N, ncol(datExpr)))

# The enricher output columns are renamed below (k, K, n, N, fold, p, padj) for the tables and figures.
TERM2GENE <- go_u[, .(term, gene)]
TERM2NAME <- unique(go_u[, .(term, description)])
enrich_module <- function(mod_genes, min_term = 5, max_term = 2000, min_hits = 3) {
  mg <- intersect(mod_genes, universe)
  if (length(mg) < 10) return(NULL)
  # STAT TEST: hypergeometric over-representation (clusterProfiler enricher), BH-adjusted
  e <- tryCatch(clusterProfiler::enricher(
         gene = mg, universe = universe,
         TERM2GENE = TERM2GENE, TERM2NAME = TERM2NAME,
         minGSSize = min_term, maxGSSize = max_term,
         pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1),
       error = function(err) NULL)
  df <- if (is.null(e)) NULL else as.data.frame(e)
  if (is.null(df) || !nrow(df)) return(NULL)
  r <- as.data.table(df)
  r[, `:=`(k = as.integer(sub("/.*", "", GeneRatio)),   # hits in module
           n = as.integer(sub(".*/", "", GeneRatio)),   # module genes with any term
           K = as.integer(sub("/.*", "", BgRatio)),     # term size in universe
           N = as.integer(sub(".*/", "", BgRatio)))]    # universe size
  r <- r[k >= min_hits]
  if (!nrow(r)) return(NULL)
  r[, fold := (k / n) / (K / N)]
  out <- r[, .(term = ID, k, K, n, N, fold, p = pvalue, padj = p.adjust,
               description = Description)]
  merge(out, unique(term_desc[, .(term, ontology)]), by = "term")[order(p)]
}

go_all <- rbindlist(lapply(enriched, function(m) {
  r <- enrich_module(mod_dt$gene_id[mod_dt$module == m])
  if (is.null(r)) return(NULL)
  cbind(module = m, r)
}), fill = TRUE)

if (nrow(go_all)) {
  fwrite(go_all, file.path(DAT, "module_go_enrichment.tsv"), sep = "\t")
  # fig7b_module_go_enrichment: facet_grid of modules (rows) x BP/MF/CC/KEGG (columns), with space =
  # "free_y" so that each panel is sized by its term count; x = fold enrichment (log axis), colour =
  # BH FDR, size = module genes with the term.
  go_all[, ratio := k / n]
  go_all[, log_q := pmin(-log10(pmax(padj, 1e-300)), 50)]
  # Only terms with padj < 0.05 are plotted: without this filter, sparse panels fill up with
  # non-significant terms that stretch the x-axis. Three terms per module x ontology: five labels per
  # panel are unreadable at print width.
  top <- go_all[padj < 0.05][order(padj)][, head(.SD, 3), by = .(module, ontology)]
  # KEGG must be in the factor levels, or its rows become NA and drop from the facet without a
  # warning.
  top[, ont_lab := factor(ontology, levels = c("BP", "MF", "CC", "KEGG"))]
  setorder(top, ont_lab, module, padj)
  # Ontology suffix on each label: (BP), (MF), (CC) or (KEGG).
  top[, lab_txt := sprintf("%s (%s)", description, ontology)]
  # Unique y key per module x term: two modules can share a term, and duplicated levels are an error
  # in factor(). The key carries the module; scale_y_discrete strips it for display, and free_y facets
  # show only their own levels, so the same text can appear in two panels.
  top[, label_key := paste(module, lab_txt, sep = "||")]
  top[, label := factor(label_key, levels = rev(unique(label_key)))]
  p_go <- ggplot(top, aes(fold, label, colour = padj, size = k)) +   # x = fold enrichment
    geom_point() +
    scale_y_discrete(labels = function(x) sub("^.*\\|\\|", "", x)) +
    facet_grid(module ~ ont_lab, scales = "free_y", space = "free_y") +
    # Colour = the BH FDR itself (not -log10), so that the legend reads actual FDR values.
    scale_colour_gradient(low = "#7B241C", high = "#F5CBA7", name = "BH FDR",
                          guide = guide_colourbar(reverse = TRUE)) +
    scale_size_continuous(range = c(2, 6), name = "Module genes") +
    # Log x-axis: fold values span about 1.5 to 30 with a median near 4, and a linear axis piles
    # most points into the left quarter. Breaks are labelled in plain fold units; two breaks only,
    # so that the tick labels do not overprint.
    scale_x_log10(breaks = c(3, 30), labels = function(x) paste0(x, "x")) +
    labs(x = "Fold enrichment (observed / expected, log scale)", y = NULL,
         title = "GO and KEGG enrichment per module") +
    theme_pub() +
    theme(axis.text.y = element_text(size = 7), strip.text.x = element_text(size = 8, face = "bold"),
          strip.text.y = element_text(size = 7, face = "bold", angle = 0),
          strip.background = element_blank(),
          plot.margin = margin(5.5, 12, 5.5, 5.5),  # right margin: room for the KEGG facet strip label
          panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.25))
  # Width for four facet columns; height grows with the number of modules so that term labels stay
  # legible.
  save_gg(p_go, FIGM, "fig7b_module_go_enrichment", 7.8, max(3.0, 1.5 * length(enriched)))
} else {
  cat("  no GO terms evaluable for the enriched modules\n")
}

# ---- 8. Eigengene scores, tail control vs amputated; fig7c_eigengene_scores_tail ----
# The network is multi-tissue, but the regeneration contrast reported is tail control vs amputated
# (matching the WGBS). Per-sample points, no bars.
cat("[8] eigengene scores (tail only)\n")
# Select by group, not condition, so that a control from another experiment can never be picked up, even
# if the tissue labels change.
tail_s <- rownames(meta)[meta$group %in% c("TailControl", "TailAmputated")]
me_cols <- paste0("ME", enriched)                  # eigengenes of the enriched modules
me_cols <- intersect(me_cols, colnames(MEs))
eig <- data.table(sample = tail_s, condition = meta[tail_s, "group"],
                  MEs[tail_s, me_cols, drop = FALSE])
eig_long <- melt(eig, id.vars = c("sample", "condition"),
                 variable.name = "module", value.name = "eigengene")
eig_long[, module := sub("^ME", "", module)]
eig_long[, condition := factor(ifelse(condition == "TailControl", "Control", "Amputated"),
                               levels = c("Control", "Amputated"))]
fwrite(eig_long, file.path(DAT, "module_eigengene_scores_tail.tsv"), sep = "\t")

p_eig <- ggplot(eig_long, aes(condition, eigengene, colour = condition)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, colour = "grey40") +
  # Seeded jitter: identical point positions in the pdf, png and svg.
  geom_jitter(position = position_jitter(width = 0.12, seed = 20260426), size = 2) +
  facet_wrap(~ module, scales = "free_y") +
  scale_colour_manual(values = COL_COND, guide = "none") +
  labs(x = NULL, y = "Module eigengene (tail samples)",
       title = "Eigengene scores of DMP-enriched modules") +
  theme_pub() + theme(strip.background = element_blank(),   # strip labels without a box
                      # Title at size 9 so that it is not clipped on the right.
                      plot.title = element_text(size = 9, face = "bold"))
save_gg(p_eig, FIGM, "fig7c_eigengene_scores_tail",
        3.8, 1.36 + 1.05 * ceiling(length(me_cols) / 2))  # width set so that the title fits

# Additional network detail, computed on the network of section 5: module-trait heatmap, module sizes,
# module membership (kME) and hub genes, and GO enrichment for all modules.
mod_pal <- setNames(sort(unique(modColors)), sort(unique(modColors)))  # module -> its colour

# ---- 9. Module-trait heatmap -------------------------------------------------
# Traits are the experiment groups (TailControl, TailAmputated, EyeControl, ..., kept separate), one-hot
# encoded. Pooled condition and tissue dummies are not used, because they would merge controls from
# different tissues into a single "control" column.
# Figure: fig7_s5_module_trait_heatmap. Not reported in the paper.
cat("[9] module-trait heatmap (tissue x condition groups)\n")
# Groups come from meta$group (assigned once in section 1) and are not derived again from the sample
# names: pattern matching on the renamed <Group><n> samples would fail without an error.
s   <- rownames(meta)
grp <- meta$group
stopifnot(!anyNA(grp))
ord <- intersect(c("Ovotestis","Juvenile","Head","TailControl","TailAmputated",
                   "EyeControl","EyeAmputated","FungicideControl","FungicideTreated",
                   "IrradiatedControl","IrradiatedTreated"), unique(grp))
traits <- model.matrix(~ 0 + factor(grp, levels = ord)); colnames(traits) <- ord
rownames(traits) <- s; traits <- traits[rownames(MEs), , drop = FALSE]
mtc <- cor(MEs, traits, use = "p")
# STAT TEST: module-trait association = Pearson correlation (cor, above) with the Student asymptotic
# p-value of WGCNA (corPvalueStudent, n = number of samples); shown on the heatmap.
mtp <- corPvalueStudent(mtc, nrow(MEs))
# BH adjustment across the whole module x trait grid, which is one family of tests; the Methods state
# that these p-values are adjusted.
mtp <- matrix(p.adjust(mtp, "BH"), nrow(mtp), dimnames = dimnames(mtp))
data.table::fwrite(data.table::data.table(module = rownames(mtc), as.data.frame(mtc)),
                   file.path(DAT, "module_trait_cor.tsv"), sep = "\t")
data.table::fwrite(data.table::data.table(module = rownames(mtp), as.data.frame(mtp)),
                   file.path(DAT, "module_trait_fdr.tsv"), sep = "\t")
txt <- paste0(signif(mtc, 2), "\n(", signif(mtp, 1), ")"); dim(txt) <- dim(mtc)
save_base(FIGS, "fig7_s5_module_trait_heatmap", 8, 7.5, function() {
  par(mar = c(9, 8, 3, 1))
  labeledHeatmap(Matrix = mtc, xLabels = colnames(mtc), yLabels = rownames(mtc),
    ySymbols = rownames(mtc), colorLabels = FALSE, colors = blueWhiteRed(50),
    textMatrix = txt, setStdMargins = FALSE, cex.text = 0.45, cex.lab = 0.7,
    zlim = c(-1, 1), main = "Module-trait relationships (tissue + condition)")
})
# Second write of module_trait_cor.tsv (same content as the write above).
fwrite(data.table(module = rownames(mtc), mtc), file.path(DAT, "module_trait_cor.tsv"), sep = "\t")

# ---- 10. Module sizes --------------------------------------------------------
# Figure: fig7_s6_module_sizes. Not reported in the paper.
cat("[10] module sizes\n")
sz <- as.data.table(sort(table(modColors), decreasing = TRUE)); setnames(sz, c("module", "n_genes"))
fwrite(sz, file.path(DAT, "module_sizes.tsv"), sep = "\t")
sz[, module := factor(module, levels = module)]
p_sz <- ggplot(sz, aes(module, n_genes, fill = module)) + geom_col() +
  geom_text(aes(label = n_genes), vjust = -0.3, size = 2.4) +
  scale_fill_manual(values = mod_pal, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Number of genes", title = "Module sizes (all genes per module)") +
  theme_pub() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
save_gg(p_sz, FIGS, "fig7_s6_module_sizes", 8, 3.5)

# ---- 11. Module membership (kME) and hub genes -------------------------------
# Hub = gene of a non-grey module in the top 10% of intramodular connectivity of its module and with
# |kME| >= 0.80.
# Figures: fig7_s7_hub_counts, fig7_s8_module_membership. Not reported in the paper.
cat("[11] module membership (kME) + hub genes\n")
nGenes <- ncol(datExpr)
kME <- as.matrix(signedKME(datExpr, MEs, outputColumnName = "kME"))
mm_idx <- match(paste0("kME", modColors), colnames(kME))
MM <- rep(NA_real_, nGenes); ok <- !is.na(mm_idx)
MM[ok] <- kME[cbind(which(ok), mm_idx[ok])]               # kME of a gene to its own module
kWithin <- setNames(rep(NA_real_, nGenes), colnames(datExpr)); kWs <- kWithin
for (m in mods) {                                        # intramodular connectivity per module
  idx <- which(modColors == m); g <- colnames(datExpr)[idx]
  if (length(g) < 3) next
  adj <- adjacency(datExpr[, g, drop = FALSE], power = soft_power, type = "signed")
  kin <- rowSums(adj) - 1; rm(adj); gc(verbose = FALSE)
  kWithin[idx] <- kin; kWs[idx] <- kin / max(kin)
}
kin_thr <- tapply(kWs, modColors, quantile, probs = 0.90, na.rm = TRUE)
is_hub <- (modColors != "grey") & !is.na(MM) & (kWs >= kin_thr[modColors]) & (abs(MM) >= 0.80)
is_hub[is.na(is_hub)] <- FALSE
mm_tbl <- data.table(gene_id = colnames(datExpr), module = modColors,
                     ModuleMembership = MM, kWithin = kWithin, kWithin_scaled = kWs, is_hub = is_hub)
fwrite(mm_tbl, file.path(DAT, "module_membership_hubs.tsv"), sep = "\t")
cat(sprintf("  %d hub genes (top 10%% kWithin & |kME|>0.8)\n", sum(is_hub)))

hc <- as.data.table(table(module = factor(mm_tbl$module[mm_tbl$is_hub], levels = mods)))
setnames(hc, c("module", "n_hub")); hc[, module := factor(module, levels = mods)]
p_hub <- ggplot(hc, aes(module, n_hub, fill = module)) + geom_col() +
  geom_text(aes(label = n_hub), vjust = -0.3, size = 2.4) +
  scale_fill_manual(values = mod_pal, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Hub genes", title = "Hub genes per module",
       subtitle = "hub = top 10% intramodular connectivity & |kME| > 0.8") +
  theme_pub() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
save_gg(p_hub, FIGS, "fig7_s7_hub_counts", 8, 3.5)

mmp <- mm_tbl[module != "grey" & is.finite(kWithin)]
p_mm <- ggplot(mmp, aes(ModuleMembership, kWithin, colour = is_hub)) +
  geom_point(size = 0.4, alpha = 0.5) + facet_wrap(~ module, scales = "free_y") +
  scale_colour_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "grey70"), name = "Hub") +
  labs(x = "Module membership (kME)", y = "Intramodular connectivity (kWithin)",
       title = "Module membership vs connectivity (hubs in orange)") +
  theme_pub() + theme(axis.text = element_text(size = 5), strip.background = element_blank())
save_gg(p_mm, FIGS, "fig7_s8_module_membership", 11, 8)

# ---- 11b. Hub genes vs DMP and DMR carriage ----------------------------------
# A sharper question than in sections 6 and 6b: do the methylation changes land on the genes that matter
# to the network (hubs) or on ordinary module members? Hub vs non-hub genes are tested for DMP and DMR
# carriage network-wide; per module, the share of hubs carrying each mark is reported. Gene length is
# handled as a confounder: the median hub and non-hub gene length is reported beside every OR, and a CMH
# test stratified by length tertile accompanies the unadjusted Fisher OR.
# Figure: fig7_s9_hub_dmp_dmr. Not reported in the paper.
cat("[11b] hub genes vs DMP / DMR carriage\n")
gene_gr8 <- gff[gff$type == "gene"]
gid8  <- sub(";.*", "", as.character(mcols(gene_gr8)$ID))
glen8 <- setNames(width(gene_gr8), gid8)
note8 <- vapply(mcols(gene_gr8)$Note, function(x) if (length(x)) as.character(x)[1] else NA_character_, character(1))
sym8  <- setNames(sub("^Similar to ([^:]+):.*$", "\\1", note8), gid8)
sym8[!grepl("^Similar to [^:]+:", note8)] <- NA
disp8 <- function(g) ifelse(is.na(sym8[g]), g, sym8[g])      # gene symbol, else the LOC id

hubs <- copy(mm_tbl)
hubs[, `:=`(has_dmp = gene_id %in% dmp_genes, has_dmr = gene_id %in% dmr_genes,
            gene_len = glen8[gene_id], symbol = disp8(gene_id))]
fwrite(hubs[is_hub == TRUE][order(module, -abs(ModuleMembership))][
         , .(gene_id, symbol, module, ModuleMembership, kWithin_scaled, gene_len, has_dmp, has_dmr)],
       file.path(DAT, "hub_genes_dmp_dmr.tsv"), sep = "\t")

hub_test <- function(col) {                                  # hub vs non-hub, network-wide
  x <- hubs[module != "grey" & !is.na(gene_len)]
  # STAT TEST: two-sided Fisher's exact (hub vs feature); plus a Cochran-Mantel-Haenszel
  # test (mantelhaen.test) stratified by gene-length tertile to control the length confound.
  ft <- fisher.test(table(factor(x$is_hub, c(TRUE, FALSE)), factor(x[[col]], c(TRUE, FALSE))))
  x[, ltert := cut(gene_len, quantile(gene_len, 0:3/3, na.rm = TRUE), include.lowest = TRUE)]
  cmh <- tryCatch(mantelhaen.test(table(factor(x$is_hub, c(TRUE, FALSE)),
                                        factor(x[[col]], c(TRUE, FALSE)), x$ltert)),
                  error = function(e) NULL)
  data.table(mark = toupper(sub("has_", "", col)),
             n_hub = sum(x$is_hub), n_hub_mark = sum(x$is_hub & x[[col]]),
             pct_hub = 100 * mean(x[[col]][x$is_hub]), pct_nonhub = 100 * mean(x[[col]][!x$is_hub]),
             OR = unname(ft$estimate), p = ft$p.value,
             OR_len_adj = if (is.null(cmh)) NA_real_ else unname(cmh$estimate),
             p_len_adj  = if (is.null(cmh)) NA_real_ else cmh$p.value,
             med_len_hub = median(x$gene_len[x$is_hub]), med_len_nonhub = median(x$gene_len[!x$is_hub]))
}
hub_overall <- rbindlist(lapply(c("has_dmp", "has_dmr"), hub_test))
fwrite(hub_overall, file.path(DAT, "hub_dmp_dmr_enrichment.tsv"), sep = "\t")
print(hub_overall)

# per module: what fraction of that module's hubs carries a DMP / a DMR
hub_mod <- hubs[is_hub == TRUE, .(n_hub = .N, n_dmp = sum(has_dmp), n_dmr = sum(has_dmr),
                                  pct_dmp = 100 * mean(has_dmp), pct_dmr = 100 * mean(has_dmr)),
                by = module][order(-n_hub)]
fwrite(hub_mod, file.path(DAT, "hub_dmp_dmr_by_module.tsv"), sep = "\t")
cat("  hub genes carrying a DMR (all modules):\n")
print(hubs[is_hub == TRUE & has_dmr == TRUE][order(module)][
        , .(symbol, gene_id, module, kME = round(ModuleMembership, 2))])

hm_long <- melt(hub_mod[, .(module, DMP = pct_dmp, DMR = pct_dmr)], id.vars = "module",
                variable.name = "mark", value.name = "pct")
p_hubmeth <- ggplot(hm_long, aes(reorder(module, -pct), pct, fill = mark)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c(DMP = "#2C7FB8", DMR = "#1B9E9E"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "WGCNA module", y = "% of hub genes carrying the mark",
       title = "Methylation changes in hub genes",
       subtitle = sprintf("DMP: hubs %.1f%% vs other module genes %.1f%% (OR %.2f, p = %.2g; length-adjusted OR %.2f)",
                          hub_overall$pct_hub[1], hub_overall$pct_nonhub[1], hub_overall$OR[1],
                          hub_overall$p[1], hub_overall$OR_len_adj[1])) +
  theme_pub() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
save_gg(p_hubmeth, FIGS, "fig7_s9_hub_dmp_dmr", 8, 4)

# ---- 11c. Hub DMRs: methylation change vs expression change ------------------
# A hub gene picks up a DMR: does its transcription follow? One row per hub DMR: the DMR effect size
# beside the DESeq2 log2FC of the gene. Sign convention: dMeth = control - amputated, so a positive
# value means that the region loses methylation on amputation. The panel shows gene-body DMRs (exon +
# intron), where essentially all of them fall. Two definitions of differential expression exist and must
# not be mixed; both are written to the table (de_paper: padj < 0.05 and |log2FC| >= 1; de_padj_only:
# padj < 0.05).
# Figure: fig7_s10_hub_dmr_meth_vs_expression. Not reported in the paper.
cat("[11c] hub DMRs: dMeth vs log2FC\n")
DE_TAIL8 <- file.path(PIPE, "01_genome_toolkit/data/gene_de_tail.tsv")
dmr_full <- fread(DMR_TSV)[, .(gene_id, region, nCG, dmr_len = length,
                               dmr_chr = chr, dmr_start = start, dmr_end = end,
                               meth_ctrl = meanMethy1, meth_amp = meanMethy2,
                               dMeth = diff.Methy, direction)]
de8 <- fread(DE_TAIL8)[, .(gene_id, baseMean, log2FoldChange, padj, symbol)]
hub_dmr <- merge(dmr_full[gene_id %in% hubs[is_hub == TRUE]$gene_id],
                 hubs[is_hub == TRUE, .(gene_id, module, kME = ModuleMembership, gene_len)],
                 by = "gene_id")
hub_dmr <- merge(hub_dmr, de8, by = "gene_id", all.x = TRUE)
hub_dmr[, `:=`(dmp_enriched_module = module %in% enriched,
               de_paper = !is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 1,
               de_padj_only = !is.na(padj) & padj < 0.05)]
setorder(hub_dmr, module, -dMeth)
fwrite(hub_dmr, file.path(DAT, "hub_dmr_meth_vs_expression.tsv"), sep = "\t")
cat(sprintf("  %d DMRs in %d hub genes; DE at the paper rule: %d; at padj<0.05 only: %d\n",
            nrow(hub_dmr), uniqueN(hub_dmr$gene_id), sum(hub_dmr$de_paper), sum(hub_dmr$de_padj_only)))
print(hub_dmr[, .(symbol, module, region, nCG, meth_ctrl = round(meth_ctrl, 3),
                  meth_amp = round(meth_amp, 3), dMeth = round(dMeth, 3),
                  LFC = round(log2FoldChange, 2), padj = signif(padj, 2))])

# The panel: gene-body DMRs, methylation change against expression change. Every DMR-bearing gene is
# drawn in grey as background, so that the hubs are read in context.
gb <- merge(dmr_full[region %in% c("Exon", "Intron")], de8, by = "gene_id")
gb <- merge(gb, hubs[, .(gene_id, is_hub, module)], by = "gene_id", all.x = TRUE)
gb <- gb[is.finite(log2FoldChange) & is.finite(dMeth)]
gb[, is_hub := !is.na(is_hub) & is_hub]
rho <- suppressWarnings(cor(gb$dMeth, gb$log2FoldChange, method = "spearman", use = "complete.obs"))
rho_h <- suppressWarnings(cor(gb[is_hub == TRUE]$dMeth, gb[is_hub == TRUE]$log2FoldChange,
                              method = "spearman", use = "complete.obs"))
lab_gb <- gb[is_hub == TRUE][order(-abs(log2FoldChange))][seq_len(min(12, .N))]
p_gb <- ggplot(gb, aes(dMeth, log2FoldChange)) +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(data = gb[is_hub == FALSE], colour = "grey78", size = 0.7, alpha = 0.6) +
  geom_point(data = gb[is_hub == TRUE], colour = "#D55E00", size = 1.6) +
  ggrepel::geom_text_repel(data = lab_gb, aes(label = ifelse(is.na(symbol) | symbol == "", gene_id, symbol)),
                           size = 2.3, max.overlaps = 20, segment.colour = "grey70") +
  labs(x = expression(Delta*"Meth (control - amputated)"), y = expression(log[2]~"fold change"),
       title = "Gene-body DMRs: methylation change vs expression change",
       subtitle = sprintf("hub genes in orange (n = %d DMRs); Spearman rho = %.3f all, %.3f hubs",
                          nrow(gb[is_hub == TRUE]), rho, rho_h)) +
  theme_pub()
save_gg(p_gb, FIGS, "fig7_s10_hub_dmr_meth_vs_expression", 7, 5)

# The correlation between gene-body DMRs and expression over all genes is a decoupling statistic and is
# computed in 06_decoupling (dmr_de_correlation.tsv). This script keeps only the hub-specific view
# above.

# ---- 11e. Transcription factor content of the hubs ---------------------------
# Classic expectation: hubs are regulators. A TF is a JASPAR2024 CORE animal TF whose name matches the
# symbol of a D. laeve gene (EviAnn "Similar to SYM:" note, else eggNOG Preferred_name). No motif
# scanning is done here. Limits, stated so that the result is not over-read: this is a symbol match by
# name (the PWM library of the paper requires sequence orthology; see the TF section of
# 01_genome_toolkit), and it counts only TFs that have a JASPAR motif, so it is a lower bound on the TF
# repertoire.
# Figure: fig7_s12_hub_tf_content. Not reported in the paper.
cat("[11e] TF content of the WGCNA hubs\n")
suppressPackageStartupMessages(library(RSQLite))
con <- dbConnect(SQLite(), JASPAR_SQLITE)
jn  <- dbGetQuery(con, paste0("SELECT DISTINCT m.NAME FROM MATRIX m ",
        "JOIN MATRIX_ANNOTATION a ON m.ID=a.ID WHERE m.COLLECTION='CORE' AND ",
        "a.TAG='tax_group' AND a.VAL IN ('vertebrates','insects','nematodes','urochordates')"))
dbDisconnect(con)
tf_syms <- unique(toupper(unlist(strsplit(jn$NAME, "::|/"))))     # split heterodimer names
cat(sprintf("  %d JASPAR2024 CORE animal TF symbols\n", length(tf_syms)))
# D. laeve symbol per locus: EviAnn "Similar to SYM:" first, else eggNOG Preferred_name.
note8b <- vapply(mcols(gene_gr8)$Note, function(x) if (length(x)) as.character(x)[1] else NA_character_, character(1))
evi8   <- toupper(sub("^Similar to ([^:]+):.*$", "\\1", note8b)); evi8[!grepl("^Similar to [^:]+:", note8b)] <- NA
egg8   <- fread(EMAPPER, sep = "\t", quote = "", header = TRUE, skip = "#query", na.strings = c("-","","NA"), fill = TRUE)
setnames(egg8, 1, "query"); egg8 <- egg8[!startsWith(query, "##")]; egg8[, locus := sub("-mRNA-.*$", "", query)]
egg8m  <- unique(egg8[locus %in% gid8 & !is.na(Preferred_name), .(gene_id = locus, egg = toupper(Preferred_name))], by = "gene_id")
tfmap  <- merge(data.table(gene_id = gid8, evi = evi8), egg8m, by = "gene_id", all.x = TRUE)
tfmap[, sym_use := fifelse(!is.na(evi), evi, egg)]
tfmap[, is_tf := !is.na(sym_use) & sym_use %in% tf_syms]
cat(sprintf("  %d D. laeve loci flagged as TFs\n", sum(tfmap$is_tf)))

# `net` now shadows the blockwiseModules object of section 5, which is not used after that section.
net <- merge(mm_tbl, tfmap[, .(gene_id, sym_use, is_tf)], by = "gene_id", all.x = TRUE)
net[, is_tf := !is.na(is_tf) & is_tf]            # genes with no ortholog symbol -> not a TF
net <- net[module != "grey"]
# STAT TEST: two-sided Fisher's exact test: are hub genes enriched for transcription factors?
ft_tf <- fisher.test(table(factor(net$is_hub, c(TRUE, FALSE)), factor(net$is_tf, c(TRUE, FALSE))))
cat(sprintf("  network: %d genes (%d TFs, %.1f%%);  hubs: %d (%d TFs, %.1f%%);  Fisher OR %.2f p %.3g\n",
            nrow(net), sum(net$is_tf), 100*mean(net$is_tf), sum(net$is_hub),
            sum(net$is_hub & net$is_tf), 100*mean(net$is_tf[net$is_hub]),
            unname(ft_tf$estimate), ft_tf$p.value))
tf_by_mod <- net[, .(n_genes = .N, n_tf = sum(is_tf), n_hub = sum(is_hub),
                     n_hub_tf = sum(is_hub & is_tf)), by = module][order(-n_hub_tf)]
fwrite(tf_by_mod, file.path(DAT, "module_tf_content.tsv"), sep = "\t")
fwrite(net[is_hub == TRUE & is_tf == TRUE][order(module, -ModuleMembership),
           .(gene_id, symbol = sym_use, module, ModuleMembership, kWithin_scaled)],
       file.path(DAT, "hub_transcription_factors.tsv"), sep = "\t")
cat("  hub TFs:\n"); print(net[is_hub == TRUE & is_tf == TRUE][order(module), .(sym_use, gene_id, module)])
p_tf <- {
  mm <- rbind(`all module genes` = 100 * tf_by_mod$n_tf / tf_by_mod$n_genes,
              hubs = 100 * tf_by_mod$n_hub_tf / pmax(tf_by_mod$n_hub, 1))
  colnames(mm) <- tf_by_mod$module
  function() { par(mar = c(6, 4.5, 3, 1))
    barplot(mm, beside = TRUE, col = c("grey70", "#D55E00"), border = NA, las = 2, cex.names = 0.7,
            ylab = "% transcription factors", ylim = c(0, max(mm, na.rm = TRUE) * 1.15),
            main = "TF content of modules and their hubs")
    legend("topright", legend = rownames(mm), fill = c("grey70", "#D55E00"), bty = "n", cex = 0.8) }
}
save_base(FIGS, "fig7_s12_hub_tf_content", 8, 4.5, p_tf)

# ---- 12. GO enrichment for all modules ---------------------------------------
# Figure: fig7_s9_go_all_modules (PDF only). Not reported in the paper.
cat("[12] GO for all modules\n")
go_all_mods <- rbindlist(lapply(mods, function(m) {
  r <- enrich_module(mod_dt$gene_id[mod_dt$module == m]); if (is.null(r)) return(NULL); cbind(module = m, r)
}), fill = TRUE)
if (nrow(go_all_mods)) {
  fwrite(go_all_mods, file.path(DAT, "module_go_all.tsv"), sep = "\t")
  # Multi-page PDF, one dot-plot page per module; the title carries the module name only. The stem
  # fig7_s9 is shared with fig7_s9_hub_dmp_dmr; the file names differ, so nothing is overwritten.
  pdf(if ("fig7_s9_go_all_modules" %in% PAPER_FIGURES) file.path(FIGS, "fig7_s9_go_all_modules.pdf") else NULL, width = 8, height = 6)
  for (m in mods) {
    r <- go_all_mods[module == m]
    if (!nrow(r)) { plot.new(); title(main = paste0("module ", m, ": no GO terms")); next }
    top <- head(r[order(p)], 15)
    top[, desc_w := vapply(description, function(s) paste(strwrap(s, 34), collapse = "\n"), character(1))]
    top[, label := factor(make.unique(desc_w), levels = rev(make.unique(desc_w)))]
    print(ggplot(top, aes(fold, label, colour = padj, size = k)) +
      geom_point() + geom_vline(xintercept = 1, linetype = 2, colour = "grey60") +
      scale_colour_gradient(low = "#7B241C", high = "#F5CBA7", name = "BH FDR",
                            guide = guide_colourbar(reverse = TRUE)) +
      scale_size_continuous(range = c(2, 7), name = "Genes") +
      labs(x = "Fold enrichment", y = NULL,
           title = sprintf("GO enrichment — module %s", m)) + theme_pub())
  }
  dev.off()
  # The log line below prints fig8_s9_go_all_modules.pdf; the file written is
  # fig7_s9_go_all_modules.pdf.
  cat("  saved fig8_s9_go_all_modules.pdf (one dot-plot page per module)\n")
} else cat("  no GO terms evaluable across modules\n")

# ---- Reproducibility: record the exact package versions this run used --------
writeLines(capture.output(sessionInfo()), file.path(BATCH, "sessionInfo_07_wgcna.txt"))
cat("[07_wgcna] done\n")
