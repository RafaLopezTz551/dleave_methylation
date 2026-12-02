#!/usr/bin/env Rscript
# ==============================================================================
# 02_landscape.R
# Purpose : Baseline methylome: methylation per sample, chromosome and genomic region, its relation to gene
#           expression (gene bodies, TSS, gene segments), and the agreement between PacBio HiFi and WGBS.
# Paper   : Fig. 2, Fig. 3, Fig. S3, Fig. S4, Fig. S5, Fig. S6 (file by file in README.md).
# Input   : Tables and objects written by 01_genome_toolkit. Cluster files: the 4 lines marked "cluster
#           path" below.
# Output  : 02_landscape/data (tables), 02_landscape/objects (cached R objects), 02_landscape/figures/main
#           and figures/supplementary (only the figure files the manuscript includes).
# Run     : sbatch 02_landscape/jobs/02_landscape.slurm from the repository root; bash run_all.slurm runs
#           all steps in order.
# Needs   : R 4.4.1 with Biostrings, bsseq, data.table, DESeq2, GenomeInfoDb, GenomicRanges, ggplot2,
#           IRanges, patchwork, rtracklayer, scales. Versions as last run are in software_versions/.
# ==============================================================================
# Sections, in file order. The numbers follow the progress labels that the code prints, so [8b] and [8c]
# come after [9f]. Figures are named by the file name the code writes.
#   [0]  Setup: seed, packages, paths, palettes, helpers
#   [1]  Build strand-collapsed bsseq from the 4 CpG reports (cached)
#   [2]  GFF gene models
#   [3]  Tail expression deciles (HTSeq -> DESeq2 VST)
#   [4]  Per-chromosome methylation, 1 Mb windows: figS_per_chromosome_methylation
#   [4b] Global CpG methylation per sample (drawn in [9e])
#   [5]  Pooled genome-wide methylation, 1 Mb windows: table and x axis for figS_genomewide_1mb
#   [5b] Region sets (promoter / exon / intron / intergenic)
#   [6]  Mean methylation per region: fig2e_region_methylation
#   [6b] Share of methylated reads per region: fig2j_region_methylation_pie
#   [7]  Gene-body methylation per gene, by expression decile: tables
#   [7b] Methylation vs expression statistics and the decile-10 dip; then the box plots of [7]:
#        fig2f_genebody_methylation_decile_blastema, figS_genebody_methylation_decile_control,
#        figS_genebody_methylation_decile_pooled
#   [8]  Gene-body metagene by decile: figS_genebody_metagene_decile
#   [9]  TSS ± 5 kb metagene by decile, three conditions (9a HiFi bodywall methylome, 9b bodywall
#        expression deciles, 9c binning and figures): fig2d_tss5kb_metagene_decile,
#        fig2d_tss5kb_metagene_decile_blastema, figS_tss5kb_delta_metagene
#   [9d] Mitochondrial methylation, three groups: figS_mt_methylation_3groups
#   [9e] Global methylation, three groups: figS_global_methylation_3groups,
#        fig2a_global_methylation_per_sample, figS_genomewide_1mb
#   [9f] HiFi vs WGBS agreement statistics
#   [8b] Discrete-region metagene, WGBS tail: figS_region_decile_metagene_wgbs_tail,
#        fig2g_region_decile_metagene_blastema, figS_region_decile_metagene_wgbs_control
#   [8c] Discrete-region metagene, HiFi bodywall: figS_region_decile_metagene_bodywall
#   [10] Sample PCA and correlation on 1 Mb-window beta: fig2i_sample_pca_correlation
#   [11] Session information
#
# Method notes
#   Sequences : keep_chr = chr1-31 plus the mitochondrial scaffold HiC_scaffold_1563 (32 sequences).
#   Samples   : WGBS tail C1, C2 (control) and A1, A2 (amputated; labelled blastema in figures and tables).
#               PacBio HiFi bodywall BW1, BW2.
#   WGBS      : MCALL holds the 4 Bismark CpG reports. The two strands of each CpG are summed, and only CpGs
#               with coverage >= 5 in all four samples are kept. The object is cached as
#               objects/bsseq_cov5_chrmt.rds and is reused by later steps.
#   HiFi      : HIFI holds the bodywall 5mC calls (methbat, sample{1,2}.5mC.bed.gz), already strand-combined.
#               Only CpGs with coverage >= 5 in both samples are kept. Cached as
#               objects/hifi_bodywall_cpg_persample_chrmt.rds.
#   Genes     : GFF holds the EviAnn gene models. The object 01_genome_toolkit/objects/gff_chrmt.rds is used
#               if present; otherwise the GFF is imported.
#   Expression: HTSEQ holds HTSeq gene counts for tail (C1S1-C4S4 control, T2S6-T4S8 amputated) and bodywall
#               (dcrep1, dcrep2, dcrep3, dcrep6). Genes with >= 5 reads in >= 2 libraries are kept, counts
#               are transformed with the DESeq2 VST, and deciles are taken on the mean VST value.
#   DE genes  : 01_genome_toolkit/data/gene_de_tail.tsv, used for the decile-10 comparison in [7b].
#   Caches    : delete an .rds file in objects/ to force its rebuild.
#   Seed      : fixed at 20260426.
#   Resources : a clean run took about 3 min and about 96 GB of memory. The package versions of the run are
#               written to sessionInfo_02_landscape.txt.
# ==============================================================================

# ---- [0] Setup: seed, packages, paths, palettes, helpers ----------------------

set.seed(20260426)
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(IRanges)
  library(Biostrings); library(bsseq); library(ggplot2); library(scales)
  library(patchwork)
})
# rtracklayer and DESeq2 are attached later, where first used.

# Paths: inputs are only read; everything this script writes stays inside 02_landscape/.
PIPE   <- Sys.getenv("METH_PIPE"); stopifnot("set METH_PIPE to the repository root" = nzchar(Sys.getenv("METH_PIPE")))
GFF    <- "/mnt/data/alfredvar/30-Genoma/31-Alternative_Annotation_EviAnn/derLaeGenome_namesDlasi_v2.fasta.functional_note.pseudo_label.gff"  # cluster path: edit to run elsewhere
HTSEQ  <- "/mnt/data/alfredvar/jmiranda/20-Transcriptomic_Bulk/25-metaAnalysisTranscriptome/counts_HTseq_EviAnn"  # cluster path: edit to run elsewhere
MCALL  <- "/mnt/data/alfredvar/jmiranda/50-Genoma/51-Metilacion/09_methylation_calls"  # cluster path: edit to run elsewhere
CPG <- c(C1 = file.path(MCALL, "C1.CpG_report.txt.gz"),
         C2 = file.path(MCALL, "C2.CpG_report.txt.gz"),
         A1 = file.path(MCALL, "A1.CpG_report.txt.gz"),
         A2 = file.path(MCALL, "A2.CpG_report.txt.gz"))
B01    <- file.path(PIPE, "01_genome_toolkit/objects")            # output of 01_genome_toolkit
BATCH  <- file.path(PIPE, "02_landscape")
OBJ <- file.path(BATCH, "objects"); DAT <- file.path(BATCH, "data")
FIGM <- file.path(BATCH, "figures/main"); FIGS <- file.path(BATCH, "figures/supplementary")
for (d in c(OBJ, DAT, FIGM, FIGS)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

keep_chr <- c(paste0("chr", 1:31), "HiC_scaffold_1563")  # chr1-31 + mitochondrial scaffold
`%||%` <- function(a, b) if (is.null(a)) b else a

COL_COND <- c(Control = "#2166AC", Amputated = "#B2182B")   # blue / red
# Region palette (same as in 05_differential).
COL_REGION <- c(Promoter = "#2C7FB8", Exon = "#1B9E9E", Intron = "#6A51A3", Intergenic = "#7FB3D5")
DECILE_PAL <- grDevices::colorRampPalette(c("#E07B6A","#6FAE6F","#5FB3C4","#7A5BAA","#3D2A66"))(10)

theme_pub <- function(base_size = 9) theme_classic(base_size = base_size, base_family = "sans") +
  theme(plot.title = element_text(size = 10, face = "bold"),
        plot.subtitle = element_text(size = 8, colour = "grey30"),
        panel.grid.major.y = element_line(linewidth = 0.25, colour = "grey90"))
# Figure files of this step that the manuscript includes. The save functions write only these;
# plots built for other figures are not written.
PAPER_FIGURES <- c("fig2a_global_methylation_per_sample", "fig2e_region_methylation",
                   "fig2f_genebody_methylation_decile_blastema", "fig2g_region_decile_metagene_blastema",
                   "figS_mt_methylation_3groups", "figS_region_decile_metagene_bodywall",
                   "figS_tss5kb_delta_metagene", "fig2d_tss5kb_metagene_decile", "figS_genomewide_1mb")
save_fig <- function(p, dir, name, w, h) {
  if (!(name %in% PAPER_FIGURES)) return(invisible(NULL))   # not in the manuscript: not written
  # cairo_pdf so Unicode glyphs (the β in axis labels) render in the PDF
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(dir, paste0(name, ".png")), p, width = w, height = h, dpi = 150)
  ggsave(file.path(dir, paste0(name, ".svg")), p, width = w, height = h)
  cat(sprintf("  saved %s\n", name))
}

# ---- [1] Build strand-collapsed bsseq from the 4 CpG reports (cached) ---------
# The C on the minus strand is collapsed onto its plus-strand partner and the counts are summed. Only
# CpGs with coverage >= 5 in all four samples are kept.
# The cache name carries the sequence set: _chrmt = chr1-31 + mitochondrial scaffold.
# The cache is rebuilt when it is missing or older than a CpG report. After a code change, delete the
# .rds to force a rebuild.
cat("[1] bsseq (strand-collapsed CpG, cov>=5 all samples)\n")
bs_rds <- file.path(OBJ, "bsseq_cov5_chrmt.rds")
stale_cache <- function(cache, inputs) !file.exists(cache) || any(file.mtime(inputs) > file.mtime(cache))
if (!stale_cache(bs_rds, CPG)) {
  bs <- readRDS(bs_rds)
} else {
  read_one <- function(f) {
    d <- fread(f, header = FALSE,
               col.names = c("chr","pos","strand","meth","unmeth","context","tri"))
    d <- d[chr %in% keep_chr & context == "CG"]
    d[strand == "-", pos := pos - 1L]                 # collapse onto the + strand CpG
    d[, .(meth = sum(meth), unmeth = sum(unmeth)), by = .(chr, pos)]
  }
  dl <- lapply(names(CPG), function(s) { x <- read_one(CPG[[s]]); x[, sample := s]; x })
  dt <- rbindlist(dl)
  wide <- dcast(dt, chr + pos ~ sample, value.var = c("meth","unmeth"))
  for (s in names(CPG)) wide[, paste0("cov_", s) := get(paste0("meth_", s)) + get(paste0("unmeth_", s))]
  keep <- wide[, Reduce(`&`, lapply(names(CPG), function(s) get(paste0("cov_", s)) >= 5))]
  wide <- wide[keep]
  M  <- as.matrix(wide[, lapply(names(CPG), function(s) get(paste0("meth_", s)))])
  Cv <- as.matrix(wide[, lapply(names(CPG), function(s) get(paste0("cov_",  s)))])
  colnames(M) <- colnames(Cv) <- names(CPG)
  bs <- BSseq(chr = wide$chr, pos = wide$pos, M = M, Cov = Cv, sampleNames = names(CPG))
  pData(bs)$condition <- c("Control","Control","Amputated","Amputated")
  saveRDS(bs, bs_rds)
}
# re-filter the cached object, as a safeguard
chrs <- as.character(seqnames(bs)); bs <- bs[chrs %in% keep_chr, ]
gr <- granges(bs)
M  <- as.matrix(getCoverage(bs, type = "M")); Cv <- as.matrix(getCoverage(bs, type = "Cov"))
# design read from the object, not parsed from sample names
samp <- sampleNames(bs); cond <- as.character(pData(bs)$condition)
stopifnot(identical(sort(unique(cond)), c("Amputated", "Control")))
cat(sprintf("  %s CpGs x %d samples\n", format(nrow(M), big.mark = ","), ncol(M)))

# Pooled per-condition read counts, per-sample mean beta and their global mean (used by several figures).
M_ctrl <- rowSums(M[, cond == "Control", drop = FALSE]); C_ctrl <- rowSums(Cv[, cond == "Control", drop = FALSE])
M_amp  <- rowSums(M[, cond == "Amputated", drop = FALSE]); C_amp  <- rowSums(Cv[, cond == "Amputated", drop = FALSE])
beta_cpg_per <- colMeans(M / pmax(Cv, 1L), na.rm = TRUE)
gmean_global <- mean(beta_cpg_per)

# ---- [2] GFF gene models -----------------------------------------------------
# Uses the object written by 01_genome_toolkit if present; otherwise imports the GFF.
cat("[2] gff\n")
gff_rds <- file.path(B01, "gff_chrmt.rds")
if (file.exists(gff_rds)) {
  gff <- readRDS(gff_rds)
} else {
  suppressPackageStartupMessages(library(rtracklayer))
  gff <- import(GFF); gff <- gff[as.character(seqnames(gff)) %in% keep_chr]
  # The mitochondrial scaffold has no EviAnn features, so keep only the levels that are present, then
  # add the empty mitochondrial level to match the 32 sequences of the genome.
  gff <- GenomeInfoDb::keepSeqlevels(gff, intersect(keep_chr, GenomeInfoDb::seqlevels(gff)),
                                     pruning.mode = "coarse")
  GenomeInfoDb::seqlevels(gff) <- keep_chr
}
gene_gr <- gff[gff$type == "gene"]

# ---- [3] Tail expression deciles (HTSeq -> DESeq2 VST) ------------------------
cat("[3] tail expression deciles\n")
suppressPackageStartupMessages(library(DESeq2))
tail_s <- c("C1S1","C2S2","C3S3","C4S4","T2S6","T3S7","T4S8")
cl <- lapply(tail_s, function(s) {
  x <- fread(file.path(HTSEQ, paste0(s, "_htseq_gene_counts.txt")),
             header = FALSE, col.names = c("gene_id","count"))
  x[!startsWith(gene_id, "__")]
})
gids <- cl[[1]]$gene_id
# HTSeq files must share row order; otherwise counts are silently misassigned
stopifnot(sapply(cl, function(x) identical(x$gene_id, gids)))
cm <- sapply(cl, function(x) x$count); rownames(cm) <- gids; colnames(cm) <- tail_s
# genes on keep_chr (gff is already filtered)
gid_chr <- sub(";.*", "", as.character(mcols(gff[gff$type == "gene"])$ID))
# keep_chr genes only, before the VST, as in 01_genome_toolkit
cm <- cm[rownames(cm) %in% gid_chr, , drop = FALSE]
# Expressed: >= 5 reads in >= 2 libraries (same prefilter as the DE analysis of 01_genome_toolkit).
cm <- cm[rowSums(cm >= 5) >= 2, , drop = FALSE]
vsd <- vst(DESeqDataSetFromMatrix(cm, data.frame(s = tail_s), ~ 1), blind = TRUE)
expr <- rowMeans(assay(vsd))
# Per-condition means are stored as well. Tail RNA-seq = 4 control + 3 amputated libraries.
ctrl_rna <- c("C1S1","C2S2","C3S3","C4S4"); amp_rna <- c("T2S6","T3S7","T4S8")
ex_dt <- data.table(gene_id = names(expr), expr_mean = as.numeric(expr),
                    expr_ctrl = as.numeric(rowMeans(assay(vsd)[, ctrl_rna, drop = FALSE])),
                    expr_amp  = as.numeric(rowMeans(assay(vsd)[, amp_rna,  drop = FALSE])))

gid_all <- sub(";.*", "", as.character(mcols(gene_gr)$ID))
gene_dt <- data.table(gene_id = gid_all, chr = as.character(seqnames(gene_gr)),
                      start = start(gene_gr), end = end(gene_gr),
                      strand = as.character(strand(gene_gr)))
gene_dt[, tss := ifelse(strand == "-", end, start)]
gene_dt <- merge(gene_dt, ex_dt, by = "gene_id")
gene_dt <- gene_dt[is.finite(expr_mean)]
gene_dt[, decile := cut(expr_mean, quantile(expr_mean, seq(0, 1, 0.1), na.rm = TRUE),
                        labels = 1:10, include.lowest = TRUE)]

# Per-CpG table of condition-pooled coverage and beta, used for overlaps.
cpg_r <- data.table(chr = as.character(seqnames(gr)), pos = start(gr),
                    cv_c = C_ctrl, cv_a = C_amp,
                    bg_c = M_ctrl / pmax(C_ctrl, 1), bg_a = M_amp / pmax(C_amp, 1))
cpg_r[, `:=`(start = pos, end = pos)]

# ---- [4] Per-chromosome methylation, 1 Mb windows ----------------------------
# Quality-control figure figS_per_chromosome_methylation. Not reported in the paper.
# Also writes the per-sample mean methylation table.
cat("[4] per-chromosome methylation (supplementary)\n")
chr_vec <- as.character(seqnames(gr)); win_idx <- (start(gr) %/% 1e6) * 1e6
per <- rbindlist(lapply(seq_len(ncol(M)), function(i)
  data.table(chr = chr_vec, win = win_idx, M = M[, i], Cv = Cv[, i]
  )[, .(beta = sum(M)/pmax(sum(Cv),1), n_cpg = sum(Cv > 0)), by = .(chr, win)
  ][, `:=`(sample = samp[i], condition = cond[i])]))
per <- per[n_cpg >= 50]   # keep windows with >= 50 covered CpGs
per[, chr := factor(chr, levels = keep_chr)]; per[, win_mb := win/1e6 + 0.5]
cond_mean <- per[, .(beta = sum(beta*n_cpg)/pmax(sum(n_cpg),1)), by = .(chr, win_mb, condition)]
pa <- ggplot(per, aes(win_mb, beta*100)) +
  geom_hline(yintercept = gmean_global*100, colour = "#C0392B", linetype = "dashed", linewidth = 0.35) +
  geom_point(aes(colour = condition), size = 0.35, alpha = 0.45) +
  geom_line(data = cond_mean, aes(colour = condition, group = condition), linewidth = 0.45) +
  facet_wrap(~ chr, ncol = 4, scales = "free_x") +
  scale_colour_manual(values = COL_COND, name = NULL) +
  labs(x = "Position (Mb)", y = "Mean CpG methylation β (%)",
       title = "Genome-wide methylation, per chromosome") +
  theme_pub() + theme(strip.background = element_blank(),   # no box around facet labels
                      strip.text = element_text(size = 6, face = "bold"),
                      axis.text = element_text(size = 5), legend.position = "bottom")
save_fig(pa, FIGS, "figS_per_chromosome_methylation", 8.5, 10.5)
fwrite(data.table(sample = samp, condition = cond, beta_cpg_mean = beta_cpg_per),
       file.path(DAT, "per_sample_methylation.tsv"), sep = "\t")

# ---- [4b] Global CpG methylation per sample (drawn in [9e]) ------------------
# fig2a_global_methylation_per_sample is drawn at the end of [9e], after the HiFi bodywall object is loaded,
# because it shows tail control, tail blastema and bodywall samples.
cat("[4b] fig2a deferred to [9e] (needs HiFi bodywall)\n")

# ---- [5] Pooled genome-wide methylation, 1 Mb windows ------------------------
# Builds the pooled 1 Mb window table and the cumulative chromosome axis used by figS_genomewide_1mb.
cat("[5] fig2b genome-wide 1 Mb\n")
cpg <- data.table(chr = chr_vec, pos = start(gr), Mt = M_ctrl + M_amp, Ct = C_ctrl + C_amp)
cpg[, win := (pos %/% 1e6) * 1e6]
agg <- cpg[, .(beta = sum(Mt)/pmax(sum(Ct),1)), by = .(chr, win)]
# The plot shows chr1-31 only: the 47 kb mitochondrial scaffold would be a sliver of one bin on a 1.78 Gb
# axis. It has its own figure (figS_mt_methylation_3groups, [9d]). The data table still lists every
# window, mitochondrial scaffold included.
agg[, chr := factor(chr, levels = keep_chr)]; agg[, end := win + 1e6 - 1]
agg_plot <- agg[chr != "HiC_scaffold_1563"]; agg_plot[, chr := droplevels(chr)]
clen <- agg_plot[, .(maxpos = max(end)), by = chr][order(chr)]
clen[, offset := cumsum(c(0, head(maxpos, -1)))]
agg_plot <- merge(agg_plot, clen[, .(chr, offset)], by = "chr")
agg_plot[, x := (win + end)/2 + offset]; agg_plot[, band := as.integer(chr) %% 2]
chr_mid <- agg_plot[, .(mid = mean(x)), by = chr][order(chr)]
chr_lab <- sub("chr", "", as.character(chr_mid$chr))
# Blank the labels of chr27, 29 and 31 so that the tick labels at the right end do not collide.
chr_lab[chr_lab %in% c("27", "29", "31")] <- ""
pb <- ggplot(agg_plot, aes(x, beta*100, colour = factor(band))) +
  geom_point(size = 0.35, alpha = 0.6) +
  geom_hline(yintercept = gmean_global*100, colour = "#C0392B", linetype = "dashed", linewidth = 0.6) +
  scale_colour_manual(values = c("0" = "#2C3E50", "1" = "#7F8C8D"), guide = "none") +
  scale_x_continuous(breaks = chr_mid$mid, labels = chr_lab) +
  labs(x = "Chromosome", y = "Mean CpG methylation β (%)",
       title = "Pooled genome-wide methylation (1 Mb)") +
  theme_pub() + theme(axis.text.x = element_text(size = 6))
# The pooled plot pb is not written to a file. figS_genomewide_1mb is drawn at the end of [9e], after the
# HiFi bodywall object is loaded, with three tracks: tail control (WGBS), tail blastema (WGBS) and
# bodywall (HiFi).
fwrite(agg[, .(chr, win_start = as.integer(win), beta_pct = beta*100)],   # integer: no scientific notation
       file.path(DAT, "genomewide_methylation_1mb.tsv"), sep = "\t")

# ---- [5b] Region sets (promoter / exon / intron / intergenic) -----------------
# Promoter = 2 kb upstream, ending at the TSS.
exons_gr <- gff[gff$type == "exon"]
seqlengths(gene_gr) <- NA
prom <- trim(suppressWarnings(promoters(gene_gr, 2000, 0)))
# Remove the strand before reduce()/setdiff(): GRanges set operations are strand-aware, so overlapping
# ranges on opposite strands would not merge and their CpGs would be counted twice, without any error.
gu <- gene_gr; strand(gu) <- "*"; eu <- exons_gr; strand(eu) <- "*"; pu <- prom; strand(pu) <- "*"
body <- reduce(gu); exon_r <- reduce(eu)
intron <- GenomicRanges::setdiff(body, exon_r)
genic <- reduce(c(granges(body), granges(pu))); strand(genic) <- "*"; genic <- reduce(genic)
region_gr <- list(Promoter = reduce(granges(pu)), Exon = exon_r, Intron = intron)

# ---- [6] Mean methylation per region -----------------------------------------
# fig2e_region_methylation (bar chart). The region definitions overlap here: a CpG can count in promoter
# and in exon. Per-region mean levels tolerate that; the exclusive partition is in [6b].
cat("[6] fig2e region mean methylation\n")
setkey(cpg_r, chr, start, end)
region_beta <- function(rgr) {
  dt <- data.table(chr = as.character(seqnames(rgr)), start = start(rgr), end = end(rgr))
  setkey(dt, chr, start, end)
  ov <- foverlaps(cpg_r, dt, nomatch = 0L)
  meth <- sum(ov$bg_c*ov$cv_c + ov$bg_a*ov$cv_a)          # total methylated reads in region
  c(beta = meth / pmax(sum(ov$cv_c + ov$cv_a),1), n = nrow(ov), meth = meth)
}
reg_rows <- rbindlist(lapply(names(region_gr), function(nm) {
  v <- region_beta(region_gr[[nm]])
  data.table(region = nm, mean_beta = v["beta"], n = v["n"], meth = v["meth"]) }))
# intergenic = CpGs that overlap neither a gene body nor a promoter
genic_dt <- data.table(chr = as.character(seqnames(genic)), start = start(genic), end = end(genic))
setkey(genic_dt, chr, start, end)
ov_g <- foverlaps(cpg_r, genic_dt, nomatch = NA, which = TRUE)
inter_mask <- is.na(ov_g$yid)
ig <- cpg_r[inter_mask]
reg_rows <- rbind(reg_rows, data.table(region = "Intergenic",
  mean_beta = sum(ig$bg_c*ig$cv_c + ig$bg_a*ig$cv_a)/pmax(sum(ig$cv_c+ig$cv_a),1), n = nrow(ig),
  meth = sum(ig$bg_c*ig$cv_c + ig$bg_a*ig$cv_a)))
reg_rows[, region := factor(region, levels = names(COL_REGION))]
fwrite(reg_rows, file.path(DAT, "region_methylation.tsv"), sep = "\t")
pe <- ggplot(reg_rows, aes(region, mean_beta*100, fill = region)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", mean_beta*100)), vjust = -0.4, size = 3) +
  scale_fill_manual(values = COL_REGION, guide = "none") +
  labs(x = NULL, y = "Mean CpG methylation β (%)", title = "Methylation by genomic region") +
  theme_pub()
save_fig(pe, FIGM, "fig2e_region_methylation", 3.7, 2.63)

# ---- [6b] Share of methylated reads per region -------------------------------
# fig2j_region_methylation_pie. Not reported in the paper.
# [6] gives the mean level per region; this pie gives each region's fraction of the genome's total
# methylated-CpG reads. The partition is exclusive (each read counted once), with priority
# Promoter > Exon > Intron > Intergenic; without a partition the slices would sum to more than 100%.
cat("[6b] fig2j region methylation-signal pie\n")
cpg_gr <- GRanges(cpg_r$chr, IRanges(cpg_r$start, width = 1))
ra <- rep("Intergenic", length(cpg_gr))
ra[overlapsAny(cpg_gr, body)]                <- "Intron"
ra[overlapsAny(cpg_gr, exon_r)]              <- "Exon"
ra[overlapsAny(cpg_gr, reduce(granges(pu)))] <- "Promoter"
reg_pie <- data.table(region = ra, m = cpg_r$bg_c*cpg_r$cv_c + cpg_r$bg_a*cpg_r$cv_a)[
             , .(meth = sum(m)), by = region][, frac := meth / sum(meth)][]
reg_pie[, region := factor(region, levels = names(COL_REGION))]
pj <- ggplot(reg_pie, aes("", frac, fill = region)) +
  geom_col(width = 1, colour = "white") + coord_polar(theta = "y") +
  geom_text(aes(label = sprintf("%.0f%%", 100*frac)),
            position = position_stack(vjust = 0.5), size = 3.0) +
  # Region names go in a legend of coloured dots (drawn by an invisible point layer); the slices show
  # only the percentage.
  geom_point(aes(colour = region), x = 1, y = 0, alpha = 0, inherit.aes = FALSE) +
  scale_fill_manual(values = COL_REGION, guide = "none") +
  scale_colour_manual(values = COL_REGION, name = NULL,
                      guide = guide_legend(override.aes = list(alpha = 1, size = 3.5))) +
  labs(title = "Share of methylation signal by region",
       subtitle = "Fraction of total methylated-CpG reads", x = NULL, y = NULL) +
  theme_pub() + theme(axis.line = element_blank(), axis.text = element_blank(),
                      axis.ticks = element_blank(), panel.grid = element_blank(),
                      legend.position = "right")
save_fig(pj, FIGM, "fig2j_region_methylation_pie", 4.2, 4.0)
fwrite(reg_pie, file.path(DAT, "region_methylation_signal.tsv"), sep = "\t")

# ---- [7] Gene-body methylation per gene, by expression decile ----------------
# Per-gene tables. The box plots (fig2f_genebody_methylation_decile_blastema and its control and pooled
# versions) are drawn at the end of [7b].
cat("[7] fig2f gene-body methylation by decile\n")
gene_full <- gene_dt[, .(gene_id, chr, start, end, strand, decile)]
setkey(gene_full, chr, start, end)
ov2 <- foverlaps(cpg_r, gene_full, nomatch = 0L)
# Keep genes with >= 5 covered CpGs and an expression decile (expressed genes only).
gb <- ov2[, .(beta = (sum(bg_c*cv_c)+sum(bg_a*cv_a))/pmax(sum(cv_c)+sum(cv_a),1), n_cpg = .N),
          by = .(gene_id, decile)][n_cpg >= 5 & !is.na(decile)]
fwrite(gb, file.path(DAT, "genebody_methylation_per_gene.tsv"), sep = "\t")
# Per-condition gene-body beta (control and blastema), with the same per-gene filter as the pooled table.
# The pooled table above is also read by 07_wgcna.
gb_cond <- ov2[, .(beta_control  = sum(bg_c*cv_c)/pmax(sum(cv_c),1), n_cpg_control  = sum(cv_c > 0),
                   beta_blastema = sum(bg_a*cv_a)/pmax(sum(cv_a),1), n_cpg_blastema = sum(cv_a > 0), n_cpg = .N),
               by = .(gene_id, decile)][n_cpg >= 5 & !is.na(decile)]
fwrite(gb_cond, file.path(DAT, "genebody_methylation_per_gene_by_condition.tsv"), sep = "\t")

# ---- [7b] Methylation vs expression statistics and the decile-10 dip ---------
# The statistics that the text reports on gene-body methylation and transcription are computed here.
# Writes genebody_expression_correlation (Spearman rho), genebody_decile_summary,
# decile10_unmethylated_vs_methylated and decile10_genes, and the per-condition versions of the first two.
cat("[7b] methylation vs expression statistics + the decile-10 dip\n")
gbx <- merge(gb, gene_dt[, .(gene_id, expr_mean, length_bp = end - start + 1L)], by = "gene_id")
# STAT TEST: Spearman rank correlation
ct <- cor.test(gbx$beta, gbx$expr_mean, method = "spearman", exact = FALSE)
# The P value underflows to 0 at n ~ 19k genes (t approximation): the smallest positive double is written
# instead of a literal 0.
fwrite(data.table(statistic = c("spearman_rho", "spearman_P", "n_genes"),
                  value = c(unname(ct$estimate), max(ct$p.value, .Machine$double.xmin), nrow(gbx))),
       file.path(DAT, "genebody_expression_correlation.tsv"), sep = "\t")
dec_sum <- gbx[, .(n = .N, median_beta = median(beta), q1_beta = quantile(beta, 0.25),
                   q3_beta = quantile(beta, 0.75), pct_beta_below_0.10 = 100 * mean(beta < 0.10)),
               by = decile][order(as.integer(as.character(decile)))]
fwrite(dec_sum, file.path(DAT, "genebody_decile_summary.tsv"), sep = "\t")
cat(sprintf("  Spearman rho(beta, expression) = %.3f (n = %s)\n", ct$estimate, format(nrow(gbx), big.mark = ",")))
print(dec_sum)
# The same two statistics per condition (control and blastema).
gbcx <- merge(gb_cond, gene_dt[, .(gene_id, expr_mean)], by = "gene_id")
cond_cor <- rbindlist(lapply(c("control", "blastema"), function(cn) {
  b <- gbcx[[paste0("beta_", cn)]]; ok <- is.finite(b)
  # STAT TEST: Spearman rank correlation, per condition
  cc <- cor.test(b[ok], gbcx$expr_mean[ok], method = "spearman", exact = FALSE)
  data.table(condition = cn, spearman_rho = unname(cc$estimate), spearman_P = max(cc$p.value, .Machine$double.xmin), n_genes = sum(ok)) }))
fwrite(cond_cor, file.path(DAT, "genebody_expression_correlation_by_condition.tsv"), sep = "\t")
dec_sum_cond <- rbindlist(lapply(c("control", "blastema"), function(cn) {
  d <- copy(gbcx); d[, b := get(paste0("beta_", cn))]
  d[, .(condition = cn, n = .N, median_beta = median(b), q1_beta = quantile(b, 0.25), q3_beta = quantile(b, 0.75),
        pct_beta_below_0.10 = 100 * mean(b < 0.10)), by = decile] }))[order(condition, as.integer(as.character(decile)))]
fwrite(dec_sum_cond, file.path(DAT, "genebody_decile_summary_by_condition.tsv"), sep = "\t")
cat("  per condition:\n"); print(cond_cor); print(dec_sum_cond)
# Decile-10 dip: the top expression decile is split at beta < 0.10 ("unmethylated"). The two groups are
# compared on gene length, CpG count and CpG density (Mann-Whitney; rank-biserial r = 2U/(n1 n2) - 1,
# positive = unmethylated ranks higher), symbol availability, ribosomal-protein membership (name
# heuristic: ^Rp[ls], excluding Rps6k*) and strict DE (table from 01_genome_toolkit).
d10 <- gbx[decile == "10"]
d10[, state := ifelse(beta < 0.10, "unmethylated", "methylated")]
note_all <- vapply(mcols(gene_gr)$Note, function(x) if (length(x)) as.character(x)[1] else NA_character_, character(1))
sym_all  <- sub("^Similar to ([^:]+):.*$", "\\1", note_all); sym_all[!grepl("^Similar to [^:]+:", note_all)] <- NA
d10[, symbol := setNames(sym_all, gid_all)[gene_id]]
d10[, ribosomal := !is.na(symbol) & grepl("^Rp[ls]", symbol, ignore.case = TRUE) & !grepl("^Rps6k", symbol, ignore.case = TRUE)]
d10[, cpg_per_kb := 1000 * n_cpg / length_bp]
DE_TAIL2 <- file.path(PIPE, "01_genome_toolkit/data/gene_de_tail.tsv")
de2 <- fread(DE_TAIL2)[, .(gene_id, log2FoldChange, padj)]
# The paper's DE definition (143 genes).
de2[, de_strict := !is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 1]
d10 <- merge(d10, de2, by = "gene_id", all.x = TRUE)
fwrite(d10[order(state, -beta), .(gene_id, symbol, state, beta, n_cpg, length_bp, cpg_per_kb, expr_mean,
                                   ribosomal, log2FoldChange, padj, de_strict)],
       file.path(DAT, "decile10_genes.tsv"), sep = "\t")
u <- d10[state == "unmethylated"]; m <- d10[state == "methylated"]
# STAT TEST: Mann-Whitney
mw <- function(x, y) { w <- wilcox.test(x, y); list(P = w$p.value, rb = 2 * as.numeric(w$statistic) / (as.numeric(length(x)) * length(y)) - 1) }
t_len <- mw(u$length_bp, m$length_bp); t_cpg <- mw(u$n_cpg, m$n_cpg); t_den <- mw(u$cpg_per_kb, m$cpg_per_kb)
named_u <- sum(!is.na(u$symbol)); named_m <- sum(!is.na(m$symbol))
# STAT TEST: Fisher, among named genes
f_rib <- fisher.test(matrix(c(sum(u$ribosomal), named_u - sum(u$ribosomal),
                              sum(m$ribosomal), named_m - sum(m$ribosomal)), 2))
# Strict DE among the unmethylated decile-10 genes vs all other genes in the DE table.
de_bg <- de2[!gene_id %in% u$gene_id]
f_de <- fisher.test(matrix(c(sum(u$de_strict, na.rm = TRUE), sum(!u$de_strict, na.rm = TRUE),
                             sum(de_bg$de_strict), sum(!de_bg$de_strict)), 2))   # STAT TEST: Fisher
row7 <- function(statistic, scope, value) data.table(statistic = statistic, scope = scope, value = as.numeric(value))
dip <- rbindlist(list(
  row7("n_genes", c("unmethylated", "methylated"), c(nrow(u), nrow(m))),
  row7("median_length_bp", c("unmethylated", "methylated"), c(median(u$length_bp), median(m$length_bp))),
  row7("median_n_cpg", c("unmethylated", "methylated"), c(median(u$n_cpg), median(m$n_cpg))),
  row7("median_cpg_per_kb", c("unmethylated", "methylated"), c(median(u$cpg_per_kb), median(m$cpg_per_kb))),
  row7("mann_whitney_P_length", "unmethylated vs methylated", t_len$P), row7("rank_biserial_length", "unmethylated vs methylated", t_len$rb),
  row7("mann_whitney_P_n_cpg", "unmethylated vs methylated", t_cpg$P), row7("rank_biserial_n_cpg", "unmethylated vs methylated", t_cpg$rb),
  row7("mann_whitney_P_cpg_per_kb", "unmethylated vs methylated", t_den$P), row7("rank_biserial_cpg_per_kb", "unmethylated vs methylated", t_den$rb),
  row7("n_with_symbol", c("unmethylated", "methylated"), c(named_u, named_m)),
  row7("n_ribosomal_protein_genes", c("unmethylated", "methylated"), c(sum(u$ribosomal), sum(m$ribosomal))),
  row7("fisher_P_ribosomal_among_named", "unmethylated vs methylated", f_rib$p.value),
  row7("n_de_strict", c("unmethylated", "methylated"), c(sum(u$de_strict, na.rm = TRUE), sum(m$de_strict, na.rm = TRUE))),
  row7("n_de_strict_up", "unmethylated", sum(u$de_strict & u$log2FoldChange > 0, na.rm = TRUE)),
  row7("pct_de_strict", c("unmethylated", "all other genes in the DE table"),
       100 * c(mean(u$de_strict, na.rm = TRUE), mean(de_bg$de_strict))),
  row7("fisher_OR_de_strict", "unmethylated vs all other genes", unname(f_de$estimate)),
  row7("fisher_P_de_strict", "unmethylated vs all other genes", f_de$p.value)))
fwrite(dip, file.path(DAT, "decile10_unmethylated_vs_methylated.tsv"), sep = "\t")
cat("  decile-10 dip:\n"); print(dip)

# Box plots of [7]: per-gene gene-body beta by expression decile.
# fig2f_genebody_methylation_decile_blastema uses blastema (A1+A2); the control (C1+C2) and pooled versions
# are written to figures/supplementary. The titles are short so that they fit the 4.6 in wide canvas.
decile_box <- function(dd, ycol, ttl) ggplot(dd, aes(decile, get(ycol)*100, fill = decile)) +
  geom_boxplot(width = 0.7, outlier.size = 0.2, outlier.alpha = 0.3, linewidth = 0.25) +
  scale_fill_manual(values = setNames(DECILE_PAL, 1:10), guide = "none") +
  labs(x = "Tail absolute expression decile (1=low, 10=high)", y = "Gene-body β (%)", title = ttl) + theme_pub()
save_fig(decile_box(gb_cond, "beta_blastema", "Gene-body methylation, blastema"), FIGM, "fig2f_genebody_methylation_decile_blastema", 4.6, 3.0)
save_fig(decile_box(gb_cond, "beta_control",  "Gene-body methylation, tail control (WGBS)"), FIGS, "figS_genebody_methylation_decile_control", 4.6, 3.0)
save_fig(decile_box(gb, "beta", "Gene-body methylation, tail pooled (WGBS)"), FIGS, "figS_genebody_methylation_decile_pooled", 4.6, 3.0)

# ---- [8] Gene-body metagene by decile ----------------------------------------
# figS_genebody_metagene_decile. Not reported in the paper.
cat("[8] gene-body metagene by decile (supplementary)\n")
nb <- 100L                                  # 100 bins along the gene body, for a smooth profile
setkey(gene_full, chr, start, end)
ovc <- foverlaps(cpg_r, gene_full, nomatch = 0L)
ovc[, rel := (pos - start)/pmax(end - start, 1)]
ovc[strand == "-", rel := 1 - rel]
ovc[, bin := pmin(nb, pmax(1L, as.integer(rel*nb) + 1L))]
ovc[, beta := (bg_c*cv_c + bg_a*cv_a)/pmax(cv_c+cv_a,1)]
mgc <- ovc[!is.na(decile), .(mean_beta = mean(beta)), by = .(decile, bin)]
fwrite(mgc, file.path(DAT, "metagene_genebody_decile.tsv"), sep = "\t")
pc <- ggplot(mgc, aes(bin, mean_beta*100, colour = decile, group = decile)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 0.5, alpha = 0.55) +
  scale_colour_manual(values = setNames(DECILE_PAL, 1:10), name = "Expr decile",
                      guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Position along gene body (bin, TSS → TES)",
       y = "Mean CpG methylation β (%)",
       title = "Gene-body metagene by expression decile") + theme_pub() +
  theme(legend.position = "right")
save_fig(pc, FIGS, "figS_genebody_metagene_decile", 6.5, 3.2)

# ---- [9] TSS ± 5 kb metagene by decile, three conditions ---------------------
# Tail control and tail blastema use WGBS pooled betas and tail expression deciles. Bodywall uses PacBio
# HiFi native 5mC and deciles from the control libraries of the irradiation experiment only (dcrep1, 2,
# 3, 6). dcrep4 is left out: it is the expression outlier of the WGCNA analysis. RNA-seq libraries from
# different experiments are never pooled.
cat("[9] fig2d TSS metagene (Tail control / Tail blastema / Bodywall)\n")

## 9a. HiFi bodywall CpG methylome. The methbat bed files are already strand-combined (one row per CpG
##     dyad, strand ".", type "Total"), so they must not be collapsed again. Keep chr1-31 + mitochondrial
##     scaffold and CpGs with coverage >= 5 in both samples (WGBS: coverage >= 5 in all samples).
HIFI <- "/mnt/data/alfredvar/rlopezt/meth_paper/main/methylation_pipeline/00_data_pacbio_hifi"  # cluster path: edit to run elsewhere
# The cache keeps coverage and modified counts per slug (needed by the three-group figures of [9d] and
# [9e]). It is reused whenever the file exists: delete the .rds to force a rebuild.
hifi_rds <- file.path(OBJ, "hifi_bodywall_cpg_persample_chrmt.rds")
if (file.exists(hifi_rds)) {
  hifi <- readRDS(hifi_rds)
} else {
  read_hifi <- function(f) {              # bedMethyl-style: column 2 is the 0-based start
    d <- fread(cmd = sprintf("zcat '%s' | grep -v '^#'", f), header = FALSE,
               select = c(1, 2, 8, 9, 10),
               col.names = c("chr", "start0", "type", "cov", "mod"))
    d <- d[chr %in% keep_chr & type == "Total"]
    d[, .(chr, pos = start0 + 1L, cov, mod)]
  }
  h1 <- read_hifi(file.path(HIFI, "sample1.5mC.bed.gz"))
  h2 <- read_hifi(file.path(HIFI, "sample2.5mC.bed.gz"))
  hifi <- merge(h1, h2, by = c("chr", "pos"), suffixes = c("_1", "_2"))
  hifi <- hifi[cov_1 >= 5 & cov_2 >= 5]          # coverage >= 5 in both slugs
  saveRDS(hifi, hifi_rds)
}
# Pooled betas are computed at load; the per-sample columns stay available.
hifi[, `:=`(bg_bw = (mod_1 + mod_2) / (cov_1 + cov_2), cv_bw = cov_1 + cov_2)]
hifi[, `:=`(start = pos, end = pos)]
cat(sprintf("  HiFi bodywall CpGs (cov>=5 in both samples): %s\n",
            format(nrow(hifi), big.mark = ",")))

## 9b. Bodywall expression deciles (HTSeq -> DESeq2 VST, same recipe as for the tail).
bws <- c("dcrep1", "dcrep2", "dcrep3", "dcrep6")
bwl <- lapply(bws, function(s) {
  x <- fread(file.path(HTSEQ, paste0(s, "_htseq_gene_counts.txt")),
             header = FALSE, col.names = c("gene_id", "count"))
  x[!startsWith(gene_id, "__")]
})
# same row-order check as for the tail matrix
stopifnot(sapply(bwl, function(x) identical(x$gene_id, bwl[[1]]$gene_id)))
bwm <- sapply(bwl, function(x) x$count)
rownames(bwm) <- bwl[[1]]$gene_id; colnames(bwm) <- bws
bwm <- bwm[rownames(bwm) %in% gid_chr, , drop = FALSE]   # keep_chr genes only, before the VST
bwm <- bwm[rowSums(bwm >= 5) >= 2, , drop = FALSE]        # expressed: >= 5 reads in >= 2 libraries
bw_vsd <- vst(DESeqDataSetFromMatrix(bwm, data.frame(s = bws), ~ 1), blind = TRUE)
bw_ex <- data.table(gene_id = rownames(bw_vsd), expr_bw = rowMeans(assay(bw_vsd)))
gene_bw <- merge(gene_dt[, .(gene_id, chr, tss, strand)], bw_ex, by = "gene_id")
gene_bw <- gene_bw[is.finite(expr_bw)]
gene_bw[, decile := cut(expr_bw, quantile(expr_bw, seq(0, 1, 0.1), na.rm = TRUE),
                        labels = 1:10, include.lowest = TRUE)]

## 9c. Bin all three methylomes on the same TSS ± 5 kb grid.
flank <- 5000L; nbt <- 100L; bw <- (2*flank)/nbt
tss_bins <- function(cpgs, genes) {       # cpgs: chr/start/end + signal columns
  gwx <- copy(genes); gwx[, `:=`(ws = tss - flank, we = tss + flank)]
  setkey(gwx, chr, ws, we)
  ov <- foverlaps(cpgs, gwx, by.x = c("chr","start","end"),
                  by.y = c("chr","ws","we"), nomatch = 0L)
  ov[, rel := ifelse(strand == "-", tss - pos, pos - tss)]
  ov[, bin := pmin(nbt, pmax(1L, as.integer((rel + flank) %/% bw) + 1L))]
  ov[, bc := -flank + (bin - 0.5)*bw]
  ov[!is.na(decile)]
}
gw  <- gene_dt[, .(gene_id, chr, tss, strand, decile)]
ovt <- tss_bins(cpg_r, gw)
mgt <- ovt[, .(`Tail control`  = sum(bg_c*cv_c)/pmax(sum(cv_c),1),
               `Tail blastema` = sum(bg_a*cv_a)/pmax(sum(cv_a),1)), by = .(decile, bc)]
ovb <- tss_bins(hifi, gene_bw[, .(gene_id, chr, tss, strand, decile)])
mgb <- ovb[, .(condition = "Bodywall",
               beta = sum(bg_bw*cv_bw)/pmax(sum(cv_bw),1)), by = .(decile, bc)]
# melt() is called as data.table::melt(): a bare melt() can resolve to reshape2::melt() when reshape2 is
# attached, and that stops the run. Nothing attaches reshape2 here; the namespace is kept as a safeguard.
mgl <- rbind(data.table::melt(mgt, id.vars = c("decile","bc"), variable.name = "condition",
                  value.name = "beta"),
             mgb[, .(decile, bc, condition, beta)])
mgl[, condition := factor(condition,
                          levels = c("Tail control", "Tail blastema", "Bodywall"))]
fwrite(mgl, file.path(DAT, "metagene_tss5kb_decile.tsv"), sep = "\t")
pd <- ggplot(mgl, aes(bc/1000, beta*100, colour = decile, group = decile)) +
  geom_vline(xintercept = 0, colour = "#C0392B", linetype = "dashed", linewidth = 0.45) +
  geom_line(linewidth = 0.6) + facet_wrap(~ condition, ncol = 3) +
  scale_colour_manual(values = setNames(DECILE_PAL, 1:10), name = "Expr decile",
                      guide = guide_legend(reverse = TRUE)) +
  labs(x = "Distance from TSS (kb)", y = "Mean β (%)",
       title = "TSS ± 5 kb metagene by expression decile") + theme_pub() +
  theme(legend.position = "right", strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        # Small legend keys and text: otherwise the legend title is clipped at the top and the decile-1 key
        # is missing.
        legend.key.size = unit(8, "pt"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 8))
# The canvas is tall enough for all 10 legend keys and the legend title.
save_fig(pd, FIGM, "fig2d_tss5kb_metagene_decile", 7.0, 2.6)
# fig2d_tss5kb_metagene_decile_blastema: blastema only. Control and bodywall are shown in the
# three-condition figure above.
pd_bl <- ggplot(mgl[condition == "Tail blastema"], aes(bc/1000, beta*100, colour = decile, group = decile)) +
  geom_vline(xintercept = 0, colour = "#C0392B", linetype = "dashed", linewidth = 0.45) +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = setNames(DECILE_PAL, 1:10), name = "Expr decile", guide = guide_legend(reverse = TRUE)) +
  labs(x = "Distance from TSS (kb)", y = "Mean β (%)", title = "TSS ± 5 kb metagene, blastema") + theme_pub() +
  theme(legend.position = "right", legend.key.size = unit(8, "pt"), legend.text = element_text(size = 7), legend.title = element_text(size = 8))
save_fig(pd_bl, FIGM, "fig2d_tss5kb_metagene_decile_blastema", 4.6, 2.8)

# figS_tss5kb_delta_metagene: the difference blastema − control on the same TSS grid. The two absolute
# tail panels look identical, so the difference is plotted directly to make the absence of a global
# change explicit.
mgd <- mgt[, .(decile, bc, dbeta = `Tail blastema` - `Tail control`)]
fwrite(mgd, file.path(DAT, "metagene_tss5kb_delta.tsv"), sep = "\t")
p_dlt <- ggplot(mgd, aes(bc/1000, dbeta*100, colour = decile, group = decile)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.35) +
  geom_vline(xintercept = 0, colour = "#C0392B", linetype = "dashed", linewidth = 0.45) +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = setNames(DECILE_PAL, 1:10), name = "Expr decile",
                      guide = guide_legend(reverse = TRUE)) +
  labs(x = "Distance from TSS (kb)", y = "Δβ, blastema − control (%)",
       title = "TSS ± 5 kb methylation change by expression decile") +
  theme_pub() +
  theme(legend.position = "right",
        # Smaller plot title aligned to the plot edge, small legend keys and text: otherwise the legend title
        # is clipped at the top and the plot title reaches the right edge.
        plot.title = element_text(size = 9, face = "bold"),
        plot.title.position = "plot",
        legend.key.size = unit(8, "pt"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 8))
save_fig(p_dlt, FIGS, "figS_tss5kb_delta_metagene", 5.2, 2.8)  # canvas fits the title and the 10-key legend

# ---- [9d] Mitochondrial methylation, three groups ----------------------------
# figS_mt_methylation_3groups. [9d] (mitochondrial) and [9e] (global) show mean methylation for tail
# control (WGBS C1, C2), tail blastema (WGBS A1, A2) and bodywall (HiFi BW1, BW2). Both use the same
# estimator: the unweighted mean of per-CpG beta over each platform's set of CpGs with coverage >= 5 in
# all of its samples. The palette and group labels defined here are also used in [9e].
COL_GRP <- c(`Tail control` = "#2166AC", `Tail blastema` = "#B2182B",
             Bodywall = "#009E73")
grp_of <- ifelse(cond == "Control", "Tail control", "Tail blastema")

cat("[9d] figS mitochondrial methylation, 3 groups\n")
MT <- "HiC_scaffold_1563"
mt_idx <- which(chr_vec == MT)
mt_wgbs <- rbindlist(lapply(seq_along(samp), function(i)
  data.table(grp = grp_of[i], sample = samp[i],
             beta = M[mt_idx, i] / Cv[mt_idx, i])))
mt_hifi <- rbind(
  hifi[chr == MT, .(grp = "Bodywall", sample = "BW1", beta = mod_1 / cov_1)],
  hifi[chr == MT, .(grp = "Bodywall", sample = "BW2", beta = mod_2 / cov_2)])
mt3 <- rbind(mt_wgbs, mt_hifi)

mt3[, grp := factor(grp, levels = names(COL_GRP))]
mt3[, .(n_cpg = .N, mean_beta_pct = 100 * mean(beta)), by = .(grp, sample)] |>
  fwrite(file.path(DAT, "mt_methylation_3groups.tsv"), sep = "\t")
p_mt <- ggplot(mt3, aes(sample, beta * 100, colour = grp)) +
  # seeded jitter: identical points in the pdf, png and svg
  geom_jitter(position = position_jitter(width = 0.18, seed = 20260426), size = 0.8, alpha = 0.55) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.4,
               colour = "black") +
  facet_grid(~ grp, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = COL_GRP, guide = "none") +
  labs(x = NULL, y = "Mitochondrial CpG methylation β (%)",
       title = "Mitochondrial methylation across the three groups",
       # n is computed from the data; the subtitle is wrapped to two lines so that it fits the canvas
       subtitle = paste(sprintf("Mitochondrial scaffold; points = CpG sites (WGBS n=%d, cov>=5 in all 4;", length(mt_idx)),
                        paste("HiFi cov≥5 both slugs);",
                              "black bar = unweighted mean"), sep = "\n")) +
  theme_pub() + theme(strip.background = element_blank(),
                      strip.text = element_text(face = "bold"))
save_fig(p_mt, FIGS, "figS_mt_methylation_3groups", 6.5, 3.2)

# ---- [9e] Global methylation, three groups -----------------------------------
# figS_global_methylation_3groups, then fig2a_global_methylation_per_sample and figS_genomewide_1mb, which
# both need the HiFi bodywall object.
cat("[9e] figS global mean methylation, 3 groups\n")
g3 <- rbind(
  data.table(grp = grp_of, sample = samp, beta = beta_cpg_per),
  data.table(grp = "Bodywall", sample = c("BW1", "BW2"),
             beta = c(hifi[, mean(mod_1 / cov_1)], hifi[, mean(mod_2 / cov_2)])))
g3[, grp := factor(grp, levels = names(COL_GRP))]
fwrite(g3[, .(grp, sample, beta_pct = 100 * beta)],
       file.path(DAT, "global_methylation_3groups.tsv"), sep = "\t")
# Sample labels: the first sample of a group is labelled left of its point and the second right, so that
# the labels do not overprint.
g3[, lab_hjust := rep(c(1.35, -0.35), length.out = .N), by = grp]
p_g3 <- ggplot(g3, aes(grp, beta * 100, fill = grp)) +
  stat_summary(fun = mean, geom = "col", width = 0.65, alpha = 0.9) +
  geom_point(shape = 21, fill = "white", size = 2.2,
             position = position_jitter(width = 0.06, seed = 1)) +
  geom_text(aes(label = sample, hjust = lab_hjust), size = 2.4,
            position = position_jitter(width = 0.06, seed = 1)) +
  scale_fill_manual(values = COL_GRP, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Mean CpG methylation β (%)",
       title = "Global methylation across the three groups",
       # subtitle wrapped to two lines so that it fits the canvas
       subtitle = paste("Unweighted mean of per CpG β; WGBS cov≥5 in all 4,",
                        "HiFi cov≥5 in both; points = samples", sep = "\n")) +
  theme_pub()
save_fig(p_g3, FIGS, "figS_global_methylation_3groups", 4.6, 3.2)

# fig2a_global_methylation_per_sample: the same six per-sample means as g3, one bar per sample, coloured
# by group with the same palette.
g3[, sample := factor(sample, levels = c("C1", "C2", "A1", "A2", "BW1", "BW2"))]
pa0 <- ggplot(g3, aes(sample, beta * 100, fill = grp)) +
  geom_col(width = 0.58, alpha = 0.92) +
  geom_text(aes(label = sprintf("%.1f", beta * 100)), vjust = -0.55, size = 3,
            fontface = "bold", colour = "grey15") +
  scale_fill_manual(values = COL_GRP, name = NULL) +
  scale_y_continuous(limits = c(0, NA), breaks = seq(0, 20, 5),
                     expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Mean CpG methylation \u03b2 (%)",
       title = "Global CpG methylation per sample") +
  theme_pub() +
  theme(legend.position = "top",
        legend.key.size = unit(9, "pt"),
        plot.title = element_text(size = 9.5, face = "bold"),
        plot.margin = margin(5.5, 9, 5.5, 5.5),
        axis.line.x = element_line(linewidth = 0.3, colour = "grey30"),
        axis.line.y = element_blank(),
        axis.ticks.y = element_blank())
save_fig(pa0, FIGM, "fig2a_global_methylation_per_sample", 3.6, 2.4)

# figS_genomewide_1mb: genome-wide methylation in 1 Mb windows as three stacked tracks on one x axis: tail
# control (C1+C2, WGBS), tail blastema (A1+A2, WGBS) and bodywall (BW1+BW2, PacBio HiFi). There is no
# pooled tail track.
# The x axis uses the chr1-31 cumulative coordinates from [5] (WGBS window offsets, also applied to HiFi).
# The mitochondrial scaffold is excluded; it is shown in figS_mt_methylation_3groups ([9d]).
# Every track uses the same window definition and pooled estimator (sum M / sum Cov per window). The
# dashed line is that track's genome-wide mean of per-CpG beta (control and blastema: mean of the
# condition-pooled per-CpG beta; bodywall: mean of bg_bw, the HiFi per-CpG beta).
cpg_cond <- data.table(chr = chr_vec, pos = start(gr), M_c = M_ctrl, C_c = C_ctrl, M_a = M_amp, C_a = C_amp)
cpg_cond[, win := (pos %/% 1e6) * 1e6]
agg_cond <- cpg_cond[, .(beta_ctrl = sum(M_c) / pmax(sum(C_c), 1), beta_amp = sum(M_a) / pmax(sum(C_a), 1)), by = .(chr, win)]
agg_cond[, chr := factor(chr, levels = keep_chr)]
gmean_ctrl <- mean(M_ctrl / pmax(C_ctrl, 1L)); gmean_amp <- mean(M_amp / pmax(C_amp, 1L))
agg3 <- merge(agg_plot[, .(chr, win, x, band)], agg_cond[, .(chr, win, beta_ctrl, beta_amp)], by = c("chr", "win"))
# Bodywall HiFi, same windows.
cpg_bw <- hifi[chr %in% keep_chr, .(chr, pos, Mt = mod_1 + mod_2, Ct = cov_1 + cov_2)]
cpg_bw[, win := (pos %/% 1e6) * 1e6]
agg_bw <- cpg_bw[, .(beta = sum(Mt) / pmax(sum(Ct), 1), n_cpg = .N), by = .(chr, win)]
agg_bw[, chr := factor(chr, levels = keep_chr)]; agg_bw[, end := win + 1e6 - 1]
fwrite(agg_bw[, .(chr, win_start = as.integer(win), n_cpg, beta_pct = beta * 100)],
       file.path(DAT, "genomewide_methylation_1mb_bodywall.tsv"), sep = "\t")
agg_bw_plot <- agg_bw[chr != "HiC_scaffold_1563"]; agg_bw_plot[, chr := droplevels(chr)]
agg_bw_plot <- merge(agg_bw_plot, clen[, .(chr, offset)], by = "chr")       # clen: WGBS offsets from [5]
agg_bw_plot[, x := (win + end) / 2 + offset]; agg_bw_plot[, band := as.integer(chr) %% 2]
gmean_bw <- hifi[, mean(bg_bw)]
TRK <- c("Tail control (WGBS, C1+C2)", "Tail blastema 2 days post amputation (WGBS, A1+A2)", "Bodywall (PacBio HiFi, BW1+BW2)")
three <- rbind(agg3[, .(chr, x, band, beta = beta_ctrl, track = TRK[1], gmean = gmean_ctrl)],
               agg3[, .(chr, x, band, beta = beta_amp,  track = TRK[2], gmean = gmean_amp)],
               agg_bw_plot[, .(chr, x, band, beta, track = TRK[3], gmean = gmean_bw)])
three[, track := factor(track, levels = TRK)]
pb3 <- ggplot(three, aes(x, beta * 100, colour = factor(band))) +
  geom_point(size = 0.35, alpha = 0.6) +
  geom_hline(aes(yintercept = gmean * 100), colour = "#C0392B", linetype = "dashed", linewidth = 0.6) +
  facet_wrap(~ track, ncol = 1) +
  scale_colour_manual(values = c("0" = "#2C3E50", "1" = "#7F8C8D"), guide = "none") +
  scale_x_continuous(breaks = chr_mid$mid, labels = chr_lab, expand = expansion(mult = 0.005)) +
  labs(x = "Chromosome", y = "Mean CpG methylation \u03b2 (%)",
       title = "Genome-wide methylation") +
  theme_pub() + theme(axis.text.x = element_text(size = 6), strip.background = element_blank(),
                      strip.text = element_text(face = "bold", hjust = 0, size = 7.5), panel.spacing.y = unit(4, "pt"))
save_fig(pb3, FIGS, "figS_genomewide_1mb", 6.8, 4.8)
# Overwrites genomewide_methylation_1mb.tsv written in [5]: adds the per-condition columns and keeps the
# pooled value as beta_pct_pooled.
fwrite(merge(agg[, .(chr, win, beta_pct_pooled = beta * 100)], agg_cond[, .(chr, win, beta_pct_control = beta_ctrl * 100, beta_pct_blastema = beta_amp * 100)],
             by = c("chr", "win"))[order(chr, win), .(chr, win_start = as.integer(win), beta_pct_pooled, beta_pct_control, beta_pct_blastema)],
       file.path(DAT, "genomewide_methylation_1mb.tsv"), sep = "\t")
w3 <- merge(agg3[, .(chr, win, beta_ctrl, beta_amp)], agg_bw_plot[, .(chr, win, beta_bw = beta)], by = c("chr", "win"))
cat(sprintf("  fig2b: %d WGBS windows, %d HiFi windows (chr1-31); genome-wide means control %.2f%%, blastema %.2f%%, bodywall %.2f%%; max |blastema - control| per window %.2f pp; r(1 Mb) control vs bodywall %.3f\n",
            nrow(agg3), nrow(agg_bw_plot), 100 * gmean_ctrl, 100 * gmean_amp, 100 * gmean_bw,
            100 * max(abs(agg3$beta_amp - agg3$beta_ctrl)), cor(w3$beta_ctrl, w3$beta_bw)))

# ---- [9f] HiFi vs WGBS agreement statistics ----------------------------------
# The cross-platform agreement that the paper reports is computed here, from the objects built in this
# script: pooled WGBS beta vs pooled HiFi bodywall beta on the CpGs present in both sets, per CpG and per
# 1 Mb window (windows with >= 50 shared CpGs). median_offset_1mb = HiFi minus WGBS.
cat("[9f] HiFi vs WGBS agreement\n")
wgbs_cpg <- data.table(chr = chr_vec, pos = start(gr),
                       bg = (M_ctrl + M_amp) / pmax(C_ctrl + C_amp, 1))
jn <- merge(wgbs_cpg, hifi[, .(chr, pos, bg_bw)], by = c("chr", "pos"))
jn[, win := (pos %/% 1e6) * 1e6]
w1 <- jn[, .(n_cpg = .N, beta_wgbs = mean(bg), beta_hifi = mean(bg_bw)),
         by = .(chr, win)][n_cpg >= 50]
agree <- data.table(
  n_shared_cpg     = nrow(jn),
  pearson_r_cpg    = cor(jn$bg, jn$bg_bw),
  spearman_rho_cpg = cor(jn$bg, jn$bg_bw, method = "spearman"),
  pearson_r_1mb    = cor(w1$beta_wgbs, w1$beta_hifi),
  n_windows_1mb    = nrow(w1),
  median_offset_1mb = median(w1$beta_hifi - w1$beta_wgbs))
fwrite(agree, file.path(DAT, "hifi_wgbs_agreement.tsv"), sep = "\t")
cat(sprintf("  shared CpGs %s | r(CpG) %.3f | r(1Mb) %.3f | median offset %+.3f\n",
            format(agree$n_shared_cpg, big.mark = ","), agree$pearson_r_cpg,
            agree$pearson_r_1mb, agree$median_offset_1mb))
rm(wgbs_cpg, jn, w1); invisible(gc(FALSE))

# ---- [8b] Discrete-region metagene, WGBS tail --------------------------------
# The gene neighbourhood is split into 9 discrete segments (distal upstream -> promoter -> first exon ->
# first intron -> internal intron -> internal exon -> last intron -> last exon -> downstream), 10 bins
# each, all derived from the longest mRNA per gene. Shows the classic pattern (low promoter and first
# exon, high introns) by decile.
# Writes figS_region_decile_metagene_wgbs_tail (pooled tail), fig2g_region_decile_metagene_blastema and
# figS_region_decile_metagene_wgbs_control.
cat("[8b] figS discrete-region metagene by decile, WGBS tail\n")

# Longest mRNA per gene.
mrna <- as.data.table(gff[gff$type == "mRNA"])
mrna[, mrna_id := sub(";.*", "", as.character(ID))]
mrna[, g_id := vapply(Parent, function(x) if (length(x)) x[1] else NA_character_, character(1))]
mrna[, mlen := end - start + 1]; setorder(mrna, g_id, -mlen)
mk_keep <- mrna[!duplicated(g_id), .(mrna_id, g_id, chr = as.character(seqnames),
                                     mstart = start, mend = end, mstrand = as.character(strand))]

# Exons of those mRNAs, ordered TSS -> TES and classified as first, internal or last.
ex <- as.data.table(gff[gff$type == "exon"])
ex[, parent := vapply(Parent, function(x) if (length(x)) x[1] else NA_character_, character(1))]
ex <- ex[parent %in% mk_keep$mrna_id, .(parent, chr = as.character(seqnames), start, end)]
ex <- merge(ex, mk_keep[, .(mrna_id, g_id, mstrand)], by.x = "parent", by.y = "mrna_id")
setorder(ex, g_id, start)
ex[, idx := seq_len(.N), by = g_id]; ex[, n := .N, by = g_id]
ex[mstrand == "-", idx := n - idx + 1L]
ex <- ex[n >= 3]                                          # need a first, an internal and a last exon
ex[, cls := fifelse(idx == 1L, "first_exon", fifelse(idx == n, "last_exon", "internal_exon"))]

# Introns = gaps between consecutive exons of the same gene.
intr <- ex[, { o <- order(start); s <- start[o]; e <- end[o]
               if (length(s) >= 2L) list(istart = e[-length(e)] + 1L, iend = s[-1] - 1L,
                                         chr = chr[1], mstrand = mstrand[1]) else NULL },
           by = g_id][iend >= istart]
setorder(intr, g_id, istart)
intr[, idx := seq_len(.N), by = g_id]; intr[, n := .N, by = g_id]
intr[mstrand == "-", idx := n - idx + 1L]
intr[, cls := fifelse(idx == 1L, "first_intron", fifelse(idx == n, "last_intron", "internal_intron"))]

# Promoter (2 kb), distal upstream (5 kb) and downstream (5 kb), strand-aware.
mu <- mk_keep[g_id %in% unique(ex$g_id)]
mu[, tss := fifelse(mstrand == "-", mend, mstart)]; mu[, tes := fifelse(mstrand == "-", mstart, mend)]
mu[, `:=`(prom_s = fifelse(mstrand=="-", tss+1L, tss-2000L), prom_e = fifelse(mstrand=="-", tss+2000L, tss-1L),
          dist_s = fifelse(mstrand=="-", tss+2001L, tss-7000L), dist_e = fifelse(mstrand=="-", tss+7000L, tss-2001L),
          down_s = fifelse(mstrand=="-", tes-5000L, tes+1L), down_e = fifelse(mstrand=="-", tes-1L, tes+5000L))]
mk <- function(rg, s, e) mu[, .(region = rg, chr, start = pmax(pmin(get(s), get(e)), 1L),
                                end = pmax(get(s), get(e)), strand = mstrand, gene_id = g_id)]

regs <- rbindlist(list(
  mk("distal_upstream","dist_s","dist_e"), mk("promoter","prom_s","prom_e"),
  ex[cls=="first_exon",      .(region="first_exon",      chr, start, end, strand=mstrand, gene_id=g_id)],
  intr[cls=="first_intron",  .(region="first_intron",    chr, start=istart, end=iend, strand=mstrand, gene_id=g_id)],
  intr[cls=="internal_intron", .(region="internal_intron", chr, start=istart, end=iend, strand=mstrand, gene_id=g_id)],
  ex[cls=="internal_exon",   .(region="internal_exon",   chr, start, end, strand=mstrand, gene_id=g_id)],
  intr[cls=="last_intron",   .(region="last_intron",     chr, start=istart, end=iend, strand=mstrand, gene_id=g_id)],
  ex[cls=="last_exon",       .(region="last_exon",       chr, start, end, strand=mstrand, gene_id=g_id)],
  mk("downstream","down_s","down_e")))[end >= start]

gene_dec <- unique(gene_full[, .(gene_id, decile)])[!is.na(decile)]
regs <- regs[gene_id %in% gene_dec$gene_id]

# Overlap the pooled CpGs with each segment and assign them to 10 bins along it (TSS -> TES direction).
setkey(regs, chr, start, end)
ovr <- foverlaps(cpg_r, regs, by.x = c("chr","start","end"), nomatch = 0L)
nbg <- 10L
ovr[, rel := (pos - start)/pmax(end - start, 1)]; ovr[strand == "-", rel := 1 - rel]
ovr[, bin := pmin(nbg, pmax(1L, as.integer(rel*nbg) + 1L))]
ovr[, beta := (bg_c*cv_c + bg_a*cv_a)/pmax(cv_c+cv_a, 1)]; ovr[, cvt := cv_c + cv_a]
ovr <- merge(ovr, gene_dec, by = "gene_id")
gbin <- ovr[cvt > 0, .(beta = sum(beta*cvt)/sum(cvt)), by = .(gene_id, decile, region, bin)]
aggg <- gbin[, .(beta = mean(beta)), by = .(decile, region, bin)]
fwrite(aggg, file.path(DAT, "metagene_region_decile.tsv"), sep = "\t")

# Lay the 9 segments side by side on one x axis (segment widths set for visual weight).
rlev <- c("distal_upstream","promoter","first_exon","first_intron","internal_intron",
          "internal_exon","last_intron","last_exon","downstream")
rlab <- c("Distal\nupstream","Promoter\n(2 kb)","First\nexon","First\nintron",
          "Internal\nintron","Internal\nexon","Last\nintron","Last\nexon","Down-\nstream")
rw <- setNames(c(1.3,0.7,0.4,0.9,1.0,0.4,0.9,0.4,1.3), rlev)
rstart <- setNames(head(c(0, cumsum(rw)), -1), rlev); rend <- setNames(cumsum(rw), rlev)
rmid <- (rstart + rend)/2
aggg[, region := factor(region, levels = rlev)]; aggg[, decile := factor(decile, levels = 1:10)]
aggg[, x := rstart[as.character(region)] + (bin - 0.5)/nbg * rw[as.character(region)]]

pg <- ggplot(aggg, aes(x, beta*100, colour = decile, group = interaction(decile, region))) +
  geom_vline(xintercept = rend[-length(rend)], colour = "grey60", linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = rend["promoter"], colour = "#C0392B", linetype = "dashed", linewidth = 0.4) +
  geom_point(size = 0.7, alpha = 0.5) +
  geom_smooth(method = "loess", span = 0.35, se = FALSE, linewidth = 0.7) +
  scale_colour_manual(values = setNames(DECILE_PAL, 1:10), name = "Expr decile",
                      guide = guide_legend(reverse = TRUE)) +
  scale_x_continuous(breaks = rmid, labels = rlab, expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Mean CpG methylation β (%)",
       title = "Methylation across discrete gene regions, Tail (WGBS)",
       subtitle = sprintf("n = %s protein-coding genes (mRNA models with >= 3 exons); tail expression deciles", comma(uniqueN(gbin$gene_id)))) +
  # Larger base and axis text and a narrower canvas, so that the figure stays readable at column width.
  theme_pub(base_size = 11) + theme(panel.grid = element_blank(),
                      axis.text.x = element_text(size = 9), legend.position = "right")
# figS_region_decile_metagene_wgbs_tail: pooled tail WGBS, both conditions together.
save_fig(pg, FIGS, "figS_region_decile_metagene_wgbs_tail", 9.5, 4.0)
# Per-condition versions of the same nine-segment metagene: blastema (A1+A2) is
# fig2g_region_decile_metagene_blastema and control (C1+C2) is figS_region_decile_metagene_wgbs_control.
# Segments, binning, widths and plot layers are identical.
region_plot <- function(dd, ngenes, ttl, show_sub = TRUE) ggplot(dd, aes(x, beta*100, colour = decile, group = interaction(decile, region))) +
  geom_vline(xintercept = rend[-length(rend)], colour = "grey60", linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = rend["promoter"], colour = "#C0392B", linetype = "dashed", linewidth = 0.4) +
  geom_point(size = 0.7, alpha = 0.5) +
  geom_smooth(method = "loess", span = 0.35, se = FALSE, linewidth = 0.7) +
  scale_colour_manual(values = setNames(DECILE_PAL, 1:10), name = "Expr decile", guide = guide_legend(reverse = TRUE)) +
  scale_x_continuous(breaks = rmid, labels = rlab, expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Mean CpG methylation β (%)", title = ttl,
       subtitle = if (show_sub) sprintf("n = %s protein-coding genes (mRNA models with >= 3 exons); tail expression deciles", comma(ngenes)) else NULL) +
  theme_pub(base_size = 11) + theme(panel.grid = element_blank(), axis.text.x = element_text(size = 9), legend.position = "right")
for (cn in c("blastema", "control")) {
  bgc <- if (cn == "blastema") "bg_a" else "bg_c"; cvc <- if (cn == "blastema") "cv_a" else "cv_c"
  gbin_c <- ovr[get(cvc) > 0, .(beta = sum(get(bgc)*get(cvc))/sum(get(cvc))), by = .(gene_id, decile, region, bin)]
  agg_c <- gbin_c[, .(beta = mean(beta)), by = .(decile, region, bin)]
  fwrite(agg_c, file.path(DAT, sprintf("metagene_region_decile_%s.tsv", cn)), sep = "\t")
  agg_c[, region := factor(region, levels = rlev)]; agg_c[, decile := factor(decile, levels = 1:10)]
  agg_c[, x := rstart[as.character(region)] + (bin - 0.5)/nbg * rw[as.character(region)]]
  p_c <- region_plot(agg_c, uniqueN(gbin_c$gene_id), if (cn == "blastema") "Methylation across discrete gene regions, blastema" else "Methylation across discrete gene regions, tail control (WGBS)", show_sub = cn != "blastema")
  if (cn == "blastema") save_fig(p_c, FIGM, "fig2g_region_decile_metagene_blastema", 7.0, 2.7) else save_fig(p_c, FIGS, "figS_region_decile_metagene_wgbs_control", 9.5, 4.0)
}

# ---- [8c] Discrete-region metagene, HiFi bodywall ----------------------------
# figS_region_decile_metagene_bodywall. Same 9 segments, widths and binning as in [8b]. Methylation is the
# pooled HiFi bodywall 5mC; deciles are the bodywall expression deciles of [9] (irradiation-experiment
# controls dcrep1, 2, 3, 6; dcrep4 is the excluded expression outlier).
cat("[8c] fig2g discrete-region metagene by decile, HiFi bodywall (supplementary since 2026-09-30)\n")
gene_dec_bw <- unique(gene_bw[!is.na(decile), .(gene_id, decile)])
regs_bw <- regs[gene_id %in% gene_dec_bw$gene_id]
setkey(regs_bw, chr, start, end)
ovr_bw <- foverlaps(hifi, regs_bw, by.x = c("chr", "start", "end"), nomatch = 0L)
ovr_bw[, rel := (pos - start) / pmax(end - start, 1)]
ovr_bw[strand == "-", rel := 1 - rel]
ovr_bw[, bin := pmin(nbg, pmax(1L, as.integer(rel * nbg) + 1L))]
ovr_bw <- merge(ovr_bw, gene_dec_bw, by = "gene_id")
gbin_bw <- ovr_bw[cv_bw > 0, .(beta = sum(bg_bw * cv_bw) / sum(cv_bw)),
                  by = .(gene_id, decile, region, bin)]
agg_bw <- gbin_bw[, .(beta = mean(beta)), by = .(decile, region, bin)]
fwrite(agg_bw, file.path(DAT, "metagene_region_decile_bodywall.tsv"), sep = "\t")
agg_bw[, region := factor(region, levels = rlev)]
agg_bw[, decile := factor(decile, levels = 1:10)]
agg_bw[, x := rstart[as.character(region)] + (bin - 0.5) / nbg * rw[as.character(region)]]
pg_bw <- ggplot(agg_bw, aes(x, beta * 100, colour = decile,
                            group = interaction(decile, region))) +
  geom_vline(xintercept = rend[-length(rend)], colour = "grey60",
             linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = rend["promoter"], colour = "#C0392B",
             linetype = "dashed", linewidth = 0.4) +
  geom_point(size = 0.7, alpha = 0.5) +
  geom_smooth(method = "loess", span = 0.35, se = FALSE, linewidth = 0.7) +
  scale_colour_manual(values = setNames(DECILE_PAL, 1:10), name = "Expr decile",
                      guide = guide_legend(reverse = TRUE)) +
  scale_x_continuous(breaks = rmid, labels = rlab,
                     expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Mean CpG methylation β (%)",
       title = "Methylation across discrete gene regions, bodywall",
       subtitle = NULL) +   # no subtitle: n = 14,932 genes is given in the figure caption
  theme_pub() + theme(panel.grid = element_blank(),
                      axis.text.x = element_text(size = 8),
                      legend.position = "right")
save_fig(pg_bw, FIGS, "figS_region_decile_metagene_bodywall", 7.0, 2.7)

# ---- [10] Sample PCA and correlation on 1 Mb-window beta ---------------------
# fig2i_sample_pca_correlation. Not reported in the paper.
# Uses the per-sample 1 Mb windows of [4].
cat("[10] fig2i sample PCA (supp)\n")
wmat <- dcast(per, chr + win ~ sample, value.var = "beta")
wmat <- wmat[complete.cases(wmat)]
pmat <- as.matrix(wmat[, ..samp]); pmat <- pmat[apply(pmat, 1, sd) > 0, , drop = FALSE]
pcd <- prcomp(t(pmat), scale. = TRUE); ve <- round(100*pcd$sdev^2/sum(pcd$sdev^2), 1)
pca_dt <- data.table(sample = samp, condition = cond, PC1 = pcd$x[,1], PC2 = pcd$x[,2])
p_pca <- ggplot(pca_dt, aes(PC1, PC2, colour = condition)) +
  geom_point(size = 4) + geom_text(aes(label = sample), vjust = -1.1, size = 3.2, show.legend = FALSE) +
  scale_colour_manual(values = COL_COND) +
  labs(title = "Sample PCA (1 Mb-window β)", x = sprintf("PC1 (%.1f%%)", ve[1]),
       y = sprintf("PC2 (%.1f%%)", ve[2])) + theme_pub()
cmat <- cor(pmat); cm_dt <- as.data.table(as.table(cmat)); setnames(cm_dt, c("s1","s2","r"))
p_cor <- ggplot(cm_dt, aes(s1, s2, fill = r)) + geom_tile() +
  geom_text(aes(label = sprintf("%.3f", r)), size = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = mean(cmat[lower.tri(cmat)])) +
  labs(title = "Sample β correlation", x = NULL, y = NULL) + theme_pub()
save_fig(p_pca | p_cor, FIGS, "fig2i_sample_pca_correlation", 10, 4.2)
fwrite(pca_dt, file.path(DAT, "sample_pca_coords.tsv"), sep = "\t")

# ---- [11] Session information ------------------------------------------------
# Record the package versions used by this run.
writeLines(capture.output(sessionInfo()), file.path(BATCH, "sessionInfo_02_landscape.txt"))
cat("[02_landscape] done\n")
