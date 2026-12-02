#!/usr/bin/env Rscript
# ==============================================================================
# 04_TEs.R
# Purpose : Transposable element methylation by class, age (Kimura divergence) and location (gene
#           overlapping or intergenic), on the PacBio HiFi body wall methylome and the WGBS tail methylomes.
# Paper   : Fig. 6, Fig. S9 (file by file in README.md).
# Input   : Tables and objects written by 01_genome_toolkit, 02_landscape. Cluster files: the 2 lines marked
#           "cluster path" below.
# Output  : 04_TEs/data (tables), 04_TEs/objects (cached R objects), 04_TEs/figures/main and
#           figures/supplementary (only the figure files the manuscript includes).
# Run     : sbatch 04_TEs/jobs/04_TEs.slurm from the repository root; bash run_all.slurm runs all steps in
#           order.
# Needs   : R 4.4.1 with bsseq, data.table, GenomicRanges, ggplot2, ggridges, IRanges. Versions as last run
#           are in software_versions/.
# ==============================================================================
# Sections:
#   [0]  Setup: seed, packages, paths, palettes, savers
#   [1]  Inputs: TE table, WGBS bsseq, GFF
#   [1b] Repeat fraction of the assembly
#   [1c] TE classes, WGBS counts, gene set
#   [2]  Per-TE-copy WGBS methylation (pooled per condition)
#   [3]  WGBS tail arm: figS4_*_wgbs_tail figures and non-conversion floor
#   [4]  PacBio HiFi body wall arm: fig4*_bodywall figures and platform tables
#   [4b] Age deciles within class x location (fig4c_te_age_by_class_location_bodywall)
#   [5]  Statistics quoted in the text (both platforms)
#   [6]  Session information
#
# Method notes:
#   - Platforms. The figures written to figures/main use the PacBio HiFi body wall methylome, because
#     long reads quantify about 20% more TE copies than short-read WGBS. The WGBS tail versions
#     (control vs amputated) go to figures/supplementary. The two platforms are also two tissues.
#   - Chromosomes. keep_chr = chr1-31 + HiC_scaffold_1563 (mitochondrial scaffold), for every data type.
#   - Per-copy methylation. Summed methylated reads over summed coverage; a copy needs >= 3 covered CpGs.
#   - Age. Kimura divergence is a percentage (higher = older), taken from the CpG-adjusted column. It is
#     not converted to Myr, because there is no mollusc molecular clock.
#   - Statistics. Per-copy rows are not independent, so P values are descriptive (see [5]).
#   - Seed. Fixed at 20260426.
#   - This script produces every table and figure of 04_TEs. A clean run takes about 15 min and modest
#     RAM.
# ==============================================================================

# ---- [0] Setup: seed, packages, paths, palettes, savers ---------------------
set.seed(20260426)
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(IRanges)
  library(bsseq); library(ggplot2); library(ggridges)
})

PIPE <- Sys.getenv("METH_PIPE"); stopifnot("set METH_PIPE to the repository root" = nzchar(Sys.getenv("METH_PIPE")))
TE   <- "/mnt/data/alfredvar/30-Genoma/32-Repeats/age_of_transposons/collapsed_te_age_data.tsv"  # cluster path: edit to run elsewhere
B01 <- file.path(PIPE, "01_genome_toolkit/objects"); B02 <- file.path(PIPE, "02_landscape/objects")
BATCH <- file.path(PIPE, "04_TEs")
DAT <- file.path(BATCH, "data"); FIGM <- file.path(BATCH, "figures/main")
FIGS <- file.path(BATCH, "figures/supplementary")
for (d in c(DAT, FIGM, FIGS)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
keep_chr <- c(paste0("chr", 1:31), "HiC_scaffold_1563")  # chr1-31 + mitochondrial scaffold

# Class palette: SINE is magenta, not teal, so it stays distinguishable from DNA.
# Location palette: gene-overlapping green, intergenic red.
COL_CLASS <- c(LTR = "#2471A3", RC = "#F39C12", LINE = "#8E44AD",
               DNA = "#1ABC9C", SINE = "#D81B60")
COL_LOC   <- c(`Gene-overlapping` = "#2CA25F", Intergenic = "#E78A8A")
theme_pub <- function() theme_classic(base_size = 9, base_family = "sans") +
  theme(plot.title = element_text(size = 10, face = "bold"),
        plot.subtitle = element_text(size = 8, colour = "grey30"),
        panel.grid.major.y = element_line(linewidth = 0.25, colour = "grey90"),
        strip.background = element_blank())   # no boxes around facet labels
# Figure files of this step that the manuscript includes. The save functions write only these;
# plots built for other figures are not written.
PAPER_FIGURES <- c("fig4a_te_methylation_by_class_bodywall",
                   "fig4b_te_methylation_by_class_location_bodywall",
                   "fig4c_te_age_by_class_location_bodywall", "figS4_te_methylation_by_class_wgbs_tail",
                   "figS4_te_methylation_by_class_location_wgbs_tail",
                   "figS4_te_age_by_class_location_wgbs_tail")
save_fig <- function(p, name, w, h) {
  if (!(name %in% PAPER_FIGURES)) return(invisible(NULL))   # not in the manuscript: not written
  # cairo_pdf so the β glyph renders in the PDF (avoids the mbcsToSbcs conversion failure)
  ggsave(file.path(FIGM, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIGM, paste0(name, ".png")), p, width = w, height = h, dpi = 150)
  ggsave(file.path(FIGM, paste0(name, ".svg")), p, width = w, height = h)
  cat(sprintf("  saved %s\n", name))
}
save_supp <- function(p, name, w, h) {   # same as save_fig(), writes to figures/supplementary
  if (!(name %in% PAPER_FIGURES)) return(invisible(NULL))   # not in the manuscript: not written
  ggsave(file.path(FIGS, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIGS, paste0(name, ".png")), p, width = w, height = h, dpi = 150)
  ggsave(file.path(FIGS, paste0(name, ".svg")), p, width = w, height = h)
  cat(sprintf("  saved %s (supplementary)\n", name))
}

# ---- [1] Inputs: TE table, WGBS bsseq, GFF ----------------------------------
# Reads the TE age table here (chromosome filter applied). The strand-collapsed cov >= 5 WGBS bsseq
# object and the filtered GFF of 01_genome_toolkit (gene universe) are read in [1c].
cat("[1] TE table + bsseq + gff\n")
te <- fread(TE)
te <- te[chrom %in% keep_chr]

# ---- [1b] Repeat fraction of the assembly -----------------------------------
# Merged repeat bp over chr1-31 + mitochondrial scaffold, divided by the assembly length. Copies overlap
# one another extensively, so intervals are merged (reduce) before summing. The fraction is computed
# before the class filter in [1c], so unclassified copies still count as repeat.
gen_len <- sum(width(readRDS(file.path(B01, "genome_chrmt.rds"))))
# same 1-based convention as te_gr below
rep_bp  <- sum(width(reduce(GRanges(te$chrom, IRanges(te$start, te$end)))))
fwrite(data.table(genome_bp = gen_len, merged_repeat_bp = rep_bp,
                  repeat_fraction = rep_bp / gen_len),
       file.path(DAT, "te_genome_fraction.tsv"), sep = "\t")
cat(sprintf("  repeats cover %.1f%% of the chr1-31+mt assembly (%d of %.0f bp, merged)\n",
            100 * rep_bp / gen_len, rep_bp, as.numeric(gen_len)))

# ---- [1c] TE classes, WGBS counts, gene set ---------------------------------
# Collapse class_family to the five scored classes. Copies that match none of the five prefixes
# ("Unknown") are dropped here from all downstream analyses; they still count in the repeat fraction
# of [1b]. te_unclassified_counts.tsv holds the 16.2% of unclassified copies quoted in the Methods.
cf <- as.character(te$class_family)
te[, class := ifelse(grepl("^LINE", cf), "LINE", ifelse(grepl("^SINE", cf), "SINE",
              ifelse(grepl("^LTR", cf), "LTR", ifelse(grepl("^DNA", cf), "DNA",
              ifelse(grepl("^RC", cf), "RC", "Unknown")))))]
n_te_all <- nrow(te); n_te_unk <- sum(te$class == "Unknown")
fwrite(data.table(statistic = c("n_copies_annotated", "n_unclassified_dropped", "pct_unclassified"),
                  value = c(n_te_all, n_te_unk, 100 * n_te_unk / n_te_all)),
       file.path(DAT, "te_unclassified_counts.tsv"), sep = "\t")
te <- te[class %in% names(COL_CLASS)]
te[, te_uid := .I]
te_gr <- GRanges(te$chrom, IRanges(te$start, te$end), te_uid = te$te_uid)

# WGBS counts pooled per condition (sample names starting with A are amputated).
bs <- readRDS(file.path(B02, "bsseq_cov5_chrmt.rds"))
chrs <- as.character(seqnames(bs)); bs <- bs[chrs %in% keep_chr, ]
gr <- granges(bs)
M <- as.matrix(getCoverage(bs, type = "M")); Cv <- as.matrix(getCoverage(bs, type = "Cov"))
samp <- sampleNames(bs); cond <- ifelse(grepl("^A", samp), "Amputated", "Control")
mc <- rowSums(M[, cond == "Control", drop = FALSE]); cc <- rowSums(Cv[, cond == "Control", drop = FALSE])
ma <- rowSums(M[, cond == "Amputated", drop = FALSE]); ca <- rowSums(Cv[, cond == "Amputated", drop = FALSE])
gff <- readRDS(file.path(B01, "gff_chrmt.rds"))
# No biotype filter on the gene set, so "Gene-overlapping" includes about 420 pseudogene-only overlaps.
gene_gr <- reduce(gff[gff$type == "gene"])

# ---- [2] Per-TE-copy WGBS methylation (pooled per condition) ----------------
# Overlap CpGs with TE copies (foverlaps). Per copy: beta_ctrl and beta_amp (summed M over summed Cov
# within condition), kept only with >= 3 covered CpGs.
# Writes data/te_methylation_per_copy.tsv (with coordinates, so any copy can be located).
cat("[2] per-TE methylation\n")
cpg_dt <- data.table(chr = as.character(seqnames(gr)), start = start(gr), end = start(gr),
                     mc = mc, cc = cc, ma = ma, ca = ca)
te_dt <- data.table(chr = te$chrom, start = te$start, end = te$end, te_uid = te$te_uid)
setkey(te_dt, chr, start, end); setkey(cpg_dt, chr, start, end)
ov <- foverlaps(cpg_dt, te_dt, nomatch = 0L)
per_te <- ov[, .(beta_ctrl = sum(mc)/pmax(sum(cc),1), beta_amp = sum(ma)/pmax(sum(ca),1),
                 n_cpg = .N), by = te_uid][n_cpg >= 3]
# Age column. The source column names read backwards: kimura_div is the raw K2P divergence and
# kimura_div_CpG is the CpG-adjusted one. The analysis uses the adjusted column, because
# methylation-driven CpG->TpG deamination inflates the raw estimate with a component of the response
# (with the adjusted column every class rho is negative, e.g. LTR +0.008 raw, -0.009 adjusted). The raw
# column is kept as kimura_unadj for the sensitivity rows only, never as a result.
te_loc <- te[, .(te_uid, class, kimura = kimura_div_CpG, kimura_unadj = kimura_div)]
te_loc[, loc := ifelse(overlapsAny(te_gr, gene_gr)[match(te_uid, te$te_uid)],
                       "Gene-overlapping", "Intergenic")]
per_te <- merge(per_te, te_loc, by = "te_uid")
# coordinates, so any copy can be located
per_te <- merge(te[, .(te_uid, chrom, start, end, te_name, class_family)], per_te, by = "te_uid")
per_te[, class := factor(class, levels = names(COL_CLASS))]
per_te[, loc := factor(loc, levels = names(COL_LOC))]
per_te[, beta_pooled := (beta_ctrl*1 + beta_amp*1)/2]   # equal-weight mean of the two condition betas
fwrite(per_te, file.path(DAT, "te_methylation_per_copy.tsv"), sep = "\t")
cat(sprintf("  %s TE copies with >=3 CpGs\n", format(nrow(per_te), big.mark = ",")))

# Class order on the ridge y axis, top to bottom, shared by [3] and [4].
ridge_classes <- c("LTR", "RC", "LINE", "DNA", "SINE")

# ---- [3] WGBS tail arm: figS4_*_wgbs_tail figures and non-conversion floor ----
# The three WGBS tail figures (class ridges, location ridges, Kimura decile lines), written to
# figures/supplementary; they form one supplementary figure in the paper. The body wall versions are
# in [4]. This section also computes the bisulfite non-conversion floor and writes it to a table.

# figS4_te_methylation_by_class_wgbs_tail: ridges by class, Control | Amputated.
# melt() is called with an explicit namespace, in case it is masked.
long <- data.table::melt(per_te, id.vars = c("te_uid","class","loc"),
             measure.vars = c("beta_ctrl","beta_amp"),
             variable.name = "condition", value.name = "beta")
long[, condition := factor(ifelse(condition == "beta_ctrl","Control","Amputated"),
                           levels = c("Control","Amputated"))]
long[, class := factor(class, levels = rev(ridge_classes))]
# Non-conversion floor. There is no spike-in, so the standard proxy is the mean CHH methylation from
# the Bismark splitting reports (CHH methylation is essentially absent in invertebrates). Betas at or
# below this floor are indistinguishable from conversion error. The value is parsed here, never
# hard-coded.
SPLIT_DIR <- "/mnt/data/alfredvar/jmiranda/50-Genoma/51-Metilacion/09_methylation_calls"  # cluster path: edit to run elsewhere
chh <- vapply(c("C1","C2","A1","A2"), function(s) {
  f <- file.path(SPLIT_DIR, sprintf("%s_paired_bismark_bt2_pe.deduplicated_splitting_report.txt", s))
  if (!file.exists(f)) return(NA_real_)
  l <- grep("C methylated in CHH context", readLines(f), value = TRUE)[1]
  as.numeric(sub("%.*", "", sub(".*:\\s*", "", l)))
}, numeric(1))
nonconv <- mean(chh, na.rm = TRUE)                       # percent
fwrite(data.table(sample = names(chh), chh_pct = chh), file.path(DAT, "non_conversion_rate.tsv"), sep = "\t")
cat(sprintf("  non-conversion proxy (mean CHH): %.2f%%  [%s]\n", nonconv,
            paste(sprintf("%s %.1f", names(chh), chh), collapse = ", ")))
# The floor is not drawn on any figure: it is a quality-control quantity, not a result. It is written
# to non_conversion_rate.tsv so that the Methods and Limitations can quote it.

pa <- ggplot(long, aes(beta*100, class, fill = class)) +
  geom_density_ridges(alpha = 0.85, scale = 1.4, colour = "white", linewidth = 0.2) +
  facet_wrap(~ condition, ncol = 2) +
  scale_fill_manual(values = COL_CLASS, guide = "none") +
  scale_x_continuous(limits = c(0, 100)) +
  labs(x = "Per-copy mean CpG methylation β (%)", y = "TE class",
       title = "TE methylation by class") +
  theme_pub()
save_supp(pa, "figS4_te_methylation_by_class_wgbs_tail", 6.0, 3.4)

# figS4_te_methylation_by_class_location_wgbs_tail: ridges, gene-overlapping vs intergenic.
# Draw order: the local copy puts Gene-overlapping last in the loc factor so ggridges draws it on top;
# `breaks` keeps it first in the legend. The loc order of per_te itself stays intact.
per_te[, class := factor(class, levels = rev(ridge_classes))]
pb_dt <- copy(per_te)
pb_dt[, loc := factor(loc, levels = c("Intergenic", "Gene-overlapping"))]  # gene-overlapping on top
pb <- ggplot(pb_dt, aes(beta_pooled*100, class, fill = loc)) +
  geom_density_ridges(alpha = 0.7, scale = 1.3, colour = "black", linewidth = 0.2) +
  scale_fill_manual(values = COL_LOC, name = "Genomic location",
                    breaks = c("Gene-overlapping", "Intergenic")) +  # legend: gene-overlapping first
  scale_x_continuous(limits = c(-3, 103), breaks = c(0, 25, 50, 75, 100)) +
  labs(x = "Per-copy mean CpG methylation β (%)", y = "TE class",
       title = "TE methylation: gene-overlapping vs intergenic") +
  theme_pub() + theme(legend.position = "right")
save_supp(pb, "figS4_te_methylation_by_class_location_wgbs_tail", 6.5, 3.6)

# Methylation by class x location x age (WGBS tail). Kimura divergence is a percentage from the family
# consensus (higher = older). Copies are binned into 5 equal-N quintiles labelled Q1..Q5; the actual
# % ranges go to the log and to te_kimura_quintile_ranges.tsv (written in [4]).
age <- copy(per_te)[!is.na(kimura)]
qlo <- quantile(age$kimura, probs = seq(0.0, 0.8, 0.2))
qhi <- quantile(age$kimura, probs = seq(0.2, 1.0, 0.2))
qbrk <- c(-Inf, qhi[1:4], Inf)                       # 6 breaks -> 5 quintile bins
qlab <- sprintf("Q%d", 1:5)                          # quintile labels (Q1 = youngest)
qrng <- sprintf("Q%d %.1f-%.1f%%", 1:5, qlo, qhi)    # quintile -> actual Kimura % range
age[, age_bin := cut(kimura, breaks = qbrk, labels = qlab, include.lowest = TRUE)]
# The quintile ranges are printed to the log; they are not drawn on a figure.
cat(sprintf("  Kimura quintile ranges: %s\n", paste(qrng, collapse = "; ")))
qr_wgbs <- data.table(platform = "WGBS_tail", quintile = qlab, kimura_lo = as.numeric(qlo), kimura_hi = as.numeric(qhi),
                      n = as.integer(table(age$age_bin)[qlab]))
# Correlation table (descriptive coefficients, no test here; the tests are in [5]):
# Kimura vs beta, overall and per class -> te_kimura_methylation_correlation.tsv
kim_cor <- rbind(
  data.table(class = "All", pearson_r = cor(age$kimura, age$beta_pooled, use = "complete.obs"),
             spearman_rho = cor(age$kimura, age$beta_pooled, method = "spearman", use = "complete.obs"), n = nrow(age)),
  age[, .(pearson_r = cor(kimura, beta_pooled, use = "complete.obs"),
          spearman_rho = cor(kimura, beta_pooled, method = "spearman", use = "complete.obs"), n = .N), by = class])
fwrite(kim_cor, file.path(DAT, "te_kimura_methylation_correlation.tsv"), sep = "\t")
cat("  Kimura vs methylation correlation (Pearson r / Spearman rho):\n"); print(kim_cor)
# The quintile aggregate is used only for the [5] statistics table (quintile rows) and its own TSV.
# It is not drawn in any figure.
agg <- age[!is.na(age_bin), .(beta = mean(beta_pooled, na.rm = TRUE),
                              se = sd(beta_pooled, na.rm = TRUE)/sqrt(.N), n = .N),
           by = .(class, loc, age_bin)]
fwrite(agg, file.path(DAT, "te_age_by_class_location.tsv"), sep = "\t")

# figS4_te_age_by_class_location_wgbs_tail: age deciles within class x location, same design as
# fig4c_te_age_by_class_location_bodywall (mean per-copy beta at the decile's mean Kimura divergence;
# copy totals in each panel). decile_table() and decile_panel() are defined once here and reused in [4b].
dlab <- sprintf("D%d", 1:10)
decile_table <- function(dt, beta_col) {
  dt <- copy(dt)
  setnames(dt, beta_col, "b")
  dt[, age_dec := cut(kimura, breaks = c(-Inf, quantile(kimura, probs = seq(0.1, 0.9, 0.1)), Inf),
                      labels = dlab, include.lowest = TRUE), by = .(class, loc)]
  dt[!is.na(age_dec), .(beta = mean(b, na.rm = TRUE), se = sd(b, na.rm = TRUE) / sqrt(.N),
                        frac50 = mean(b > 0.5, na.rm = TRUE), n = .N,
                        kimura_mean = mean(kimura), kimura_lo = min(kimura), kimura_hi = max(kimura)),
     by = .(class, loc, age_dec)][order(class, loc, age_dec)]
}
decile_panel <- function(dec) {
  dec <- copy(dec); dec[, class := factor(as.character(class), levels = ridge_classes)]
  n_lab <- dec[, .(n_tot = sum(n)), by = .(class, loc)]   # exact copy totals per class x location
  n_lab[, `:=`(x = Inf, y = Inf, lab = format(n_tot, big.mark = ",", trim = TRUE),
               vj = ifelse(loc == "Intergenic", 2.8, 1.4))]   # stacked in the empty top-right corner
  ggplot(dec, aes(kimura_mean, beta * 100, colour = loc, group = loc)) +
    geom_ribbon(aes(ymin = (beta - se) * 100, ymax = (beta + se) * 100, fill = loc), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 0.55) + geom_point(size = 1.1) +
    geom_text(data = n_lab, aes(x = x, y = y, label = lab, colour = loc, vjust = vj), inherit.aes = FALSE,
              hjust = 1.05, size = 2.2, show.legend = FALSE) +
    facet_wrap(~ class, ncol = 5, scales = "free_x") +
    scale_x_continuous(n.breaks = 5) +
    scale_colour_manual(values = COL_LOC, name = "Genomic location") +
    scale_fill_manual(values = COL_LOC, guide = "none") +
    labs(x = "TE age: mean Kimura divergence of each age decile (%)", y = "Mean CpG methylation \u03b2 (%)",
         title = "TE methylation and Kimura divergence") +
    theme_pub() + theme(axis.text.x = element_text(size = 6), plot.margin = margin(4, 4, 4, 8))
}
dec_w <- decile_table(age, "beta_pooled")
fwrite(dec_w, file.path(DAT, "te_age_decile_by_class_location_wgbs_tail.tsv"), sep = "\t")
save_supp(decile_panel(dec_w), "figS4_te_age_by_class_location_wgbs_tail", 7.0, 2.5)

# ---- [4] PacBio HiFi body wall arm: fig4*_bodywall figures and platform tables ----
# The TE analysis on the PacBio HiFi 5mC calls. Long reads quantify about 20% more copies than
# short-read WGBS, so the HiFi body wall figures go to figures/main and the WGBS tail versions of [3]
# to figures/supplementary. Palettes and titles are the same in both arms; the class and location
# figures are ridges for WGBS and histograms for HiFi.
# Two caveats apply to these figures wherever they are shown:
#   (1) Tissue: HiFi = body wall (2 intact slugs), WGBS = tail. Every per-copy cross-platform
#       comparison below is also a cross-tissue comparison.
#   (2) The 0.28% bisulfite floor does not apply to kinetic calls: jasmine 5mC has its own error model
#       (vendor per-call false-positive rate about 11%, averaged at about 18x), so near-zero HiFi
#       values are not interpretable against the WGBS floor.
# Source object: the same CpG set as the Bodywall arm of figS_tss5kb_metagene_decile_3conditions in
# 02_landscape (methbat 5mC pileup, strand-combined dyads, cov >= 5 in both slugs, jasmine calls,
# correlation with WGBS r = 0.95).
cat("[4] PacBio HiFi bodywall TE arm\n")
hifi <- readRDS(file.path(B02, "hifi_bodywall_cpg_persample_chrmt.rds"))
hifi <- hifi[chr %in% keep_chr]
# Pool the two body wall slugs (summed modified reads over summed coverage, the same estimator as the
# WGBS per-condition betas).
hifi_dt <- hifi[, .(chr, start = pos, end = pos, mod = mod_1 + mod_2, cov = cov_1 + cov_2)]
setkey(hifi_dt, chr, start, end)
ovh <- foverlaps(hifi_dt, te_dt, nomatch = 0L)
per_te_h <- ovh[, .(beta_bw = sum(mod) / pmax(sum(cov), 1), n_cpg_hifi = .N),
                by = te_uid][n_cpg_hifi >= 3]                  # same >= 3 CpG filter as the WGBS arm
per_te_h <- merge(per_te_h, te_loc, by = "te_uid")
per_te_h <- merge(te[, .(te_uid, chrom, start, end, te_name, class_family)], per_te_h, by = "te_uid")
per_te_h[, loc := factor(loc, levels = names(COL_LOC))]
fwrite(per_te_h, file.path(DAT, "te_methylation_per_copy_hifi.tsv"), sep = "\t")
cat(sprintf("  %s TE copies with >=3 HiFi CpGs vs %s on WGBS cov5 (%.2fx)\n",
            format(nrow(per_te_h), big.mark = ","), format(nrow(per_te), big.mark = ","),
            nrow(per_te_h) / nrow(per_te)))

# Where the extra copies come from: quantifiable copies per fixed Kimura bin per platform, against all
# annotated copies. Young, near-identical copies multimap on short reads, so the HiFi gain should
# concentrate in the low-Kimura bins. annotated_total is binned on the CpG-adjusted column, like both
# platform arms.
kb   <- c(0, 5, 10, 15, 20, 25, Inf)
klab <- c("0-5", "5-10", "10-15", "15-20", "20-25", ">25")
cov_kim <- rbind(
  te[!is.na(kimura_div_CpG), .(platform = "annotated_total", n = .N),
     by = .(kim_bin = cut(kimura_div_CpG, kb, labels = klab, include.lowest = TRUE))],
  per_te[!is.na(kimura), .(platform = "WGBS_tail", n = .N),
         by = .(kim_bin = cut(kimura, kb, labels = klab, include.lowest = TRUE))],
  per_te_h[!is.na(kimura), .(platform = "HiFi_bodywall", n = .N),
           by = .(kim_bin = cut(kimura, kb, labels = klab, include.lowest = TRUE))])
cov_kim <- dcast(cov_kim, kim_bin ~ platform, value.var = "n", fill = 0L)
setcolorder(cov_kim, c("kim_bin", "annotated_total", "WGBS_tail", "HiFi_bodywall"))
cov_kim[, `:=`(pct_wgbs = 100 * WGBS_tail / annotated_total,
               pct_hifi = 100 * HiFi_bodywall / annotated_total)]
fwrite(cov_kim, file.path(DAT, "te_platform_coverage_by_kimura.tsv"), sep = "\t")
cat("  quantifiable copies per Kimura bin (annotated / WGBS / HiFi):\n"); print(cov_kim)

# Per-class copy counts and cross-platform per-copy agreement (tables and log only, no figure).
joint <- merge(per_te[, .(te_uid, beta_pooled, n_cpg)],
               per_te_h[, .(te_uid, beta_bw, n_cpg_hifi, class, kimura, loc)], by = "te_uid")
cmp <- rbind(
  data.table(class = "All", n_wgbs = nrow(per_te), n_hifi = nrow(per_te_h), n_both = nrow(joint)),
  Reduce(function(a, b) merge(a, b, by = "class", all = TRUE),
         list(per_te[, .(n_wgbs = .N), by = .(class = as.character(class))],
              per_te_h[, .(n_hifi = .N), by = .(class = as.character(class))],
              joint[, .(n_both = .N), by = .(class = as.character(class))])))
fwrite(cmp, file.path(DAT, "te_platform_coverage_comparison.tsv"), sep = "\t")
agree <- rbind(
  data.table(class = "All",
             pearson_r = joint[, cor(beta_pooled, beta_bw, use = "complete.obs")],
             spearman_rho = joint[, cor(beta_pooled, beta_bw, method = "spearman", use = "complete.obs")],
             n = nrow(joint)),
  joint[, .(pearson_r = cor(beta_pooled, beta_bw, use = "complete.obs"),
            spearman_rho = cor(beta_pooled, beta_bw, method = "spearman", use = "complete.obs"),
            n = .N), by = .(class = as.character(class))])
fwrite(agree, file.path(DAT, "te_platform_percopy_agreement.tsv"), sep = "\t")
cat("  cross-platform per-copy agreement (WGBS tail vs HiFi bodywall; cross-tissue):\n")
print(agree)

# Ridge version of fig4a_te_methylation_by_class_bodywall (per-copy methylation by class, HiFi body
# wall). The pha object is replaced by the histogram version below before saving.
ph_dt <- copy(per_te_h)
ph_dt[, class := factor(class, levels = rev(ridge_classes))]
pha <- ggplot(ph_dt, aes(beta_bw * 100, class, fill = class)) +
  geom_density_ridges(alpha = 0.85, scale = 1.4, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = COL_CLASS, guide = "none") +
  scale_x_continuous(limits = c(0, 100)) +
  labs(x = "Per-copy mean CpG methylation β (%)", y = "TE class",
       title = "TE methylation by class") +
  theme_pub()

# Ridge version of fig4b_te_methylation_by_class_location_bodywall (gene-overlapping vs intergenic,
# HiFi body wall); phb is also replaced by the histogram version below. Same design and palette as
# the WGBS figure in [3], including the draw order that puts the gene-overlapping ridge in front while
# the legend lists it first.
phb_dt <- copy(per_te_h)
phb_dt[, class := factor(class, levels = rev(ridge_classes))]
phb_dt[, loc := factor(loc, levels = c("Intergenic", "Gene-overlapping"))]
phb <- ggplot(phb_dt, aes(beta_bw * 100, class, fill = loc)) +
  geom_density_ridges(alpha = 0.7, scale = 1.3, colour = "black", linewidth = 0.2) +
  scale_fill_manual(values = COL_LOC, name = "Genomic location",
                    breaks = c("Gene-overlapping", "Intergenic")) +
  scale_x_continuous(limits = c(-3, 103), breaks = c(0, 25, 50, 75, 100)) +
  labs(x = "Per-copy mean CpG methylation β (%)", y = "TE class",
       title = "TE methylation: gene-overlapping vs intergenic") +
  theme_pub() +
  # title at size 9 so that it is not clipped at the right edge
  theme(legend.position = "right", plot.title = element_text(size = 9, face = "bold"))
# fig4a_te_methylation_by_class_bodywall and fig4b_te_methylation_by_class_location_bodywall as
# histograms with 1% bins, so that the y axis has a scale and units. One panel per TE class. Bar height
# = % of that class's copies (per location in fig4b) whose per-copy beta falls in the 1%-wide bin, so
# the bars of each class (each class x location in fig4b) sum to 100%. Same colours and class order.
BINW <- 1
ph_dt[, class := factor(class, levels = ridge_classes)]; phb_dt[, class := factor(class, levels = ridge_classes)]
YLAB <- "Copies (%)"
th_fac <- theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", size = 8),
                panel.spacing.y = unit(3, "pt"), axis.text.y = element_text(size = 6.5))
pha <- ggplot(ph_dt, aes(beta_bw * 100, fill = class, colour = class)) +
  geom_histogram(aes(y = after_stat(density * width * 100)), binwidth = BINW, boundary = 0, closed = "left",
                 linewidth = 0.1, alpha = 0.9) +   # outline = fill colour: smooth look, no white seams in PDF
  scale_colour_manual(values = COL_CLASS, guide = "none") +
  facet_grid(class ~ ., switch = "y") +
  scale_fill_manual(values = COL_CLASS, guide = "none") +
  # coord, not scale limits: no copy is dropped at beta = 0 or 100
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100), expand = expansion(mult = 0.01)) + coord_cartesian(xlim = c(0, 100)) +
  scale_y_continuous(n.breaks = 3, expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Per-copy mean CpG methylation \u03b2 (%)", y = YLAB, title = "TE methylation by class") +
  theme_pub() + th_fac
phb <- ggplot(phb_dt[order(loc)], aes(beta_bw * 100, fill = loc, colour = loc, group = loc)) +
  geom_histogram(aes(y = after_stat(density * width * 100)), binwidth = BINW, boundary = 0, closed = "left",
                 position = "identity", linewidth = 0.1, alpha = 0.6) +
  scale_colour_manual(values = COL_LOC, guide = "none") +
  facet_grid(class ~ ., switch = "y") +
  scale_fill_manual(values = COL_LOC, name = "Genomic location", breaks = c("Gene-overlapping", "Intergenic")) +
  # coord, not scale limits: no copy is dropped at beta = 0 or 100
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100), expand = expansion(mult = 0.01)) + coord_cartesian(xlim = c(0, 100)) +
  scale_y_continuous(n.breaks = 3, expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Per-copy mean CpG methylation \u03b2 (%)", y = YLAB, title = "TE methylation: gene-overlapping vs intergenic") +
  theme_pub() + th_fac + theme(legend.position = "right", plot.title = element_text(size = 9, face = "bold"))
# Check: the bars sum to 100% per class (pha) and per class x location (phb).
ca <- as.data.table(layer_data(pha, 1))[, .(sum_pct = sum(y)), by = PANEL]
cb <- as.data.table(layer_data(phb, 1))[, .(sum_pct = sum(y)), by = .(PANEL, group)]
cat("fig4a bar sums per class (%):", paste(round(ca$sum_pct, 2), collapse = " "), "\n")
cat("fig4b bar sums per class x location (%):", paste(round(cb$sum_pct, 2), collapse = " "), "\n")
fwrite(as.data.table(layer_data(pha, 1))[, .(class = levels(ph_dt$class)[as.integer(PANEL)], bin_lo = xmin, bin_hi = xmax, pct_copies = y)],
       file.path(DAT, "fig4a_histogram_bins.tsv"), sep = "\t")
fwrite(as.data.table(layer_data(phb, 1))[, .(class = levels(phb_dt$class)[as.integer(PANEL)], loc = c("Intergenic", "Gene-overlapping")[group], bin_lo = xmin, bin_hi = xmax, pct_copies = y)],
       file.path(DAT, "fig4b_histogram_bins.tsv"), sep = "\t")
save_fig(pha, "fig4a_te_methylation_by_class_bodywall", 3.9, 3.6)
save_fig(phb, "fig4b_te_methylation_by_class_location_bodywall", 4.6, 3.6)

# Kimura quintiles x class x location on the HiFi copy set, for the [5] statistics. Quintiles are
# recomputed within the HiFi set (equal-N convention), so the bin edges differ from the WGBS ones; the
# ranges are printed to the log and written to te_kimura_quintile_ranges.tsv (both platforms). The bin
# count does not drive the result (quartiles, quintiles and deciles were compared outside this
# script). On body wall the decline is small and not monotone in every class ([5] writes a
# monotonicity flag per class x location).
age_h <- copy(per_te_h)[!is.na(kimura)]
qlo_h <- quantile(age_h$kimura, probs = seq(0.0, 0.8, 0.2))
qhi_h <- quantile(age_h$kimura, probs = seq(0.2, 1.0, 0.2))
qbrk_h <- c(-Inf, qhi_h[1:4], Inf)
age_h[, age_bin := cut(kimura, breaks = qbrk_h, labels = qlab, include.lowest = TRUE)]
cat(sprintf("  HiFi Kimura quintile ranges: %s\n",
            paste(sprintf("Q%d %.1f-%.1f%%", 1:5, qlo_h, qhi_h), collapse = "; ")))
fwrite(rbind(qr_wgbs, data.table(platform = "HiFi_bodywall", quintile = qlab, kimura_lo = as.numeric(qlo_h),
                                 kimura_hi = as.numeric(qhi_h), n = as.integer(table(age_h$age_bin)[qlab]))),
       file.path(DAT, "te_kimura_quintile_ranges.tsv"), sep = "\t")
kim_cor_h <- rbind(
  data.table(class = "All",
             pearson_r = cor(age_h$kimura, age_h$beta_bw, use = "complete.obs"),
             spearman_rho = cor(age_h$kimura, age_h$beta_bw, method = "spearman", use = "complete.obs"),
             n = nrow(age_h)),
  age_h[, .(pearson_r = cor(kimura, beta_bw, use = "complete.obs"),
            spearman_rho = cor(kimura, beta_bw, method = "spearman", use = "complete.obs"),
            n = .N), by = .(class = as.character(class))])
fwrite(kim_cor_h, file.path(DAT, "te_kimura_methylation_correlation_hifi.tsv"), sep = "\t")
cat("  HiFi Kimura vs methylation correlation (Pearson r / Spearman rho):\n"); print(kim_cor_h)
agg_h <- age_h[!is.na(age_bin), .(beta = mean(beta_bw, na.rm = TRUE),
                                  se = sd(beta_bw, na.rm = TRUE) / sqrt(.N), n = .N),
               by = .(class, loc, age_bin)]
fwrite(agg_h, file.path(DAT, "te_age_by_class_location_hifi.tsv"), sep = "\t")
# The HiFi quintile aggregate is written as a table only; it is not drawn in any figure.

# ---- [4b] Age deciles within class x location (fig4c_te_age_by_class_location_bodywall) ----
# Age deciles are computed within each class x location (equal copies per point). The figure shows the
# mean per-copy beta at each decile's mean Kimura divergence, with the copy count written in each
# panel. The share of copies above beta 0.5 per decile (frac50) is written to the table, not drawn.
dec_h <- decile_table(age_h, "beta_bw")
fwrite(dec_h, file.path(DAT, "te_age_decile_by_class_location_hifi.tsv"), sep = "\t")
age_h[, age_dec := cut(kimura, breaks = c(-Inf, quantile(kimura, probs = seq(0.1, 0.9, 0.1)), Inf),
                       labels = dlab, include.lowest = TRUE), by = .(class, loc)]
# STAT TEST: two-sided Mann-Whitney U (exact = FALSE), D10 vs D1 per class x location on per-copy
# values; rank biserial r = 2U/(n1 n2) - 1, positive when the oldest decile ranks higher. Numerator and
# denominator are doubles: n1*n2 overflows R integers above about 46k x 46k copies.
rb_dec <- age_h[!is.na(age_dec), {
  b1 <- beta_bw[age_dec == "D1"]; b10 <- beta_bw[age_dec == "D10"]
  w <- suppressWarnings(wilcox.test(b10, b1, exact = FALSE))
  .(n = .N, n_per_decile = as.integer(round(.N / 10)),
    spearman_rho = cor(kimura, beta_bw, method = "spearman", use = "complete.obs"),
    d10_vs_d1_rank_biserial = 2 * as.numeric(w$statistic) / (as.numeric(length(b10)) * as.numeric(length(b1))) - 1,
    d10_vs_d1_P = w$p.value,
    frac50_d1 = mean(b1 > 0.5), frac50_d10 = mean(b10 > 0.5),
    monotone = { m <- tapply(beta_bw, age_dec, mean); all(diff(m) <= 0) || all(diff(m) >= 0) })
}, by = .(class, loc)][order(loc, class)]
fwrite(rb_dec, file.path(DAT, "te_age_decile_stats_hifi.tsv"), sep = "\t")
cat("  HiFi age deciles, D10 vs D1 rank biserial by class x location:\n"); print(rb_dec)
save_fig(decile_panel(dec_h), "fig4c_te_age_by_class_location_bodywall", 7.0, 2.5)

# ---- [5] Statistics quoted in the text (both platforms) ---------------------
# The TE statistics the manuscript quotes are computed here, so that every quoted number has a
# producing script. Layout statistic | scope | value:
#   te_statistics_bodywall.tsv (HiFi, fig4*_bodywall figures) and te_statistics_wgbs_tail.tsv
#   (WGBS, figS4_*_wgbs_tail figures), plus te_condition_contrast_wgbs_tail.tsv (WGBS only).
# Tests, all two sided: location by Mann-Whitney (rank biserial r = 2U/(n1 n2) - 1, positive =
# gene-overlapping ranks higher); beta > 0.5 share by Fisher (OR + CI); Kimura vs beta by Spearman
# (asymptotic P); Q5-vs-Q1 quintile contrast by Mann-Whitney on per-copy values. Per-copy rows are not
# independent (see the pct_copies_overlapping_another row): P values are descriptive, the text quotes
# the effect sizes.
cat("[5] TE statistics for the text\n")
te_stats <- function(dt, beta_col, agg_tab, binned) {
  d <- copy(dt)[!is.na(get(beta_col))]
  d[, beta := get(beta_col)]
  d[, high := beta > 0.5]
  g <- d[loc == "Gene-overlapping"]; i <- d[loc == "Intergenic"]
  # STAT TEST: two-sided Mann-Whitney U (normal approximation), rank-biserial r below
  w  <- wilcox.test(g$beta, i$beta)
  # double: n1*n2 overflows a 32-bit integer
  rb <- 2 * as.numeric(w$statistic) / (as.numeric(nrow(g)) * nrow(i)) - 1
  # STAT TEST: two-sided Fisher exact on location x (beta > 0.5), conditional-MLE OR + 95% CI
  ft <- fisher.test(table(d$loc == "Gene-overlapping", d$high))
  row <- function(statistic, scope, value) data.table(statistic = statistic, scope = scope, value = as.numeric(value))
  loc2 <- c("Gene-overlapping", "Intergenic")
  out <- rbindlist(list(
    # Non-independence measure quoted in the Methods: percentage of this universe's copies that
    # overlap another copy of the same universe (computed per platform).
    if (all(c("chrom", "start", "end") %in% names(d)))
      row("pct_copies_overlapping_another", "All",
          100 * mean(countOverlaps(GRanges(d$chrom, IRanges(d$start, d$end))) > 1L)),
    row("n_copies", "All", nrow(d)),
    row("n_copies", loc2, c(nrow(g), nrow(i))),
    row("mean_beta", "All", mean(d$beta)),
    row("mean_beta", loc2, c(mean(g$beta), mean(i$beta))),
    row("median_beta", "All", median(d$beta)),
    row("median_beta", loc2, c(median(g$beta), median(i$beta))),
    row("pct_beta_gt_0.5", "All", 100 * mean(d$high)),
    row("pct_beta_gt_0.5", loc2, 100 * c(mean(g$high), mean(i$high))),
    row("n_copies_beta_gt_0.5", "All", sum(d$high)),
    row("pct_of_high_copies_gene_overlapping", "All", 100 * mean(d[high == TRUE, loc == "Gene-overlapping"])),
    row("mann_whitney_P", "Gene-overlapping vs Intergenic", w$p.value),
    row("rank_biserial_r", "Gene-overlapping vs Intergenic", rb),
    row("fisher_OR_beta_gt_0.5", "Gene-overlapping vs Intergenic", unname(ft$estimate)),
    row("fisher_OR_ci_low", "Gene-overlapping vs Intergenic", ft$conf.int[1]),
    row("fisher_OR_ci_high", "Gene-overlapping vs Intergenic", ft$conf.int[2]),
    row("fisher_P", "Gene-overlapping vs Intergenic", ft$p.value),
    d[, row("n_copies", paste(.BY$class, .BY$loc, sep = " | "), .N), by = .(class, loc)][, .(statistic, scope, value)],
    d[, row("mean_beta", paste(.BY$class, .BY$loc, sep = " | "), mean(beta)), by = .(class, loc)][, .(statistic, scope, value)],
    d[, row("median_beta", paste(.BY$class, .BY$loc, sep = " | "), median(beta)), by = .(class, loc)][, .(statistic, scope, value)],
    d[, row("pct_beta_gt_0.5", paste(.BY$class, .BY$loc, sep = " | "), 100 * mean(high)), by = .(class, loc)][, .(statistic, scope, value)],
    d[, row("n_copies", as.character(.BY$class), .N), by = class][, .(statistic, scope, value)],
    d[, row("mean_beta", as.character(.BY$class), mean(beta)), by = class][, .(statistic, scope, value)],
    d[, row("median_beta", as.character(.BY$class), median(beta)), by = class][, .(statistic, scope, value)],
    d[, row("pct_beta_gt_0.5", as.character(.BY$class), 100 * mean(high)), by = class][, .(statistic, scope, value)]
  ))
  out <- rbind(out,
    row("point_biserial_r", "Gene-overlapping vs Intergenic", cor(as.numeric(d$loc == "Gene-overlapping"), d$beta)),
    row("median_beta_of_copies_gt_0.5", "All", median(d[high == TRUE, beta])),
    # pct_kimura_gt_50: saturated K2P estimates (short fragments)
    row("pct_kimura_gt_50", "All", 100 * mean(d$kimura > 50, na.rm = TRUE)))
  # Kimura divergence vs methylation: Spearman rho with P, all copies, per class, per class x location
  k <- d[!is.na(kimura)]
  # STAT TEST: Spearman rho, asymptotic P
  sp <- function(x) { ct <- cor.test(x$kimura, x$beta, method = "spearman", exact = FALSE)
                      list(rho = unname(ct$estimate), P = ct$p.value, n = nrow(x)) }
  s_all <- sp(k)
  out <- rbind(out,
    row("kimura_spearman_rho", "All", s_all$rho), row("kimura_spearman_P", "All", s_all$P), row("kimura_n", "All", s_all$n),
    k[, { r <- sp(.SD); sc <- as.character(.BY$class)
          rbind(row("kimura_spearman_rho", sc, r$rho), row("kimura_spearman_P", sc, r$P), row("kimura_n", sc, r$n)) }, by = class][, .(statistic, scope, value)],
    k[, { r <- sp(.SD); sc <- paste(.BY$class, .BY$loc, sep = " | ")
          rbind(row("kimura_spearman_rho", sc, r$rho), row("kimura_spearman_P", sc, r$P), row("kimura_n", sc, r$n)) },
      by = .(class, loc)][, .(statistic, scope, value)],
    row("kimura_spearman_rho_range_by_class", "min", min(k[, cor(kimura, beta, method = "spearman"), by = class]$V1)),
    row("kimura_spearman_rho_range_by_class", "max", max(k[, cor(kimura, beta, method = "spearman"), by = class]$V1)),
    # Sensitivity: the same correlation on the raw (CpG-inflated) Kimura estimate.
    if ("kimura_unadj" %in% names(k)) rbindlist(list(
      # adjusted vs raw Kimura divergence: the r quoted in the Methods
      row("kimura_adj_vs_raw_pearson_r", "All", cor(k$kimura, k$kimura_unadj, use = "complete.obs")),
    row("pct_kimura_gt_50_UNADJUSTED", "All", 100 * mean(k$kimura_unadj > 50, na.rm = TRUE)),
    row("kimura_spearman_rho_UNADJUSTED", "All", cor(k$kimura_unadj, k$beta, method = "spearman", use = "complete.obs")),
      k[, row("kimura_spearman_rho_UNADJUSTED", as.character(.BY$class),
              cor(kimura_unadj, beta, method = "spearman", use = "complete.obs")), by = class][, .(statistic, scope, value)]))
    else NULL)
  # Oldest minus youngest quintile (Q5 - Q1) per class and location, from the quintile aggregate.
  q <- agg_tab[, .(value = beta[age_bin == "Q5"] - beta[age_bin == "Q1"],
                   # monotone: 1 = falls from Q1 to Q5 without a rise
                   monotone = as.numeric(all(diff(beta[order(as.character(age_bin))]) <= 0)),
                   n_q1 = n[age_bin == "Q1"], n_q5 = n[age_bin == "Q5"]), by = .(class, loc)]
  # Q5 - Q1 above is a difference of bin means with no test. The test is Mann-Whitney of the oldest vs
  # youngest quintile per class x location on the per-copy values. Rank biserial r is positive when the
  # oldest rank higher, so an age-driven loss is negative. Cells with < 20 copies in either bin return
  # NA. n runs to 10^5 and rows are not independent: P is descriptive, the text quotes r.
  bb <- copy(binned)[!is.na(age_bin)]
  bb[, b := get(beta_col)]
  bb <- bb[!is.na(b) & age_bin %in% c("Q1", "Q5")]
  qtest <- bb[, { b5 <- b[age_bin == "Q5"]; b1 <- b[age_bin == "Q1"]
                  if (length(b5) < 20L || length(b1) < 20L) {
                    list(rb = NA_real_, P = NA_real_, dmed = NA_real_)
                  } else {
                    # STAT TEST: two-sided Mann-Whitney U, oldest vs youngest quintile, rank-biserial r
                    wt <- wilcox.test(b5, b1)
                    list(rb = 2 * as.numeric(wt$statistic) / (as.numeric(length(b5)) * length(b1)) - 1,
                         P = wt$p.value, dmed = median(b5) - median(b1))
                  } }, by = .(class, loc)]
  out <- rbind(out,
    qtest[, row("quintile_Q5_vs_Q1_rank_biserial_r", paste(.BY$class, .BY$loc, sep = " | "), rb), by = .(class, loc)][, .(statistic, scope, value)],
    qtest[, row("quintile_Q5_vs_Q1_mannwhitney_P",   paste(.BY$class, .BY$loc, sep = " | "), P),  by = .(class, loc)][, .(statistic, scope, value)],
    qtest[, row("quintile_Q5_minus_Q1_median_beta",  paste(.BY$class, .BY$loc, sep = " | "), dmed), by = .(class, loc)][, .(statistic, scope, value)])
  out <- rbind(out,
    q[, row("quintile_Q5_minus_Q1_beta", paste(.BY$class, .BY$loc, sep = " | "), value), by = .(class, loc)][, .(statistic, scope, value)],
    q[, row("quintile_monotone_decline", paste(.BY$class, .BY$loc, sep = " | "), monotone), by = .(class, loc)][, .(statistic, scope, value)],
    q[, row("quintile_Q1_n", paste(.BY$class, .BY$loc, sep = " | "), n_q1), by = .(class, loc)][, .(statistic, scope, value)],
    q[, row("quintile_Q5_n", paste(.BY$class, .BY$loc, sep = " | "), n_q5), by = .(class, loc)][, .(statistic, scope, value)])
  out[]
}
stats_h <- te_stats(per_te_h, "beta_bw", agg_h, age_h)
fwrite(stats_h, file.path(DAT, "te_statistics_bodywall.tsv"), sep = "\t")
stats_w <- te_stats(per_te, "beta_pooled", agg, age)
fwrite(stats_w, file.path(DAT, "te_statistics_wgbs_tail.tsv"), sep = "\t")
# Copy counts against the classified annotation (the fraction of copies each platform quantifies).
counts <- data.table(statistic = c("n_classified_copies", "pct_classified_copies_quantified_wgbs_tail",
                                   "pct_classified_copies_quantified_hifi_bodywall", "n_copies_quantified_on_both_platforms"),
                     scope = "All",
                     value = c(nrow(te), 100 * nrow(per_te) / nrow(te), 100 * nrow(per_te_h) / nrow(te), nrow(joint)))
fwrite(counts, file.path(DAT, "te_copy_counts.tsv"), sep = "\t")
# Cross-platform floor and concordance on the copies both platforms quantify. The HiFi detection
# floor is what the kinetic caller reads where bisulfite calls beta exactly 0; the bisulfite floor is
# the CHH rate (`chh` above). The pct_wgbs_copies_below_conversion_floor row is computed over all
# WGBS-quantified copies (per_te), so it carries its own scope label.
fl <- joint[beta_pooled == 0, beta_bw]
floor_dt <- data.table(
  statistic = c("n_copies_wgbs_beta_0", "hifi_median_beta_at_wgbs_beta_0", "hifi_q25_beta_at_wgbs_beta_0",
                "hifi_q75_beta_at_wgbs_beta_0", "n_copies_wgbs_beta_gt_0.9", "hifi_median_beta_at_wgbs_beta_gt_0.9",
                "pct_concordant_at_beta_0.5", "n_gt_0.5_both", "n_gt_0.5_wgbs_only", "n_gt_0.5_hifi_only",
                "pct_wgbs_copies_below_conversion_floor"),
  scope = c(rep("Jointly quantified copies", 10), "All WGBS-quantified copies"),
  value = c(length(fl), median(fl), quantile(fl, 0.25), quantile(fl, 0.75),
            joint[, sum(beta_pooled > 0.9)], joint[beta_pooled > 0.9, median(beta_bw)],
            100 * joint[, mean((beta_pooled > 0.5) == (beta_bw > 0.5))],
            joint[, sum(beta_pooled > 0.5 & beta_bw > 0.5)], joint[, sum(beta_pooled > 0.5 & beta_bw <= 0.5)],
            joint[, sum(beta_pooled <= 0.5 & beta_bw > 0.5)],
            100 * mean(per_te$beta_pooled < mean(chh, na.rm = TRUE) / 100)))
fwrite(floor_dt, file.path(DAT, "te_platform_floor_concordance.tsv"), sep = "\t")
cat("  cross-platform floor / concordance:\n"); print(floor_dt)
cat("  bodywall (HiFi) headline statistics:\n")
print(stats_h[scope %in% c("All", "Gene-overlapping", "Intergenic", "Gene-overlapping vs Intergenic")])
cat("  WGBS tail headline statistics:\n")
print(stats_w[scope %in% c("All", "Gene-overlapping", "Intergenic", "Gene-overlapping vs Intergenic")])

# WGBS tail control vs amputated per copy (backs the sentence "does not change during blastema
# formation"): paired-by-copy deltas (amputated minus control), shares moving > 0.1 or > 0.2 in either
# direction. STAT TEST: two-sided paired Wilcoxon signed rank -> te_condition_contrast_wgbs_tail.tsv
cc_dt <- per_te[!is.na(beta_ctrl) & !is.na(beta_amp)]
cc_dt[, delta := beta_amp - beta_ctrl]
cond_all <- cc_dt[, .(class = "All", n = .N, mean_beta_ctrl = mean(beta_ctrl), mean_beta_amp = mean(beta_amp),
                      mean_delta = mean(delta), median_delta = median(delta),
                      pct_abs_delta_gt_0.1 = 100 * mean(abs(delta) > 0.1),
                      pct_gain_gt_0.1 = 100 * mean(delta > 0.1), pct_loss_gt_0.1 = 100 * mean(delta < -0.1),
                      pct_abs_delta_gt_0.2 = 100 * mean(abs(delta) > 0.2),
                      pct_gain_gt_0.2 = 100 * mean(delta > 0.2), pct_loss_gt_0.2 = 100 * mean(delta < -0.2),
                      wilcoxon_paired_P = wilcox.test(beta_amp, beta_ctrl, paired = TRUE)$p.value)]
cond_cls <- cc_dt[, .(n = .N, mean_beta_ctrl = mean(beta_ctrl), mean_beta_amp = mean(beta_amp),
                      mean_delta = mean(delta), median_delta = median(delta),
                      pct_abs_delta_gt_0.1 = 100 * mean(abs(delta) > 0.1),
                      pct_gain_gt_0.1 = 100 * mean(delta > 0.1), pct_loss_gt_0.1 = 100 * mean(delta < -0.1),
                      pct_abs_delta_gt_0.2 = 100 * mean(abs(delta) > 0.2),
                      pct_gain_gt_0.2 = 100 * mean(delta > 0.2), pct_loss_gt_0.2 = 100 * mean(delta < -0.2),
                      wilcoxon_paired_P = wilcox.test(beta_amp, beta_ctrl, paired = TRUE)$p.value),
                  by = .(class = as.character(class))]
cond_tab <- rbind(cond_all, cond_cls)
fwrite(cond_tab, file.path(DAT, "te_condition_contrast_wgbs_tail.tsv"), sep = "\t")
cat("  WGBS tail control vs amputated per copy:\n"); print(cond_tab)

# ---- [6] Session information ------------------------------------------------
# Package versions as run are written to sessionInfo_04_TEs.txt.
writeLines(capture.output(sessionInfo()), file.path(BATCH, "sessionInfo_04_TEs.txt"))
cat("[04_TEs] done\n")
