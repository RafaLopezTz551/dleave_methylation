#!/usr/bin/env Rscript
# ==============================================================================
# 08_motifs.R
# Purpose : UMRs and LMRs (MethylSeekR) and transcription factor motif enrichment (monaLisa, HOMER) at LMRs,
#           promoter classes, UMR promoters and DMRs.
# Paper   : Fig. 5, Fig. 10, Fig. S8, Fig. S16 (file by file in README.md).
# Input   : Tables and objects written by 01_genome_toolkit, 02_landscape, 03_promoters, 05_differential.
#           Cluster files: the 5 lines marked "cluster path" below.
# Output  : 08_motifs/data (tables), 08_motifs/objects (cached R objects), 08_motifs/figures/main and
#           figures/supplementary (only the figure files the manuscript includes).
# Run     : sbatch 08_motifs/jobs/08_motifs.slurm from the repository root; bash run_all.slurm runs all
#           steps in order.
# Needs   : R 4.4.1 with BiocParallel, Biostrings, BSgenome, bsseq, ComplexHeatmap, data.table,
#           GenomeInfoDb, GenomicRanges, ggplot2, ggrepel, IRanges, MethylSeekR, monaLisa,
#           SummarizedExperiment, svglite, TFBSTools, universalmotif. Versions as last run are in
#           software_versions/.
# ==============================================================================
# Sections
#   [0]   MethylSeekR LMR/UMR segmentation (cached)
#   [0a2] Takai-Jones CGI annotation + MethylSeekR calculateFDRs
#   [0b]  Enrichment stack, attached after the segmentation
#   [1]   JASPAR2024 animal PWMs + sequence-level ortholog filter
#   [2]   Sequence helpers
#   [3]   Per-LMR methylation change (amputated - control)
#   [4]   Bin LMRs by deltaMeth + monaLisa binned enrichment
#   [5]   Figure helpers + monaLisa LMR figures
#   [4b]  LMR bin QC + other LMR supplementary figures
#   [5b]  LMR / UMR genomic location (bar + pie)
#   [5c]  DMR overlap with LMRs / UMRs
#   [6a]  Weber promoter classifier (protein-coding genes only)
#   [6b]  Weber-class promoter motif enrichment (categorical monaLisa)
#   [6c]  LMR / UMR overlap with Weber promoter classes
#   [6e]  HOMER known-motif enrichment: UMR promoters, LMRs, DMRs
#   [6f]  Human Weber-class promoter run + cross-species comparison
#   [6g]  GC-matched genome-background check (not run)
#   [7]   DMR monaLisa run (not run)
#
# Method notes
#   Question: which TF motifs mark (i) LMRs along the gradient of methylation change after amputation,
#   (ii) promoters of the Weber CpG classes (slug and human), and (iii) UMR promoters, LMRs and DMRs
#   taken as region sets.
#   Seed: 20260426 (set.seed, plus RNGseed for the BiocParallel workers, see [0b]).
#   Chromosomes: chr1-31 and the mitochondrial scaffold are kept at every load. Mitochondrial CpGs are
#   additionally excluded from the segmentation (see [0]).
#   Coverage: the segmentation and the LMR analyses use CpGs with >= 10 reads in all 4 samples.
#   Caches in objects/ are reused only when they are newer than their inputs (see fresh_cache).
#   Tool split: monaLisa is used only for binned enrichment ([4] LMR gradient; [6b] and [6f] Weber
#   classes). HOMER is used for plain region-set enrichment ([6e]), following Guynes et al. 2024
#   (annelid) and the Amphimedon sponge methylome paper. DMRs are not run through monaLisa.
#   JASPAR2024 is read from a local sqlite file by path; no network access is needed.
#   External tools (HOMER, rsvg-convert) are called with system2, so the exact commands are in this
#   script. This script produces every object, table and figure of 08_motifs.
# ==============================================================================

set.seed(20260426)
# Only a minimal set of packages is attached here. The monaLisa/TFBSTools/BSgenome stack is attached
# in [0b], after the segmentation: attaching it first changes S4 dispatch and segmentUMRsLMRs then
# fails with "subscript out of bounds".
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(IRanges); library(Biostrings)
})
PIPE   <- Sys.getenv("METH_PIPE"); stopifnot("set METH_PIPE to the repository root" = nzchar(Sys.getenv("METH_PIPE")))
B01    <- file.path(PIPE, "01_genome_toolkit/objects"); B02 <- file.path(PIPE, "02_landscape/objects")
# Every cache below is reused only when it is newer than each input it was computed from (the PWM
# library from 01_genome_toolkit, the bsseq object from 02_landscape, the DMR table from
# 05_differential, the JASPAR sqlite). An older cache stops the run and asks to be deleted, so results
# computed from outdated inputs are never reused silently.
IN_BRIDGE <- file.path(PIPE, "01_genome_toolkit/data/jaspar_ortholog_bridge.tsv")
IN_BSSEQ  <- file.path(B02, "bsseq_cov5_chrmt.rds")
IN_DMRS   <- file.path(PIPE, "05_differential/data/dmrs_annotated.tsv")
fresh_cache <- function(path, inputs) {
  if (!file.exists(path)) return(FALSE)
  if (file.mtime(path) < max(file.mtime(inputs)))
    stop(sprintf("%s is OLDER than an upstream input (%s): delete it and rerun", basename(path),
                 paste(basename(inputs), collapse = ", ")), call. = FALSE)
  TRUE
}
B03D   <- file.path(PIPE, "03_promoters/data")  # not used: the Weber classes are recomputed in [6a]
BATCH  <- file.path(PIPE, "08_motifs")
OBJ <- file.path(BATCH, "objects"); DAT <- file.path(BATCH, "data")
FIGM <- file.path(BATCH, "figures/main"); FIGS <- file.path(BATCH, "figures/supplementary")
for (d in c(OBJ, DAT, FIGM, FIGS)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
unlink(list.files(FIGM, full.names = TRUE)); unlink(list.files(FIGS, full.names = TRUE))
keep_chr <- c(paste0("chr", 1:31), "HiC_scaffold_1563")  # chr1-31 + mitochondrial scaffold
# LMR coverage filter (following Burger et al. 2013): LMRs are CpG-poor, so every CpG that defines one
# must be well measured. CpGs need >= 10 reads in all 4 samples, a subset of the >= 5 reads CpG set of
# bsseq_cov5. The filter is applied to both the segmentation input [0] and the per-condition deltaMeth
# [3], so both use the same CpGs. cov10_keep() returns the row mask.
MINCOV <- 10L
cov10_keep <- function(bs) rowSums(as.matrix(getCoverage(bs, type = "Cov")) >= MINCOV) == ncol(bs)

# ---- [0] MethylSeekR LMR/UMR segmentation (cached) ---------------------------
# Segments the pooled tail methylome (all 4 samples) into UMRs and LMRs. Runs before the enrichment
# stack is attached ([0b]) because of the S4 dispatch problem described at the top. Segments are
# cached in objects/.
cat("[0] MethylSeekR LMR/UMR segmentation (before enrichment stack)\n")
suppressPackageStartupMessages({ library(MethylSeekR); library(bsseq) })
# getSeq method for the DNAStringSet genome, defined after MethylSeekR is loaded so that this
# strand-aware method, clamped to chromosome bounds, is the one used (MethylSeekR counts CpGs with it).
suppressMessages(setMethod("getSeq", "DNAStringSet", function(x, names, as.character = FALSE, ...) {
  gr <- names; chrs <- as.character(seqnames(gr))
  sl <- setNames(as.integer(width(x)), names(x))              # chromosome lengths
  a <- pmax(1L, as.integer(start(gr)))                        # clamp coordinates to chromosome bounds
  b <- pmin(as.integer(sl[chrs]), as.integer(end(gr)))        # so that edge segments do not overrun
  out <- DNAStringSet(mapply(function(ch, s, e)
           if (is.null(x[[ch]]) || e < s) DNAString("") else subseq(x[[ch]], s, e),
           chrs, a, b, SIMPLIFY = FALSE))
  st <- as.character(strand(gr)); if (any(st == "-")) out[st == "-"] <- reverseComplement(out[st == "-"])
  out
}))
genome  <- readRDS(file.path(B01, "genome_chrmt.rds"))
chr_len <- setNames(width(genome), names(genome))
# Gene models, used from [5b] on.
gff <- readRDS(file.path(B01, "gff_chrmt.rds")); gene_gr <- gff[gff$type == "gene"]
# Pooled methylome of the >= 10 reads CpGs, built once. It feeds the alpha-distribution (PMD) check,
# calculateFDRs ([0a2]) and, when no cache exists, the segmentation itself.
bs <- readRDS(file.path(B02, "bsseq_cov5_chrmt.rds"))
chrs <- as.character(GenomeInfoDb::seqnames(bs)); bs <- bs[chrs %in% keep_chr, ]
n0 <- nrow(bs); bs <- bs[cov10_keep(bs), ]                      # >= 10 reads in each of the 4 samples
cat(sprintf("  CpGs: %s -> %s after >=%dx-in-all-4 (%.1f%% kept)\n",
            format(n0, big.mark=","), format(nrow(bs), big.mark=","), MINCOV, 100*nrow(bs)/n0))
gr <- granges(bs)
M  <- as.matrix(getCoverage(bs, type = "M")); Cv <- as.matrix(getCoverage(bs, type = "Cov"))
meth <- rowSums(M); cov <- rowSums(Cv)                         # pool all 4 samples (bulk tail)
sl <- chr_len[keep_chr]
# Mitochondrial CpGs are excluded from the segmentation only. They are deeply covered (>200x) and
# ~0.3-3.9% methylated, so they would produce organelle "UMR/LMR" segments that contaminate the LMR
# deltaMeth bins and the HOMER LMR run. The mitochondrial scaffold stays in the descriptive figures
# of 02_landscape.
nuc  <- as.character(seqnames(gr)) != "HiC_scaffold_1563"
m <- GRanges(as.character(seqnames(gr))[nuc],
             IRanges(start(gr)[nuc], start(gr)[nuc]), T = cov[nuc], M = meth[nuc])
GenomeInfoDb::seqlevels(m) <- keep_chr; GenomeInfoDb::seqlengths(m) <- sl

# PMD check required by MethylSeekR (Burger et al. 2013) before segmenting: a unimodal alpha
# distribution means no PMDs, which allows segmentUMRsLMRs to run without the PMDs argument. This is
# a method QC plot, not a figure; it is written to objects/.
alpha_qc <- file.path(OBJ, "qc_alpha_distribution_pmd_check.pdf")
pdf(alpha_qc, width = 6, height = 5)
try(MethylSeekR::plotAlphaDistributionOneChr(m = m, chr.sel = "chr1", num.cores = 1)); dev.off()
cat("  PMD alpha check written to objects/qc_alpha_distribution_pmd_check.pdf (QC, not a figure)\n")

# Segmentation (cached; the expensive step). The PMDs argument is omitted because the alpha check
# shows a unimodal methylome. nCpG.cutoff = 3 is a tested choice: the calculateFDRs grid in [0a2]
# returns FDR > 100% everywhere, so the vertebrate FDR calibration is uninformative here. The UMR
# versus LMR split is MethylSeekR's fixed 30-CpG rule and cannot be tuned.
seg_cache <- file.path(OBJ, "methylseekr_segments_cov10_chrmt_gr.rds")  # coverage filter is in the file name
if (fresh_cache(seg_cache, IN_BSSEQ)) {
  seg <- readRDS(seg_cache); cat("  reuse cached MethylSeekR segments\n")
} else {
  # segmentUMRsLMRs draws a QC smoothScatter at the end, so it is given a PDF file to draw into.
  seg_pdf <- file.path(OBJ, "methylseekr_segmentation_qc.pdf")
  seg <- segmentUMRsLMRs(m = m, meth.cutoff = 0.5, nCpG.cutoff = 3L,
                         myGenomeSeq = genome, seqLengths = sl, num.cores = 1, pdfFilename = seg_pdf)
  saveRDS(seg, seg_cache)
  # The TSV is built from explicit atomic columns: as.data.frame(seg) carries a non-atomic metadata
  # column that makes fwrite fail with "dimnames[[2]] subscript out of bounds". The TSV is refreshed
  # only when the cache is rebuilt: delete seg_cache to regenerate both.
  fwrite(data.table(chr = as.character(seqnames(seg)), start = start(seg), end = end(seg),
                    width = width(seg), type = as.character(seg$type),
                    nCG = seg$nCG, nCG_segmentation = seg$nCG.segmentation,
                    T = seg$T, M = seg$M, pmeth = seg$pmeth, median_meth = seg$median.meth),
         file.path(DAT, "methylseekr_segments.tsv"), sep = "\t")
}
lmr_gr0 <- seg[seg$type == "LMR"]
cat(sprintf("  segments: %d (LMR %d, UMR %d)\n",
            length(seg), sum(seg$type == "LMR"), sum(seg$type == "UMR")))

# ---- [0a2] Takai-Jones CGI annotation + MethylSeekR calculateFDRs ------------
# CpG islands (CGIs) are computed here from the 01_genome_toolkit genome. Stringent Takai & Jones 2002
# thresholds (GC >= 55%, observed/expected CpG >= 0.65, length >= 500 bp; designed to exclude
# repeats). Vectorised 200-bp window scan with cumulative sums; runs of passing windows form islands;
# islands less than 100 bp apart are merged and re-tested over the whole island (the standard
# vectorised form of the original 1-bp trimming).
cat("[0a2] Takai-Jones CGI annotation + calculateFDRs\n")
TE_TJ <- "/mnt/data/alfredvar/30-Genoma/32-Repeats/age_of_transposons/collapsed_te_age_data.tsv"  # cluster path: edit to run elsewhere
W_CGI <- 200L; GC_MIN <- 0.55; OE_MIN <- 0.65; LEN_MIN <- 500L; GAP_MAX <- 100L
cgi_rds <- file.path(OBJ, "cgi_takai_jones_chrmt.rds")
if (file.exists(cgi_rds)) {
  cgi_dt <- readRDS(cgi_rds)
} else {
  scan_chr_tj <- function(seqv, ch) {
    L <- length(seqv)
    if (L < W_CGI) return(data.table())
    s <- chartr("acgtn", "ACGTN", as.character(seqv))
    v <- charToRaw(s); rm(s)
    isC <- v == charToRaw("C"); isG <- v == charToRaw("G")
    cg  <- isC[-L] & isG[-1]
    cC  <- c(0, cumsum(isC)); cG <- c(0, cumsum(isG)); cCG <- c(0, cumsum(cg))
    rm(v, isC, isG, cg)
    n   <- L - W_CGI + 1L
    nC  <- cC[(W_CGI + 1):(L + 1)] - cC[1:n]
    nG  <- cG[(W_CGI + 1):(L + 1)] - cG[1:n]
    nCG <- cCG[W_CGI:L] - cCG[1:n]
    gc_ok <- (nC + nG) / W_CGI >= GC_MIN
    oe    <- ifelse(nC * nG > 0, nCG * W_CGI / (nC * nG), 0)
    pass  <- gc_ok & oe >= OE_MIN
    rm(nC, nG, nCG, gc_ok, oe)
    if (!any(pass)) return(data.table())
    r <- rle(pass)
    ends_i <- cumsum(r$lengths); starts_i <- ends_i - r$lengths + 1L
    isl <- data.table(start = starts_i[r$values], end = ends_i[r$values] + W_CGI - 1L)
    # data.table::shift is namespaced: IRanges is attached after data.table, so a bare shift() would
    # dispatch to IRanges::shift, which has no fill argument.
    isl[, gap := start - data.table::shift(end, fill = -1e9L)]
    isl[, grp := cumsum(gap >= GAP_MAX)]
    isl <- isl[, .(start = min(start), end = max(end)), by = grp][, grp := NULL][]
    isl[, len := end - start + 1L]
    isl[, nC  := cC[end + 1L] - cC[start]]
    isl[, nG  := cG[end + 1L] - cG[start]]
    isl[, nCG := cCG[end] - cCG[start]]          # dinucleotide starts in [start, end-1]
    isl[, gc  := (nC + nG) / len]
    isl[, oe  := ifelse(nC * nG > 0, nCG * len / (nC * nG), 0)]
    isl <- isl[len >= LEN_MIN & gc >= GC_MIN & oe >= OE_MIN]
    if (nrow(isl)) isl[, chr := ch]
    isl
  }
  cgi_dt <- rbindlist(lapply(names(genome), function(ch) scan_chr_tj(genome[[ch]], ch)),
                      fill = TRUE)
  setcolorder(cgi_dt, c("chr", "start", "end", "len", "gc", "oe", "nCG"))
  saveRDS(cgi_dt, cgi_rds)
}
cgi_dt[, .(chr, start = start - 1L, end,                    # BED: 0-based half-open
           name = sprintf("CGI_%05d", .I), score = 0L, strand = ".")] |>
  fwrite(file.path(DAT, "cgi_takai_jones.bed"), sep = "\t", col.names = FALSE)
fwrite(cgi_dt, file.path(DAT, "cgi_takai_jones.tsv"), sep = "\t")

# Repeat overlap check (the stringent thresholds were designed to exclude repeats).
te_tj  <- fread(TE_TJ)[chrom %in% unique(cgi_dt$chr)]
te_gr  <- reduce(GRanges(te_tj$chrom, IRanges(te_tj$start, te_tj$end)))
cgi_gr <- GRanges(cgi_dt$chr, IRanges(cgi_dt$start, cgi_dt$end))
ov_bp  <- sum(width(GenomicRanges::intersect(cgi_gr, te_gr, ignore.strand = TRUE)))
data.table(n_cgi = nrow(cgi_dt), total_bp = sum(cgi_dt$len),
           pct_genome = 100 * sum(cgi_dt$len) / sum(as.numeric(width(genome))),
           median_len = median(cgi_dt$len),
           n_mito = sum(cgi_dt$chr == "HiC_scaffold_1563"),
           pct_cgi_bp_in_te = 100 * ov_bp / sum(cgi_dt$len)) |>
  fwrite(file.path(DAT, "cgi_summary.tsv"), sep = "\t")
cat(sprintf("  %s CGIs, %.1f Mb (%.2f%% of genome), median %d bp, %.1f%% bp in TEs\n",
            format(nrow(cgi_dt), big.mark = ","), sum(cgi_dt$len) / 1e6,
            100 * sum(cgi_dt$len) / sum(as.numeric(width(genome))),
            as.integer(median(cgi_dt$len)), 100 * ov_bp / sum(cgi_dt$len)))

# calculateFDRs against the CGI mask, on the same pooled methylome `m`. The manuscript quotes this
# grid (FDR > 100% at every cutoff combination, hence nCpG.cutoff = 3 kept as a tested choice); see
# the note on the log line below.
GenomeInfoDb::seqlevels(cgi_gr) <- keep_chr
GenomeInfoDb::seqlengths(cgi_gr) <- sl
ncpu_tj <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
fdr_tj <- calculateFDRs(m = m, CGIs = cgi_gr, num.cores = ncpu_tj,
                        pdfFilename = file.path(OBJ, "qc_methylseekr_fdr_grid.pdf"))
fdr_dt <- as.data.table(as.table(fdr_tj$FDRs))
setnames(fdr_dt, c("meth_cutoff", "n_cpg", "fdr_pct"))
fwrite(fdr_dt, file.path(DAT, "methylseekr_fdr_table.tsv"), sep = "\t")
# Note: "(>100% everywhere)" in the log line is fixed text; only the minimum FDR is computed. Check
# the printed minimum (and the TSV) before quoting the statement.
cat(sprintf("  calculateFDRs: min FDR %.0f%% (>100%% everywhere) -> nCpG.cutoff = 3 retained\n",
            min(fdr_dt$fdr_pct, na.rm = TRUE)))
rm(te_tj, te_gr, ov_bp, fdr_tj)

# ---- [0b] Enrichment stack, attached after the segmentation ------------------
suppressPackageStartupMessages({
  library(TFBSTools); library(monaLisa)               # PWMs read from the sqlite by path
  library(SummarizedExperiment); library(BiocParallel); library(BSgenome)
})
ncpu <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
# RNGseed is required whenever calcBinnedMotifEnrR runs with background = "genome": it samples
# background sequences, and the set.seed at the top of the script does not reach BiocParallel workers.
# All runs in this script use background = "otherBins" (no sampling). The seed is still set on both
# branches so that a genome-background run would be deterministic.
BPP  <- if (ncpu > 1) MulticoreParam(workers = min(ncpu, 8), RNGseed = 20260426L) else SerialParam(RNGseed = 20260426L)

# ---- [1] JASPAR2024 animal PWMs + sequence-level ortholog filter -------------
# All CORE motifs of the 4 JASPAR animal taxa (mollusks are not a JASPAR group), keeping only motifs
# whose TF has a D. laeve ortholog established by sequence. TF names are not used for matching: a
# name match inherits annotation naming artefacts, misses orthologs annotated under other symbols and
# assigns loci that were never verified.
# Ortholog chain (built in 01_genome_toolkit): JASPAR MATRIX_PROTEIN -> UniProt canonical sequence ->
# DIAMOND homology search against the EviAnn proteome (isoforms collapsed to locus) -> Pfam DBD check
# on both sides (hmmscan --cut_ga, the domain expected for the TF class) -> Cis-BP per-family DBD
# identity threshold (no reciprocal best hit required).
# No flat identity cutoff is used: DBD divergence depends on the family (median 98.6% for TEA versus
# 39.6% for IRF), so a single threshold would confuse divergence with non-orthology.
# Per-pair evidence: 01_genome_toolkit/data/motif_to_dlaeve.tsv.
cat("[1] JASPAR2024, 4 animal taxa + SEQUENCE-level ortholog filter\n")
JASPAR_SQLITE <- "/mnt/data/alfredvar/rlopezt/meth_paper/tools/jaspar/JASPAR2024.sqlite"  # cluster path: edit to run elsewhere
stopifnot(file.exists(JASPAR_SQLITE))
pwms <- getMatrixSet(JASPAR_SQLITE, opts = list(matrixtype = "PWM",
          tax_group = c("vertebrates", "insects", "nematodes", "urochordates")))
cat(sprintf("  %d JASPAR2024 animal PWMs (before ortholog filter)\n", length(pwms)))

# The ortholog table is built by 01_genome_toolkit, which runs before this step. It is read here and
# never rebuilt; the stopifnot ensures that there is no silent fallback to another motif set.
SEQ_BRIDGE <- file.path(PIPE, "01_genome_toolkit", "data", "jaspar_ortholog_bridge.tsv")
stopifnot(file.exists(SEQ_BRIDGE))
seqb <- fread(SEQ_BRIDGE, sep = "\t")
pwms_all     <- pwms                                    # keep the full animal set
tf_names_all <- vapply(pwms_all, name, character(1))
mids_all     <- vapply(pwms_all, ID,   character(1))
# Every motif in the PWM set must be present in the ortholog table; a missing motif would otherwise
# be dropped by the filter without any message.
stopifnot(all(mids_all %in% seqb$motif_id))
setkey(seqb, motif_id)
keep <- seqb[.(mids_all)]$has_ortholog %in% c(TRUE, "TRUE")
# The ortholog table, restricted to the motifs loaded here, is also written to data/.
fwrite(seqb[.(mids_all)], file.path(DAT, "jaspar_ortholog_bridge.tsv"), sep = "\t")
pwms     <- pwms_all[keep]
tf_names <- tf_names_all[keep]
cat(sprintf("  %d PWMs kept (TF has a SEQUENCE-verified D. laeve ortholog)\n", length(pwms)))
stopifnot(length(pwms) >= 20)

# Convert the ortholog-filtered PWMs to a HOMER known-motif library so that HOMER ([6e]) scores the
# same motif set as monaLisa. HOMER's built-in "-mset vertebrates" library has no ortholog filter and
# is not appropriate for an invertebrate.
suppressPackageStartupMessages(library(universalmotif))
homer_motifs <- file.path(OBJ, "jaspar_ortholog_homer.motif")
homer_mots <- convert_motifs(pwms)

# HOMER threshold pitfall: write_homer() computes each motif's detection threshold in log2 units, but
# HOMER scores in natural log, so the default threshold is 1/ln(2) too large. Nothing passes it and
# HOMER reports 0 hits in target and background for every motif, which reads as a clean null result
# instead of a failed run. Thresholds are therefore computed here in natural-log units (0.8 x the
# best possible score) and written as absolute values.
homer_thr <- vapply(homer_mots, function(m) {
  ppm <- convert_type(m, "PPM")["motif"]              # 4 x L matrix of probabilities
  0.8 * sum(log(pmax(apply(ppm, 2, max), 1e-3) / 0.25))   # vs HOMER's uniform 0.25 background
}, numeric(1))
write_homer(homer_mots, homer_motifs, overwrite = TRUE,
            threshold = homer_thr, threshold.type = "logodds.abs")
cat(sprintf("  wrote %d ortholog-filtered motifs to HOMER format (%s); threshold %.1f-%.1f (natural log)\n",
            length(pwms), basename(homer_motifs), min(homer_thr), max(homer_thr)))

# ---- [2] Sequence helpers ----------------------------------------------------
# prep_gr: resize each region to a common width (>= 200 bp) centred on its midpoint and trimmed to
# the chromosome. This avoids a length bias between bins (monaLisa vignette 4.4).
# get_seqs: extract the unstranded sequences from the DNAStringSet genome.
prep_gr <- function(gr, w = NULL) {
  gr <- gr[as.character(seqnames(gr)) %in% keep_chr]
  seqlevels(gr) <- keep_chr; seqlengths(gr) <- chr_len[keep_chr]
  if (is.null(w)) w <- as.integer(median(width(gr)))
  gr <- trim(resize(gr, width = max(w, 200L), fix = "center"))
  gr[width(gr) >= 100]
}
get_seqs <- function(gr, prefix = "LMR") {
  out <- DNAStringSet(rep("", length(gr)))
  for (ch in intersect(keep_chr, as.character(unique(seqnames(gr))))) {
    idx <- which(as.character(seqnames(gr)) == ch)
    out[idx] <- DNAStringSet(Views(genome[[ch]], start = start(gr)[idx], end = end(gr)[idx]))
  }
  names(out) <- sprintf("%s_%05d", prefix, seq_along(out)); out
}

# ---- [3] Per-LMR methylation change (amputated - control) --------------------
# LMRs were segmented on pooled methylation ([0]). Here each LMR is quantified separately in control
# (C1, C2) and amputated (A1, A2) samples. Sign convention: deltaMeth = amputated - control.
# Uses the same >= 10 reads CpG set as the segmentation. Writes data/lmr_methylation_change.tsv.
cat("[3] per-LMR methylation change (Amp - Ctrl)\n")
bs <- readRDS(file.path(B02, "bsseq_cov5_chrmt.rds"))
bchr <- as.character(GenomeInfoDb::seqnames(bs)); bs <- bs[bchr %in% keep_chr, ]
bs <- bs[cov10_keep(bs), ]                             # same >= 10 reads CpG set as the segmentation [0]
cpg <- granges(bs)
Mm <- as.matrix(getCoverage(bs, type = "M")); Cc <- as.matrix(getCoverage(bs, type = "Cov"))
isA <- grepl("^A", sampleNames(bs))                    # A1, A2 amputated; C1, C2 control
mc <- rowSums(Mm[, !isA, drop = FALSE]); cc <- rowSums(Cc[, !isA, drop = FALSE])
ma <- rowSums(Mm[,  isA, drop = FALSE]); ca <- rowSums(Cc[,  isA, drop = FALSE])
ov <- findOverlaps(cpg, lmr_gr0); q <- queryHits(ov); s <- subjectHits(ov)
pl <- data.table(lmr = s, mc = mc[q], cc = cc[q], ma = ma[q], ca = ca[q])
pl <- pl[, .(beta_ctrl = sum(mc)/pmax(sum(cc), 1), beta_amp = sum(ma)/pmax(sum(ca), 1),
             ncpg = .N, cov_per_cpg = (sum(cc) + sum(ca)) / .N),   # pooled depth per CpG, for the [4b] bin QC
         by = lmr][ncpg >= 3]                           # at least 3 CpGs to trust the change
pl[, delta := beta_amp - beta_ctrl]
lmr_use <- lmr_gr0[pl$lmr]; mcols(lmr_use) <- NULL
lmr_use$beta_ctrl <- pl$beta_ctrl; lmr_use$beta_amp <- pl$beta_amp
lmr_use$delta <- pl$delta; lmr_use$ncpg <- pl$ncpg
lmr_use$cov_per_cpg <- pl$cov_per_cpg; lmr_use$width_bp <- width(lmr_use)  # original width, for [4b]
cat(sprintf("  %d LMRs (>=3 CpGs); deltaMeth %.3f .. %.3f (median %.3f)\n",
            length(lmr_use), min(pl$delta), max(pl$delta), median(pl$delta)))
fwrite(as.data.frame(lmr_use), file.path(DAT, "lmr_methylation_change.tsv"), sep = "\t")

# ---- [4] Bin LMRs by deltaMeth + monaLisa binned enrichment ------------------
# Equal-size bins along the deltaMeth gradient (monaLisa vignette 4), background = "otherBins"
# (CpG/GC adjusted): which motifs mark LMRs that gain or lose methylation after amputation.
# The continuous deltaMeth gradient is analysed with bins; monaLisa's binary mode (unchanged versus
# strong gainers) is not used. Writes data/lmr_motif_enrichment.tsv; the heatmap is drawn in [5].
cat("[4] bin LMRs by deltaMeth + calcBinnedMotifEnrR\n")
lmr_p   <- prep_gr(lmr_use)                             # common width, trimmed to the chromosome
lmrseqs <- get_seqs(lmr_p, "LMR")
nEl  <- max(100L, as.integer(length(lmr_p) / 7L))       # about 7 equal-size bins, >= 100 LMRs each
bins <- bin(x = lmr_p$delta, binmode = "equalN", nElement = nEl)
cat("  bins along the methylation-change gradient:\n"); print(table(bins))
# The cache file name carries the coverage filter but not the PWM library; fresh_cache() stops the
# run when the cache is older than the ortholog table or the bsseq object.
se_rds <- file.path(OBJ, "lmr_deltameth_cov10_chrmt_se.rds")  # coverage filter is in the file name
if (fresh_cache(se_rds, c(IN_BRIDGE, IN_BSSEQ))) { se <- readRDS(se_rds); cat("  reuse cached SE\n") } else {
  se <- calcBinnedMotifEnrR(seqs = lmrseqs, bins = bins, pwmL = pwms,
                            background = "otherBins", BPPARAM = BPP, verbose = FALSE)
  saveRDS(se, se_rds)
}
enr_dt <- as.data.table(assay(se, "log2enr")); setnames(enr_dt, paste0("log2enr.", colnames(se)))
enr_dt[, `:=`(motif = rownames(se), tf = rowData(se)$motif.name)]
fwrite(enr_dt, file.path(DAT, "lmr_motif_enrichment.tsv"), sep = "\t")

# ---- [5] Figure helpers + monaLisa LMR figures -------------------------------
# save_plot writes each figure as .pdf, .png and .svg. The helpers are also used by later sections.
# The two figures written in this section (fig8_lmr_motif_enrichment, figS8_lmr_bin_density) follow
# the helpers. Not reported in the paper.
cat("[5] figures\n")
suppressPackageStartupMessages({ library(ComplexHeatmap); library(grid) })
# Figure files of this step that the manuscript includes. The save functions write only these;
# plots built for other figures are not written.
PAPER_FIGURES <- c("figS8_promoter_weber_motif_enrichment", "fig8_umr_promoter_homer_motifs",
                   "figS8_lmr_umr_region_pie", "figS8_human_promoter_weber_motif_enrichment",
                   "figS8_hcp_motif_human_vs_dlaeve", "figS8_promoter_weber_gc")
save_plot <- function(dir, name, draw, w = 7, h = 9) {
  if (!(name %in% PAPER_FIGURES)) return(invisible(NULL))   # not in the manuscript: not written
  # cairo_pdf rather than pdf(): base pdf() does not render the Δ glyph correctly
  grDevices::cairo_pdf(file.path(dir, paste0(name, ".pdf")), width = w, height = h); try(draw()); dev.off()
  png(file.path(dir, paste0(name, ".png")), width = w, height = h, units = "in", res = 150); try(draw()); dev.off()
  svglite::svglite(file.path(dir, paste0(name, ".svg")), width = w, height = h); try(draw()); dev.off()
  cat("  saved", name, "\n")
}
show_obj <- function(p) { if (inherits(p, c("Heatmap", "HeatmapList"))) ComplexHeatmap::draw(p)
  else if (!is.null(p) && inherits(p, "gg")) print(p) else invisible(NULL) }
# theme_pub: ggplot theme matching 01_genome_toolkit; used by the bin QC figure in [4b].
theme_pub <- function() {
  ggplot2::theme_classic(base_size = 9, base_family = "sans") +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 10, face = "bold"),
                   plot.subtitle = ggplot2::element_text(size = 8, colour = "grey30"),
                   legend.title = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_line(linewidth = 0.25, colour = "grey90"))
}
# pick_sig: up to 80 significant motifs (FDR < 0.05 in any bin); if fewer than 2 are significant, the
# 25 motifs with the smallest adjusted P instead.
pick_sig <- function(se_) {
  pj <- assay(se_, "negLog10Padj")
  sg <- which(apply(abs(pj), 1, function(x) max(x, 0, na.rm = TRUE)) > -log10(0.05))
  if (length(sg) < 2) sg <- order(apply(pj, 1, max, na.rm = TRUE), decreasing = TRUE)[seq_len(min(25, nrow(se_)))]
  if (length(sg) > 80) sg <- sg[order(apply(pj[sg, , drop = FALSE], 1, max, na.rm = TRUE), decreasing = TRUE)][1:80]
  se_[sg, ]
}
# top_n_sig: cap a promoter heatmap at the N most significant rows so that the sequence logos stay
# readable. N = 10. Used only by the two Weber-class figures; the LMR gradient heatmap is not capped.
TOP_PROMOTER <- 10L
top_n_sig <- function(se_, n = TOP_PROMOTER) {
  if (nrow(se_) <= n) return(se_)
  best <- apply(assay(se_, "negLog10Padj"), 1, max, na.rm = TRUE)
  se_[order(best, decreasing = TRUE)[seq_len(n)], ]
}
# wrap_title: wrap a long title onto lines of at most `width` characters so that ComplexHeatmap's
# centred column_title does not overflow the heatmap body and get clipped on the left.
wrap_title <- function(s, width = 46) paste(strwrap(s, width = width), collapse = "\n")

# draw_motif_hm: monaLisa enrichment heatmap with a bold title naming the sequence set.
# plotMotifHeatmaps has no title argument, hence doPlot = FALSE followed by draw(column_title = ).
# show_motif_GC = TRUE on every heatmap (monaLisa vignette 4.4): the reader can check whether
# enriched motifs merely match the GC content of a skewed bin. This is the case to check for the
# Weber classes, where HCP is high-GC by definition.
# Column labels (Weber-class figures only): plotMotifHeatmaps never shows column names, so after
# draw() the bin names are written with ComplexHeatmap::decorate_heatmap_body().
draw_motif_hm <- function(se_t, title, cluster = TRUE, dendro = FALSE, col_labels = FALSE) {
  # col_labels: FALSE = none; TRUE or "bottom" = class names under each heatmap body; "top" = class
  # names written inside monaLisa's top bin-colour bar, white on dark fills and black on light ones.
  # Labels follow column_order() of the drawn object, i.e. the order monaLisa plotted, so they cannot
  # drift from the data.
  pos <- if (isTRUE(col_labels)) "bottom" else if (identical(col_labels, FALSE)) "none" else as.character(col_labels)
  ms <- max(2, ceiling(max(assay(se_t, "negLog10Padj"), na.rm = TRUE)))
  hl <- plotMotifHeatmaps(x = se_t, which.plots = c("log2enr", "negLog10Padj"), width = 1.6,
                          cluster = cluster, show_dendrogram = dendro, show_seqlogo = TRUE,
                          show_motif_GC = TRUE,
                          maxEnr = 2, maxSig = ms, width.seqlogo = 1.2, doPlot = FALSE)
  ht <- ComplexHeatmap::draw(Reduce(`+`, hl), column_title = wrap_title(title),
                       column_title_gp = grid::gpar(fontface = "bold", fontsize = 11),
                       padding = grid::unit(c(if (pos == "bottom") 8 else 2, 10, 4, 10), "mm"))
  if (pos != "none") {
    co <- ComplexHeatmap::column_order(ht)
    if (!is.list(co)) co <- setNames(list(co), names(ht@ht_list)[1])
    for (nm in names(co)) {
      if (length(co[[nm]]) != ncol(se_t)) next      # skip the 1-column motif %GC strip
      labs_ <- colnames(se_t)[co[[nm]]]; k <- length(labs_)
      ta <- ht@ht_list[[nm]]@top_annotation
      if (pos == "top" && !is.null(ta)) {
        fill <- tryCatch({ cm <- ta@anno_list[[1]]@color_mapping; unname(cm@colors[match(labs_, cm@levels)]) },
                         error = function(e) rep(NA_character_, k))
        fill[is.na(fill)] <- "white"
        rgbm <- grDevices::col2rgb(fill) / 255
        tcol <- ifelse(0.299 * rgbm[1, ] + 0.587 * rgbm[2, ] + 0.114 * rgbm[3, ] < 0.5, "white", "black")
        ymid <- grid::unit(1, "npc") + ComplexHeatmap::ht_opt("COLUMN_ANNO_PADDING") + ta@height * 0.5
        ComplexHeatmap::decorate_heatmap_body(nm, {
          grid::grid.text(labs_, x = grid::unit((seq_len(k) - 0.5) / k, "npc"), y = ymid,
                          just = "centre", gp = grid::gpar(fontsize = 8.5, fontface = "bold", col = tcol))
        })
      } else {
        ComplexHeatmap::decorate_heatmap_body(nm, {
          grid::grid.text(labs_, x = grid::unit((seq_len(k) - 0.5) / k, "npc"), y = grid::unit(-1.5, "mm"),
                          just = "top", gp = grid::gpar(fontsize = 9, fontface = "bold"))
        })
      }
    }
  }
  invisible(ht)
}

# Motif bookkeeping helpers.
# label_ids: label every heatmap row with the JASPAR matrix ID as well as the TF name. JASPAR has
#   several matrices per TF (TFAP2A has 3, with a 4-fold difference in expected CpG), so rows labelled
#   by name only are ambiguous and can legitimately disagree in sign.
# collapse_similar: merge near-identical PWMs by similarity clustering and label the row "xN".
#   Not called in this script (the promoter heatmaps use dedupe_by_tf).
# motif_comp: per-PWM composition (expected CpG, GC, length). Not called in this script.
label_ids <- function(se_) {
  nm <- paste0(rowData(se_)$motif.name, " (", rownames(se_), ")")
  if (!is.null(rowData(se_)$n_similar)) nm <- ifelse(rowData(se_)$n_similar > 1,
    sprintf("%s x%d", nm, rowData(se_)$n_similar), nm)
  rowData(se_)$motif.name <- nm; se_
}
collapse_similar <- function(se_, cutoff = 0.95) {
  if (nrow(se_) < 3) return(se_)
  SMx <- tryCatch(monaLisa::motifSimilarity(rowData(se_)$motif.pfm, BPPARAM = BPP),
                  error = function(e) NULL)
  if (is.null(SMx)) return(se_)
  cl   <- cutree(hclust(as.dist(1 - SMx), method = "average"), h = 1 - cutoff)
  best <- apply(assay(se_, "negLog10Padj"), 1, max, na.rm = TRUE)   # cluster representative
  keep <- sort(vapply(split(seq_len(nrow(se_)), cl), function(i) i[which.max(best[i])], integer(1)))
  out  <- se_[keep, ]
  rowData(out)$n_similar <- as.integer(table(cl)[as.character(cl[keep])])
  cat(sprintf("  motif redundancy: %d rows -> %d after collapsing at similarity %.2f\n",
              nrow(se_), nrow(out), cutoff))
  out
}
# dedupe_by_tf: one matrix per TF name (the most significant), used for the promoter heatmaps. No TF
# appears twice, while TFAP2A and TFAP2B are both shown when both are enriched. Unlike
# collapse_similar, it never merges distinct TFs that share a PWM.
dedupe_by_tf <- function(se_) {
  if (nrow(se_) < 2) return(se_)
  nm   <- rowData(se_)$motif.name
  best <- apply(assay(se_, "negLog10Padj"), 1, max, na.rm = TRUE)
  keep <- sort(vapply(split(seq_len(nrow(se_)), nm), function(i) i[which.max(best[i])], integer(1)))
  cat(sprintf("  TF dedupe: %d matrices -> %d TFs (one matrix per TF name)\n", nrow(se_), length(keep)))
  se_[keep, ]
}
motif_comp <- function(se_) {                     # expected CpG, GC and length per PWM (not called)
  pfmL <- rowData(se_)$motif.pfm
  rbindlist(lapply(seq_along(pfmL), function(i) {
    m <- TFBSTools::Matrix(pfmL[[i]]); p <- sweep(m, 2, pmax(colSums(m), 1), "/")
    L <- ncol(p)
    data.table(motif = rownames(se_)[i], tf = rowData(se_)$motif.name[i],
               exp_cpg = if (L > 1) sum(p["C", 1:(L-1)] * p["G", 2:L]) else 0,
               gc = mean(p["C", ] + p["G", ]), len = L)
  }))
}

# fig8_lmr_motif_enrichment: LMR enrichment heatmap with sequence logos, rows clustered by motif
# similarity.
seSel <- pick_sig(se); hh <- max(6, 0.16 * nrow(seSel) + 2)
SM  <- tryCatch(monaLisa::motifSimilarity(rowData(seSel)$motif.pfm, BPPARAM = BPP), error = function(e) NULL)
hcl <- if (!is.null(SM) && nrow(seSel) >= 3) hclust(as.dist(1 - SM), method = "average") else TRUE
save_plot(FIGM, "fig8_lmr_motif_enrichment",
          function() draw_motif_hm(label_ids(seSel), "LMR sequences — TF motifs across the methylation-change gradient",
                                   cluster = hcl, dendro = !isTRUE(hcl)), w = 8.6, h = hh * 0.8)
          # w = 8.6 leaves room for long heterodimer row names (ELK1::HOXA1) and the legend titles

# figS8_lmr_bin_density: LMRs per deltaMeth bin. xlab must be given: plotBinDensity defaults it to
# deparse(substitute(x)), which would print "lmr_p$delta" on the axis.
save_plot(FIGS, "figS8_lmr_bin_density",
          function() plotBinDensity(lmr_p$delta, bins,
                                    xlab = "Methylation change (amputated - control)",
                                    main = "LMRs per ΔMeth bin"),
          w = 7, h = 5)
# ---- [4b] LMR bin QC + other LMR supplementary figures -----------------------
# Are the extreme deltaMeth bins simply the noisiest LMRs? If the outer bins held the LMRs with the
# fewest CpGs or the lowest coverage, the central-bin motif peak of fig8_lmr_motif_enrichment could
# be a coverage artefact. Figures of this section: figS8_lmr_bin_qc, figS8_lmr_bindiag_GC,
# figS8_lmr_bindiag_dinuc, figS8_lmr_full_enrichment, figS8_lmr_overview. Not reported in the paper.
# Per bin: n, median width, CpGs, pooled coverage per CpG, control beta, GC. Kruskal-Wallis across
# the seven bins, and Mann-Whitney U with a rank-biserial effect size for each extreme bin against
# the two central bins (3 + 4), where enrichment peaks.
cat("[4b] LMR bin QC\n")
library(ggplot2)
gcf <- as.numeric(letterFrequency(lmrseqs, "GC", as.prob = TRUE))
qc <- data.table(bin = as.integer(bins), width = lmr_p$width_bp, ncpg = lmr_p$ncpg,
                 cov_per_cpg = lmr_p$cov_per_cpg, beta_ctrl = lmr_p$beta_ctrl, gc = 100 * gcf)
metrics <- c(width = "Width (bp)", ncpg = "CpGs per LMR", cov_per_cpg = "Pooled coverage per CpG",
             beta_ctrl = "Control methylation", gc = "GC (%)")
qc_sum <- qc[, c(list(n = .N), lapply(.SD, median)), by = bin, .SDcols = names(metrics)][order(bin)]
fwrite(qc_sum, file.path(DAT, "lmr_bin_qc.tsv"), sep = "\t"); print(qc_sum)
# Is the size of the methylation change itself tied to LMR composition? Spearman correlation of
# |delta| with each metric over all binned LMRs (a monotone confound would show here directly).
qc[, abs_delta := abs(lmr_p$delta)]
qc_rho <- rbindlist(lapply(names(metrics), function(m) {
  # STAT TEST: Spearman rank correlation of |deltaMeth| with the LMR metric, all binned LMRs
  ct <- suppressWarnings(cor.test(qc$abs_delta, qc[[m]], method = "spearman"))
  data.table(metric = m, n = nrow(qc), spearman_rho = unname(ct$estimate), p = ct$p.value)
}))
fwrite(qc_rho, file.path(DAT, "lmr_delta_vs_composition.tsv"), sep = "\t"); print(qc_rho)
rbis <- function(x, y) {                                   # Mann-Whitney U + rank-biserial r = 2U/(n1 n2) - 1
  # Sign convention: r > 0 means that the first group (the extreme bin) has larger values than the
  # central bins (same convention as 02_landscape and 04_TEs).
  w <- suppressWarnings(wilcox.test(x, y)); c(p = w$p.value, r = 2 * unname(w$statistic) / (length(x) * length(y)) - 1)
}
nb <- max(qc$bin); central <- qc$bin %in% c(3L, 4L)
qc_test <- rbindlist(lapply(names(metrics), function(m) {
  # STAT TEST: Kruskal-Wallis across bins; two-sided Mann-Whitney U (rank-biserial r), bin 1 and
  # bin nb each versus bins 3+4
  kw <- kruskal.test(qc[[m]], factor(qc$bin))
  lo <- rbis(qc[[m]][qc$bin == 1L], qc[[m]][central]); hi <- rbis(qc[[m]][qc$bin == nb], qc[[m]][central])
  data.table(metric = m, kruskal_p = kw$p.value, bin1_vs_central_p = lo[["p"]], bin1_vs_central_r = lo[["r"]],
             bin7_vs_central_p = hi[["p"]], bin7_vs_central_r = hi[["r"]])
}))
qc_test[, `:=`(bin1_vs_central_fdr = p.adjust(bin1_vs_central_p, "BH"), bin7_vs_central_fdr = p.adjust(bin7_vs_central_p, "BH"))]
fwrite(qc_test, file.path(DAT, "lmr_bin_qc_tests.tsv"), sep = "\t"); print(qc_test)
# data.table::melt is namespaced: melt can be masked by another attached package.
qcl <- data.table::melt(qc, id.vars = "bin", measure.vars = names(metrics), variable.name = "metric", value.name = "value")
qcl[, metric := factor(metrics[as.character(metric)], levels = metrics)]
p_qc <- ggplot(qcl, aes(factor(bin), value)) +
  geom_boxplot(outlier.size = 0.25, linewidth = 0.3, fill = "grey92") +
  facet_wrap(~ metric, scales = "free_y", nrow = 1) +
  labs(x = "LMR methylation-change bin (1 = strongest loss, 7 = strongest gain)", y = NULL) +
  theme_pub() + theme(strip.background = element_blank(), strip.text = element_text(size = 8),
                      panel.grid.major.y = element_blank())
save_plot(FIGS, "figS8_lmr_bin_qc", function() print(p_qc), w = 8.6, h = 2.4)

# figS8_lmr_bindiag_GC, figS8_lmr_bindiag_dinuc: per-bin LMR sequence composition (GC fraction and
# dinucleotide frequency).
if ("plotBinDiagnostics" %in% getNamespaceExports("monaLisa")) {
  save_plot(FIGS, "figS8_lmr_bindiag_GC",    function() show_obj(plotBinDiagnostics(lmrseqs, bins, "GCfrac")),    w = 6, h = 4.5)
  save_plot(FIGS, "figS8_lmr_bindiag_dinuc", function() show_obj(plotBinDiagnostics(lmrseqs, bins, "dinucfreq")), w = 7, h = 6)
}
# figS8_lmr_full_enrichment: all significant motifs at LMRs, default hierarchical clustering.
save_plot(FIGS, "figS8_lmr_full_enrichment",
          function() draw_motif_hm(label_ids(seSel), "LMR sequences — all significant motifs (FDR<0.05)"), w = 7.5, h = hh)
# figS8_lmr_overview: MethylSeekR segment counts, LMR methylation change and LMR widths.
save_plot(FIGS, "figS8_lmr_overview", function() {
  op <- par(mfrow = c(1, 3), mar = c(4, 4, 2, 1)); on.exit(par(op))
  barplot(table(factor(seg$type, levels = c("UMR", "LMR"))), col = c(UMR = "#0072B2", LMR = "#009E73"),
          ylab = "n segments", main = sprintf("MethylSeekR segments (%d)", length(seg)))
  hist(lmr_use$delta, breaks = 40, col = "#009E73", border = "white",
       main = "LMR methylation change", xlab = "deltaMeth (Amp - Ctrl)")
  hist(log10(pmax(width(lmr_use), 1)), breaks = 40, col = "#009E73", border = "white",
       main = "LMR width", xlab = "log10(width, bp)")
}, w = 10, h = 4)

# ---- [5b] LMR / UMR genomic location (bar + pie) -----------------------------
# One gene feature per region, by priority Promoter (2 kb upstream) > Exon > Intron > Intergenic.
# This is a reporting convention so that each region counts once, not a ranking of regulatory
# plausibility ("Intron" does not mean "non-regulatory": intronic enhancers are the rule).
# `gff` and `gene_gr` are loaded in [0] with the genome.
cat("[5b] LMR / UMR genomic location (bar + pie)\n")
exon_r <- reduce(granges(gff[gff$type == "exon"]))
prom_r <- reduce(trim(suppressWarnings(promoters(gene_gr, 2000, 0))))     # 2 kb upstream
intr_r <- GenomicRanges::setdiff(reduce(granges(gene_gr)), exon_r)
FEAT_LV <- c("Promoter", "Exon", "Intron", "Intergenic")
feat_of <- function(x) {                       # one feature per region, by priority
  f <- rep("Intergenic", length(x))
  f[overlapsAny(x, intr_r)] <- "Intron"
  f[overlapsAny(x, exon_r)] <- "Exon"
  f[overlapsAny(x, prom_r)] <- "Promoter"
  factor(f, levels = FEAT_LV)
}
umr_use <- seg[seg$type == "UMR"]              # all UMRs (no deltaMeth filter; see [6c])
lfeat <- feat_of(lmr_use); ufeat <- feat_of(umr_use)
fwrite(rbind(data.table(region = "LMR", feature = FEAT_LV, n = as.integer(table(lfeat))),
             data.table(region = "UMR", feature = FEAT_LV, n = as.integer(table(ufeat)))),
       file.path(DAT, "lmr_umr_genomic_location.tsv"), sep = "\t")
COL_LFEAT <- c(Promoter = "#2C7FB8", Exon = "#1B9E9E", Intron = "#6A51A3", Intergenic = "#7FB3D5")
save_plot(FIGS, "figS8_lmr_genomic_location", function() {
  cnt <- table(lfeat); par(mar = c(4, 5, 3, 1))
  bp <- barplot(cnt, col = COL_LFEAT[names(cnt)], border = NA, ylab = "Number of LMRs",
                ylim = c(0, max(cnt) * 1.12), main = "LMR genomic location")
  text(bp, as.integer(cnt), labels = as.integer(cnt), pos = 3, cex = 0.9, xpd = NA)
  mtext(sprintf("n = %s", format(length(lmr_use), big.mark = ",")), side = 3, line = 0.2, cex = 0.85)
}, w = 5, h = 4)
# figS8_lmr_umr_region_pie: LMRs and UMRs side by side, % per feature, with the labels outside the
# wedges as plain text.
pie_feat <- function(f, title) {
  cnt <- table(f); pct <- 100 * as.numeric(cnt) / sum(cnt)
  pie(as.numeric(cnt), labels = sprintf("%s\n%.1f%% (%s)", names(cnt), pct,
                                        format(as.integer(cnt), big.mark = ",")),
      # radius 0.70 and cex 0.75 keep the slice labels inside the panel
      col = COL_LFEAT[names(cnt)], border = "white", radius = 0.70, cex = 0.75,
      main = sprintf("%s  (n = %s)", title, format(length(f), big.mark = ",")))
}
save_plot(FIGS, "figS8_lmr_umr_region_pie", function() {
  # wide side margins and a large canvas leave room for the slice labels
  op <- par(mfrow = c(1, 2), mar = c(1, 3, 3, 3)); on.exit(par(op))
  pie_feat(lfeat, "LMRs"); pie_feat(ufeat, "UMRs")
}, w = 10, h = 5)

# ---- [5c] DMR overlap with LMRs / UMRs ---------------------------------------
# Do DMRs fall in LMRs or UMRs? The LMR analysis asks whether the distal, CpG-poor elements carry
# the amputation change; this section tests it directly. Each DMR (05_differential) is scored for
# overlap with any LMR and, separately, any UMR. The background is 1,000 sets of random intervals
# with the same width distribution, anchored on random analysed CpGs of the same >= 10 reads universe
# that the segmentation used (as in the region enrichment of 05_differential). Fold = observed / mean
# random. The empirical P is two-sided (see the STAT TEST comment below); a Fisher test of DMRs
# against the pooled random intervals gives the odds ratio.
cat("[5c] DMR overlap with LMRs / UMRs (width-matched background)\n")
dmr_dt5 <- fread(file.path(PIPE, "05_differential/data/dmrs_annotated.tsv"))[chr %in% keep_chr]
dmr_gr5 <- GRanges(dmr_dt5$chr, IRanges(dmr_dt5$start, dmr_dt5$end))
strand(dmr_gr5) <- "*"
lmr_set <- seg[seg$type == "LMR"]; umr_set <- seg[seg$type == "UMR"]
strand(lmr_set) <- "*"; strand(umr_set) <- "*"
n_rand <- 1000L; dmr_w <- width(dmr_gr5); dmr_ncg <- dmr_dt5$nCG
# Two null models. Width matched: random analysed CpG anchors extended to a DMR width. CpG-count
# matched: anchors drawn the same way and extended to the same number of analysed CpGs as a DMR (LMRs
# and UMRs are both defined by CpG content, so width alone under-matches them); anchors whose CpG run
# crosses a chromosome end are dropped from that draw.
set.seed(20260426)
cpg_chr <- as.character(seqnames(cpg))
draw <- function(kind) {
  idx <- sample(length(cpg) - max(dmr_ncg), length(dmr_gr5), replace = TRUE)
  if (kind == "width") {
    rg <- trim(GRanges(cpg_chr[idx], IRanges(start(cpg)[idx], width = sample(dmr_w, length(idx), replace = TRUE)),
                       seqinfo = seqinfo(lmr_set)))          # trim() needs seqinfo to clip at chromosome ends
  } else {
    end_idx <- idx + sample(dmr_ncg, length(idx), replace = TRUE) - 1L
    ok  <- cpg_chr[idx] == cpg_chr[end_idx]
    rg  <- GRanges(cpg_chr[idx[ok]], IRanges(start(cpg)[idx[ok]], end(cpg)[end_idx[ok]]))
  }
  c(lmr = sum(overlapsAny(rg, lmr_set)), umr = sum(overlapsAny(rg, umr_set)), n = length(rg))
}
rand_w <- t(vapply(seq_len(n_rand), function(i) draw("width"), numeric(3)))
rand_c <- t(vapply(seq_len(n_rand), function(i) draw("cpg"),   numeric(3)))
obs <- c(lmr = sum(overlapsAny(dmr_gr5, lmr_set)), umr = sum(overlapsAny(dmr_gr5, umr_set)))
dmr_ovl <- rbindlist(lapply(c("width matched", "CpG count matched"), function(null) {
  rc <- if (null == "width matched") rand_w else rand_c
  rbindlist(lapply(c("lmr", "umr"), function(k) {
    # STAT TEST: permutation (1,000 random interval sets per null; two-sided empirical P =
    # 2 x min(P_ge, P_le), capped at 1) and a two-sided Fisher exact test of DMRs vs the
    # pooled random intervals (overlap / no overlap); random counts scaled to the draw size
    frac <- rc[, k] / rc[, "n"]                                # per-draw overlap fraction
    exp_n <- mean(frac) * length(dmr_gr5)
    p_ge <- (sum(frac >= obs[[k]] / length(dmr_gr5)) + 1) / (n_rand + 1)
    p_le <- (sum(frac <= obs[[k]] / length(dmr_gr5)) + 1) / (n_rand + 1)
    ft <- fisher.test(matrix(c(obs[[k]], length(dmr_gr5) - obs[[k]],
                               sum(rc[, k]), sum(rc[, "n"]) - sum(rc[, k])), 2))
    data.table(region_set = toupper(k), null = null, n_dmr = length(dmr_gr5),
               n_regions = if (k == "lmr") length(lmr_set) else length(umr_set),
               observed = obs[[k]], pct_dmr_overlapping = 100 * obs[[k]] / length(dmr_gr5),
               random_mean = exp_n, random_sd = sd(frac) * length(dmr_gr5),
               fold = obs[[k]] / exp_n, empirical_p_two_sided = min(1, 2 * min(p_ge, p_le)),
               fisher_OR = unname(ft$estimate), fisher_p = ft$p.value)
  }))
}))
fwrite(dmr_ovl, file.path(DAT, "dmr_lmr_umr_overlap.tsv"), sep = "\t"); print(dmr_ovl)

# ---- [6a] Weber promoter classifier (protein-coding genes only) --------------
# The Weber promoter universe is protein-coding genes only, as in 03_promoters (Weber 2007 classified
# protein-coding promoters). Genes are selected by biotype, never by expression; lncRNA genes are
# not included.
# Classes, from 500-bp windows sliding in 5-bp steps: HCP if any window has CpG O/E > 0.75 and
# GC > 55%; LCP if no window has O/E > 0.48; otherwise ICP.
# weber_sliding is a copy of the function in 03_promoters. The classes are recomputed here rather
# than read from the 03_promoters table, so that slug and human promoters ([6f]) go through
# identical code.
weber_sliding <- function(gen, dt, w = 500L, off = 5L) {
  cls <- character(nrow(dt)); mxoe <- rep(NA_real_, nrow(dt)); whoe <- rep(NA_real_, nrow(dt))
  for (ac in intersect(unique(dt$seqid), names(gen))) {
    idx <- which(dt$seqid == ac); L <- length(gen[[ac]])
    v <- Views(gen[[ac]], start = pmax(1L, dt$ps[idx]), end = pmin(L, dt$pe[idx]))
    for (mm in seq_along(idx)) {
      s <- v[[mm]]; Ls <- length(s); if (Ls < w) next
      cw <- letterFrequencyInSlidingView(s, w, "C")[, 1]
      gw <- letterFrequencyInSlidingView(s, w, "G")[, 1]
      nwin <- Ls - w + 1L
      cg <- integer(Ls); st <- start(matchPattern("CG", s, fixed = TRUE)); if (length(st)) cg[st] <- 1L
      fr <- letterFrequency(s, c("C", "G"))
      whoe[idx[mm]] <- (sum(cg) * Ls) / max(fr[["C"]] * fr[["G"]], 1)   # whole-promoter O/E (for plots)
      ccg <- cumsum(cg); cgw <- ccg[w:Ls] - c(0, ccg[1:(nwin - 1)])
      oe <- (cgw * w) / pmax(cw * gw, 1); gc <- 100 * (cw + gw) / w
      sel <- seq(1L, nwin, by = off); oe <- oe[sel]; gc <- gc[sel]
      mxoe[idx[mm]] <- max(oe, 0, na.rm = TRUE)  # maximum O/E over the sliding windows
      cls[idx[mm]]  <- if (any(oe > 0.75 & gc > 55)) "HCP" else if (!any(oe > 0.48)) "LCP" else "ICP"
    }
  }
  data.table(max_oe = mxoe, whole_oe = whoe,
             weber_class = factor(cls, levels = c("HCP", "ICP", "LCP")))
}

# ---- [6b] Weber-class promoter motif enrichment (categorical monaLisa) -------
# Categorical monaLisa run (bins from a factor, not the binary mode): strand-aware -1300/+200 bp
# promoter windows, Weber HCP/ICP/LCP as the bins, background = "otherBins". Question: which motifs
# mark CpG-island versus CpG-poor promoters.
# Caveat: HCP is high-GC by definition (a window with GC > 55% is required), so the GC-matched
# background overlaps HCP and LCP poorly. figS8_promoter_weber_gc documents this confound.
cat("[6b] Weber-class promoter motif enrichment (categorical bins)\n")
COL_WEBER <- c(HCP = "#117733", ICP = "#88CCEE", LCP = "#CC6677")   # same colours as 03_promoters
KEEP_BIOTYPE <- "protein_coding"          # Weber classes: protein-coding genes only, as in 03_promoters
gid9  <- sub(";.*", "", as.character(mcols(gene_gr)$ID))
neg9  <- as.character(strand(gene_gr)) == "-"
tss9  <- ifelse(neg9, end(gene_gr), start(gene_gr))                 # strand-aware TSS
bio9  <- as.character(mcols(gene_gr)$gene_biotype)
prom9 <- GRanges(seqnames(gene_gr),                                # Weber -1300/+200 window
                 IRanges(ifelse(neg9, tss9 - 200L, tss9 - 1300L),
                         ifelse(neg9, tss9 + 1300L, tss9 + 200L)),
                 strand = strand(gene_gr), gene_id = gid9, biotype = bio9)
prom9 <- prom9[bio9 %in% KEEP_BIOTYPE & as.character(seqnames(prom9)) %in% keep_chr]
seqlevels(prom9) <- keep_chr; seqlengths(prom9) <- chr_len[keep_chr]
prom9 <- trim(prom9); prom9 <- prom9[width(prom9) >= 100]          # clamp edge promoters to chromosome bounds
cat(sprintf("  promoter universe: %d genes (%s; pseudogenes dropped)\n",
            length(prom9), paste(sprintf("%s %d", names(table(prom9$biotype)),
                                         as.integer(table(prom9$biotype))), collapse = " + ")))
# Classify here with weber_sliding ([6a]).
wcls <- weber_sliding(genome, data.table(seqid = as.character(seqnames(prom9)),
                                         ps = start(prom9), pe = end(prom9)))
prom9$weber_class <- wcls$weber_class
prom9 <- prom9[!is.na(prom9$weber_class)]
wcls <- wcls[!is.na(weber_class)]
weber_dt <- data.table(gene_id = prom9$gene_id, biotype = prom9$biotype,
                       max_oe = wcls$max_oe, whole_oe = wcls$whole_oe,
                       weber_class = as.character(prom9$weber_class))
fwrite(weber_dt, file.path(DAT, "promoter_weber_classification_pc.tsv"), sep = "\t")
wbins <- prom9$weber_class
cat("  Weber promoter bins:\n"); print(table(wbins))
cat("  by biotype:\n"); print(table(prom9$biotype, wbins))
promseqs <- get_seqs(prom9, "PROM")
# The cache file name carries the gene universe (pc = protein coding).
se_w_rds <- file.path(OBJ, "promoter_weber_pc_chrmt_se.rds")
if (fresh_cache(se_w_rds, c(IN_BRIDGE, IN_BSSEQ))) { se_w <- readRDS(se_w_rds); cat("  reuse cached SE\n") } else {
  se_w <- calcBinnedMotifEnrR(seqs = promseqs, bins = wbins, pwmL = pwms,
                              background = "otherBins", BPPARAM = BPP, verbose = FALSE)
  saveRDS(se_w, se_w_rds)
}
enr_w <- as.data.table(assay(se_w, "log2enr")); setnames(enr_w, paste0("log2enr.", colnames(se_w)))
enr_w[, `:=`(motif = rownames(se_w), tf = rowData(se_w)$motif.name)]
padj_w <- as.data.table(assay(se_w, "negLog10Padj")); setnames(padj_w, paste0("negLog10Padj.", colnames(se_w)))
enr_w <- cbind(enr_w, padj_w)                 # -log10 BH-adjusted P per class (monaLisa binomial test)
fwrite(enr_w, file.path(DAT, "promoter_weber_motif_enrichment.tsv"), sep = "\t")
pmax_w <- apply(assay(se_w, "negLog10Padj"), 1, function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE))
fwrite(data.table(n_motifs = nrow(se_w), n_scored = sum(!is.na(pmax_w)),
                  n_sig_any_class = sum(pmax_w > -log10(0.05), na.rm = TRUE)),
       file.path(DAT, "promoter_weber_motif_summary.tsv"), sep = "\t")
cat(sprintf("  Weber classes: %d motifs, %d scored, %d significant in at least one class (BH FDR < 0.05)\n",
            nrow(se_w), sum(!is.na(pmax_w)), sum(pmax_w > -log10(0.05), na.rm = TRUE)))
seW  <- pick_sig(se_w)
nW   <- table(wbins)
ttlW <- sprintf("Promoter TF motifs across Weber CpG classes (HCP %s / ICP %s / LCP %s)",
                format(nW[["HCP"]], big.mark=","), format(nW[["ICP"]], big.mark=","),
                format(nW[["LCP"]], big.mark=","))
seWc <- top_n_sig(dedupe_by_tf(seW))                         # one matrix per TF name, then the top 10 rows
# w = 10 leaves room for the right-hand legends and long TF labels (for example "FLI1::DRGX"); the
# height floor keeps 10 rows from being squashed. The class labels are written in the top colour bar.
save_plot(FIGS, "figS8_promoter_weber_motif_enrichment",
          function() draw_motif_hm(label_ids(seWc), "Promoter TF motifs across Weber CpG classes", col_labels = "top"),
          w = 10, h = max(5, 0.30 * nrow(seWc) + 2.5))
# figS8_promoter_weber_gc: GC content per promoter by Weber class; documents the GC confound of the run.
gcf <- rowSums(letterFrequency(promseqs, c("G", "C"), as.prob = TRUE))   # G + C fraction
save_plot(FIGS, "figS8_promoter_weber_gc", function() {
  par(mar = c(4, 4, 3, 1))
  boxplot(gcf ~ wbins, col = COL_WEBER[levels(wbins)], border = "grey30",
          ylab = "Promoter GC fraction", xlab = "Weber class",
          main = "Promoter GC by Weber class (HCP is high-GC by definition)")
}, w = 5, h = 4)

# No further composition correction is applied: calcBinnedMotifEnrR already corrects for GC and k-mer
# composition internally. The caveat that the Weber classes differ in GC by construction is documented
# by figS8_promoter_weber_gc.

# ---- [6c] LMR / UMR overlap with Weber promoter classes ----------------------
# Per Weber class: fraction of promoters that overlap an LMR or a UMR (Fisher test, class versus the
# other two). The only figure of this section is figS8_weber_class_lmr_umr. Not reported in the paper.
# Caveat: UMRs are CpG-rich by construction (MethylSeekR's 30-CpG rule) and HCP is CpG-rich by
# construction, so a UMR-HCP association is partly definitional and must not be read as an
# independent finding. The LMR rows are the informative ones (LMRs are CpG-poor; nothing forces
# their class).
cat("[6c] LMR / UMR overlap with Weber promoter classes\n")
p_lmr <- overlapsAny(prom9, lmr_use); p_umr <- overlapsAny(prom9, umr_use)
ov_dt <- rbindlist(lapply(c("LMR", "UMR"), function(k) {
  hit <- if (k == "LMR") p_lmr else p_umr
  rbindlist(lapply(levels(wbins), function(cl) {
    inc <- wbins == cl
    ft  <- fisher.test(table(factor(inc, c(TRUE, FALSE)), factor(hit, c(TRUE, FALSE))))
    data.table(region = k, weber_class = cl, n_promoters = sum(inc), n_hit = sum(hit & inc),
               pct_hit = 100 * mean(hit[inc]), or = unname(ft$estimate), p = ft$p.value)
  }))
}))
ov_dt[, fdr := p.adjust(p, "BH")]
fwrite(ov_dt, file.path(DAT, "weber_class_lmr_umr_overlap.tsv"), sep = "\t")
print(ov_dt[, .(region, weber_class, n_promoters, n_hit, pct_hit = round(pct_hit, 2),
                or = round(or, 2), fdr = signif(fdr, 2))])
save_plot(FIGS, "figS8_weber_class_lmr_umr", function() {
  mm <- matrix(ov_dt$pct_hit, nrow = 2, byrow = TRUE,
               dimnames = list(c("LMR", "UMR"), levels(wbins)))
  par(mar = c(4, 4.5, 3, 1))
  bp <- barplot(mm, beside = TRUE, col = c(LMR = "#009E73", UMR = "#0072B2"), border = NA,
                ylab = "% of promoters overlapping", xlab = "Weber promoter class",
                ylim = c(0, max(mm) * 1.2), main = "LMRs and UMRs by promoter CpG class")
  text(bp, mm, sprintf("%.1f%%", mm), pos = 3, cex = 0.7, xpd = NA)
  legend("topright", legend = c("LMR", "UMR"), fill = c("#009E73", "#0072B2"), bty = "n")
}, w = 6, h = 4.2)

# ---- [6e] HOMER known-motif enrichment: UMR promoters, LMRs, DMRs ------------
# Region-set enrichment with HOMER (not monaLisa), following the two reference methylome papers:
# annelid (Guynes 2024 Genome Biol: UMRs < 5 kb overlapping promoters -2 kb/+200 bp,
# findMotifsGenome.pl, lengths 6,8,10,12) and sponge (Amphimedon: "-nomotif -mknown" on the
# known-motif set). Known motifs only: the de novo search is not run (it takes days and no figure
# uses it). Deviation from those papers: the ortholog-filtered JASPAR set is scored through -mknown
# instead of HOMER's vertebrate library. HOMER is called with system2.
cat("[6e] HOMER motif enrichment (UMR promoters, LMRs, DMRs): known motifs\n")
HOMER <- "/mnt/data/alfredvar/rlopezt/meth_paper/tools/homer/bin/findMotifsGenome.pl"  # cluster path: edit to run elsewhere
if (!file.exists(HOMER)) cat("  SKIPPED — HOMER not installed at tools/homer\n") else {
  # HOMER scripts call their siblings by name, so the HOMER bin directory is added to PATH.
  Sys.setenv(PATH = paste(dirname(HOMER), Sys.getenv("PATH"), sep = ":"))
  ncpu <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
  # Genome FASTA (chr1-31 + mitochondrial scaffold) for HOMER, cached; HOMER preparses the background.
  genome_fa <- file.path(OBJ, "genome_chrmt.fa")
  if (!file.exists(genome_fa)) { Biostrings::writeXStringSet(genome, genome_fa); cat("  wrote genome FASTA\n") }

  # Motif logos are HOMER's own output and are never redrawn. knownResults/known<i>.logo.svg is named
  # by row number in knownResults.txt, so logos are matched by rank, never by TF name (names repeat).
  # Each SVG is nested as it is under <g transform>; only text and CpG boxes are added.
  # HOMER places positions on a 25-unit pitch (an L-mer is L*25+5 wide); using width/L instead
  # misaligns the CpG shading. The HOMER log message "sequence logos... Skipping..." only means that
  # the WebLogo/seqlogo backend is absent; it is not a failure.
  HOMER_PITCH <- 25
  svg_inner <- function(f) {                      # strip HOMER's outer <svg>...</svg>
    s <- paste(readLines(f, warn = FALSE), collapse = "\n")
    list(w = as.numeric(sub('.*<svg[^>]*width="([0-9.]+)".*',  "\\1", s)),
         h = as.numeric(sub('.*<svg[^>]*height="([0-9.]+)".*', "\\1", s)),
         body = sub("</svg>\\s*$", "", sub("^.*?<svg[^>]*>", "", s)))
  }
  # Escape & before <; otherwise the & of "&lt;" is itself escaped and the text renders as "&lt;".
  xml_esc <- function(x) gsub("<", "&lt;", gsub("&", "&amp;", x))
  # .pdf and .png are made with rsvg-convert (a system tool): the composite is hand-built SVG and
  # the R installation used has no SVG reader (rsvg and grImport2 absent, magick without delegates).
  RSVG <- "/usr/bin/rsvg-convert"  # cluster path: edit to run elsewhere
  # Figure style: a plain short title only. Counts, motif-set size, background model and filtering go
  # to the log and the caption.
  save_homer_svg <- function(rows, nm, title, ncol = 2, outdir_fig = FIGS) {
    if (!(nm %in% PAPER_FIGURES)) return(invisible(NULL))   # not in the manuscript: not written
    # Scale each logo to fit both height and width, s = min(LOGO_H/h, LOGO_W/w): scaling by width
    # only enlarges short motifs until they overflow into the row below.
    COLW <- 300; LOGO_H <- 46; LOGO_W <- 258
    ROWH <- LOGO_H + 34; TOP <- 62          # 34 = the two label lines + inter-row gap
    nr <- ceiling(length(rows) / ncol)
    body <- vapply(seq_along(rows), function(i) {
      r  <- rows[[i]]
      x0 <- 30 + ((i - 1) %% ncol) * COLW
      y0 <- TOP + floor((i - 1) / ncol) * ROWH
      s  <- min(LOGO_H / r$lg$h, LOGO_W / r$lg$w)   # fit height and width
      pitch <- HOMER_PITCH * s; lh <- r$lg$h * s
      rect <- if (length(r$cg)) paste(sprintf(
        '<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#9a9a9a" opacity="0.32"/>',
        x0 + (r$cg - 1) * pitch, y0, 2 * pitch, lh), collapse = "\n") else ""
      sprintf('%s\n<g transform="translate(%.2f,%.2f) scale(%.4f)">%s</g>
<text x="%.1f" y="%.1f" font-family="Arial" font-size="14" font-weight="bold">%s</text>
<text x="%.1f" y="%.1f" font-family="Arial" font-size="10" fill="#4d4d4d">%s</text>',
        rect, x0, y0, s, r$lg$body, x0, y0 - 15, xml_esc(r$tf), x0, y0 - 5, xml_esc(r$st))
    }, character(1))
    svg <- sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d">
<rect width="100%%" height="100%%" fill="white"/>
<text x="22" y="28" font-family="Arial" font-size="16" font-weight="bold">%s</text>
%s</svg>', 30 + ncol * COLW, as.integer(TOP + nr * ROWH),
      xml_esc(title), paste(body, collapse = "\n"))
    f_svg <- file.path(outdir_fig, paste0(nm, ".svg")); writeLines(svg, f_svg)
    if (file.exists(RSVG)) {
      system2(RSVG, c("-f","pdf","-o", shQuote(file.path(outdir_fig, paste0(nm,".pdf"))), shQuote(f_svg)))
      system2(RSVG, c("-f","png","-d","300","-p","300",
                      "-o", shQuote(file.path(outdir_fig, paste0(nm,".png"))), shQuote(f_svg)))
    } else cat("  rsvg-convert missing - wrote .svg only\n")
    cat(sprintf("  saved %s (%d HOMER logos)\n", nm, length(rows)))
  }

  # Motifs are selected by effect size, not by P value alone. Ubiquitous short AT-rich homeobox
  # 5-6mers hit > 95% of target and background regions at fold ~1.03 and are "significant" only
  # because n is large; ranking by P alone would place LMX1A (1.04x) beside YY2 (2.4x).
  # Selection: q < 0.05, fold >= FOLD_MIN, found in at most UBIQ % of target regions, families
  # collapsed, then the TOPN motifs with the highest fold.
  FOLD_MIN <- 1.5; UBIQ <- 95; TOPN <- 10; CORE <- 6
  pick_homer <- function(kr) {
    ok <- kr[!is.na(fold) & q < 0.05 & fold >= FOLD_MIN & pct_target_num <= UBIQ][order(-fold)]
    # Collapse families: skip a motif that shares an exact substring of >= CORE bp with one already
    # kept; otherwise the panel fills with near-identical logos (ETS, E-box).
    keep <- integer(0)
    for (i in seq_len(nrow(ok))) {
      cons <- ok$consensus[i]
      subs <- if (nchar(cons) >= CORE)
        unique(substring(cons, 1:(nchar(cons)-CORE+1), CORE:nchar(cons))) else cons
      dup <- length(keep) > 0 && any(vapply(ok$consensus[keep], function(k)
               any(vapply(subs, grepl, logical(1), x = k, fixed = TRUE)), logical(1)))
      if (!dup) keep <- c(keep, i)
      if (length(keep) >= TOPN) break
    }
    ok[keep]
  }
  # run_homer: BED -> findMotifsGenome.pl (known motifs only) -> knownResults.txt -> TSV + logo figure.
  # cpg = TRUE uses a CpG%-matched background. It is used only for the UMR promoters, which are
  # CpG-rich by construction: a GC-matched background cannot tell "motif enriched" from "CpG-rich".
  # This is a deliberate deviation from Guynes 2024 and the Amphimedon paper, which both used the GC
  # default.
  # Consequence: the UMR-promoter run and the LMR/DMR runs use different null models, so a CpG-related
  # statistic must never be compared between them.
  # main = TRUE writes the figure to figures/main as fig8_<tag>_homer_motifs (set for the UMR-promoter
  # run); otherwise it is written to figures/supplementary as figS8_<tag>_homer_motifs.
  run_homer <- function(gr, tag, title, cpg = FALSE, main = FALSE) {
    bed <- file.path(OBJ, sprintf("homer_%s_chrmt.bed", tag))
    fwrite(data.table(chr = as.character(seqnames(gr)), start = start(gr) - 1L, end = end(gr),
                      id = sprintf("%s_%05d", tag, seq_along(gr)), score = 0L, strand = "+"),
           bed, sep = "\t", col.names = FALSE)
    outdir <- file.path(OBJ, sprintf("homer_%s_chrmt", tag)); log <- file.path(OBJ, sprintf("homer_%s_chrmt.log", tag))
    # -mknown: the ortholog-filtered JASPAR motifs, not -mset vertebrates. -nomotif: known motifs only
    # (no de novo search).
    args <- c(bed, genome_fa, outdir, "-mknown", homer_motifs, "-p", ncpu,
              "-size", "given", "-len", "6,8,10,12", "-nomotif",
              "-preparsedDir", file.path(OBJ, "homer_preparsed"))
    if (cpg) args <- c(args, "-cpg")
    kr_file <- file.path(outdir, "knownResults.txt")
    # The HOMER scan is cached (the expensive step). fresh_cache() stops the run when knownResults.txt
    # is older than the ortholog table, the bsseq object or the DMR table; delete the HOMER output
    # directory (outdir) to force a fresh scan.
    if (fresh_cache(kr_file, c(IN_BRIDGE, IN_BSSEQ, IN_DMRS))) {
      cat(sprintf("  [%s] reuse cached HOMER scan (%s)\n", tag, basename(outdir)))
    } else {
      cat(sprintf("  [%s] findMotifsGenome.pl on %s regions (known motifs only, %s norm)...\n",
                  tag, format(length(gr), big.mark=","), if (cpg) "CpG%" else "GC%"))
      st <- system2(HOMER, args, stdout = log, stderr = log)
      if (!file.exists(kr_file)) { cat(sprintf("  [%s] no knownResults.txt (exit %s); see %s\n", tag, st, basename(log))); return(invisible()) }
    }
    kr <- fread(kr_file)
    setnames(kr, c("motif","consensus","p","logp","q","n_target","pct_target","n_bg","pct_bg")[seq_len(ncol(kr))])
    # HOMER's "P-value" column is truncated to a power of ten; P is recomputed from the natural-log
    # column for anything reported.
    kr[, `:=`(rank = .I, tf = sub("/.*", "", motif),
              pct_target_num = as.numeric(sub("%", "", pct_target)),
              pct_bg_num = as.numeric(sub("%", "", pct_bg)))]
    kr[, `:=`(P = exp(logp),
              fold = fifelse(pct_bg_num > 0, pct_target_num / pct_bg_num, NA_real_),
              cpg_motif = grepl("CG", consensus, fixed = TRUE))]
    fwrite(kr, file.path(DAT, sprintf("%s_homer_known_motifs.tsv", tag)), sep = "\t")
    cat(sprintf("  [%s] HOMER known motifs q<0.05: %d; top: %s\n", tag,
                sum(kr$q < 0.05, na.rm = TRUE), paste(head(kr[order(logp)]$tf, 6), collapse = ", ")))
    # A real null has hits in both target and background with no enrichment. All-zero counts on both
    # sides mean broken detection thresholds (see the natural-log pitfall in [1]); the log line says
    # which case this is.
    if (sum(kr$q < 0.05, na.rm = TRUE) == 0)
      cat(sprintf("  [%s] NULL: min q = %.3f; %d/%d motifs have target hits, %d/%d background hits%s\n",
                  tag, min(kr$q, na.rm = TRUE), sum(kr$n_target > 0), nrow(kr),
                  sum(kr$n_bg > 0), nrow(kr),
                  if (sum(kr$n_target > 0) == 0) "  <-- ZERO hits: thresholds are broken, NOT a real null" else "  (real null)"))
    # The figure shows HOMER's own sequence logos in the style of the reference papers (Guynes 2024
    # Fig 5g,h; Amphimedon Fig 2b): one logo per enriched motif with the TF name, fold, P, q and
    # target versus background %. Every CpG in the consensus is shaded grey: a CpG-containing motif
    # is one that methylation can switch off.
    sel <- pick_homer(kr)
    n_sig  <- sum(kr$q < 0.05, na.rm = TRUE)
    n_ubiq <- sum(kr$q < 0.05 & kr$pct_target_num > UBIQ, na.rm = TRUE)
    n_weak <- sum(kr$q < 0.05 & kr$pct_target_num <= UBIQ &
                  (is.na(kr$fold) | kr$fold < FOLD_MIN), na.rm = TRUE)
    if (!nrow(sel)) {
      # Logos of non-significant motifs are never drawn (they would read as a positive result); the
      # null is reported in the log and the TSV instead.
      cat(sprintf("  [%s] no motif passes q<0.05 & fold>=%.1f -- NO figure written (null reported in %s_homer_known_motifs.tsv)\n",
                  tag, FOLD_MIN, tag)); return(invisible())
    }
    miss <- 0L
    rows <- lapply(seq_len(nrow(sel)), function(i) {
      f <- file.path(outdir, "knownResults", sprintf("known%d.logo.svg", sel$rank[i]))
      if (!file.exists(f)) { miss <<- miss + 1L; return(NULL) }   # HOMER writes logos only for its top motifs
      cons <- sel$consensus[i]; m <- gregexpr("CG", cons, fixed = TRUE)[[1]]
      list(lg = svg_inner(f), cg = if (m[1] > 0) as.integer(m) else integer(0), tf = sel$tf[i],
           st = sprintf("fold %.2fx | P = %.1e, q %s | %s vs %s bg", sel$fold[i], sel$P[i],
                        if (sel$q[i] < 1e-4) "< 1e-4" else sprintf("= %.4f", sel$q[i]),
                        sel$pct_target[i], sel$pct_bg[i]))
    })
    rows <- Filter(Negate(is.null), rows)
    if (miss) cat(sprintf("  [%s] %d selected motifs had no HOMER logo file\n", tag, miss))
    if (!length(rows)) { cat(sprintf("  [%s] no HOMER logos available -- no figure\n", tag)); return(invisible()) }
    # What was filtered goes to the log (and the figure caption), not onto the figure.
    cat(sprintf("  [%s] %d motifs q<0.05; showing top %d by fold (dropped %d ubiquitous >%d%% of regions, %d with fold<%.1f; families collapsed)\n",
                tag, n_sig, length(rows), n_ubiq, UBIQ, n_weak, FOLD_MIN))
    save_homer_svg(rows,
      sprintf(if (main) "fig8_%s_homer_motifs" else "figS8_%s_homer_motifs", tag), title,
      outdir_fig = if (main) FIGM else FIGS)
  }
  # (1) UMR promoters: UMRs < 5 kb with >= 80% of their length inside a -2 kb/+200 bp promoter
  # (Guynes 2024). The promoters are first set to strand "*": UMRs have strand "*", promoters are
  # stranded, and pintersect and the set operations are strand-aware, which can silently give zero
  # overlap.
  ph <- trim(suppressWarnings(promoters(gene_gr, upstream = 2000, downstream = 200)))
  strand(ph) <- "*"; prom_hp <- reduce(ph)
  umr5 <- umr_use[width(umr_use) < 5000L]
  ov   <- findOverlaps(umr5, prom_hp)
  frac <- width(pintersect(umr5[queryHits(ov)], prom_hp[subjectHits(ov)])) / width(umr5[queryHits(ov)])
  umr_prom <- umr5[unique(queryHits(ov)[frac >= 0.8])]
  cat(sprintf("  UMRs <5kb: %s -> %s with >=80%% promoter overlap\n",
              format(length(umr5), big.mark=","), format(length(umr_prom), big.mark=",")))
  run_homer(umr_prom, "umr_promoter", "TF motifs at unmethylated promoters",
            cpg = TRUE, main = TRUE)      # writes fig8_umr_promoter_homer_motifs
  # (2) All LMRs (writes figS8_lmr_homer_motifs). A different question from the gradient in [4]:
  #     HOMER asks whether LMRs as a set are enriched, monaLisa which motifs track deltaMeth.
  run_homer(lmr_use, "lmr", "TF motifs at low-methylated regions", cpg = FALSE)
  # (3) DMRs from 05_differential (writes figS8_dmr_homer_motifs). This is the only DMR motif test
  #     in this script (no monaLisa DMR run, see [7]). DMRs are not CpG islands, so the default GC%
  #     background is used.
  dmr_hg <- with(fread(file.path(PIPE, "05_differential/data/dmrs_annotated.tsv"))[chr %in% keep_chr],
                 GRanges(chr, IRanges(start, end)))
  run_homer(dmr_hg, "dmr", "TF motifs at differentially methylated regions", cpg = FALSE)
}

# ---- [6f] Human Weber-class promoter run + cross-species comparison ----------
# Repeats [6b] on GRCh38 protein-coding promoters with the same -1300/+200 bp window and the same
# weber_sliding classifier, and with the species-appropriate motif set on each side: human =
# JASPAR2024 CORE motifs annotated to H. sapiens (tax_id 9606), slug = the ortholog-filtered set
# (scoring human promoters with the slug-filtered PWMs would be wrong). The cross-species scatter
# compares the intersection, matched by JASPAR matrix ID. The human reference is the copy staged
# for 03_promoters.
cat("[6f] HUMAN GRCh38 Weber-class promoter motif enrichment (JASPAR human motifs)\n")
pwms_h <- getMatrixSet(JASPAR_SQLITE, opts = list(matrixtype = "PWM", species = "9606"))
cat(sprintf("  %d JASPAR2024 CORE human (tax_id 9606) PWMs for the human run\n", length(pwms_h)))
B03DS  <- "/mnt/data/alfredvar/rlopezt/meth_paper/main/methylation_pipeline/03_promoters/dataset"  # cluster path: edit to run elsewhere
hs_fna <- file.path(B03DS, "GRCh38_latest_genomic.fna.gz")
hs_gff <- file.path(B03DS, "GRCh38_latest_genomic.gff.gz")
human_ok <- file.exists(hs_fna) && file.exists(hs_gff)
if (!human_ok) cat("  SKIPPED — human GRCh38 reference not staged in 03_promoters/dataset\n")
if (human_ok) {
  # weber_sliding() from [6a] is reused, so both species are classified by identical code.
  hs_primary <- c(sprintf("NC_0000%02d", 1:22), "NC_000023", "NC_000024")
  hg <- fread(cmd = sprintf("zcat '%s' | grep -v '^#'", hs_gff), sep = "\t", header = FALSE, quote = "",
              col.names = c("seqid","src","type","start","end","score","strand","phase","attr"))
  hg <- hg[type == "gene" & sub("\\..*", "", seqid) %in% hs_primary]
  hg[, biotype := sub(".*gene_biotype=([^;]+).*", "\\1", attr)]
  hg <- hg[biotype %in% KEEP_BIOTYPE]   # same universe as the slug: protein-coding genes only
  hg[, symbol := sub(".*;gene=([^;]+).*", "\\1", attr)]
  hg[, tss := ifelse(strand == "-", end, start)]; hneg <- hg$strand == "-"
  hg[, `:=`(ps = ifelse(hneg, tss - 200L, tss - 1300L), pe = ifelse(hneg, tss + 1300L, tss + 200L))]
  hs_genome <- readDNAStringSet(hs_fna)
  names(hs_genome) <- sub(" .*", "", names(hs_genome))
  hs_genome <- hs_genome[sub("\\..*", "", names(hs_genome)) %in% hs_primary]
  hcls <- weber_sliding(hs_genome, hg)
  hg[, weber_class := hcls$weber_class]
  hg <- hg[!is.na(weber_class)]
  cat(sprintf("  %d human protein-coding promoters -> HCP %.0f%% / ICP %.0f%% / LCP %.0f%%\n",
              nrow(hg), 100*mean(hg$weber_class=="HCP"), 100*mean(hg$weber_class=="ICP"),
              100*mean(hg$weber_class=="LCP")))
  # Sequences, clamped to the chromosome, with the same >= 100 bp minimum as prep_gr.
  hg[, `:=`(ps = pmax(1L, ps), pe = pmin(as.integer(width(hs_genome))[match(seqid, names(hs_genome))], pe))]
  hg <- hg[pe - ps + 1L >= 100]
  hseqs <- DNAStringSet(unlist(lapply(split(seq_len(nrow(hg)), hg$seqid), function(i) {
    ac <- hg$seqid[i[1]]
    as.list(DNAStringSet(Views(hs_genome[[ac]], start = hg$ps[i], end = hg$pe[i])))
  }), use.names = FALSE))
  hord  <- unlist(split(seq_len(nrow(hg)), hg$seqid), use.names = FALSE)   # same order as hseqs
  hbins <- hg$weber_class[hord]
  names(hseqs) <- sprintf("HSPROM_%05d", seq_along(hseqs))
  cat("  human Weber promoter bins:\n"); print(table(hbins))
  rm(hs_genome); invisible(gc())
  se_h_rds <- file.path(OBJ, "human_promoter_weber_hs9606_se.rds")   # JASPAR human motif set
  if (fresh_cache(se_h_rds, JASPAR_SQLITE)) { se_h <- readRDS(se_h_rds); cat("  reuse cached SE\n") } else {
    se_h <- calcBinnedMotifEnrR(seqs = hseqs, bins = hbins, pwmL = pwms_h,  # human motifs, not the slug set
                                background = "otherBins", BPPARAM = BPP, verbose = FALSE)
    saveRDS(se_h, se_h_rds)
  }
  enr_h <- as.data.table(assay(se_h, "log2enr")); setnames(enr_h, paste0("log2enr.", colnames(se_h)))
  enr_h[, `:=`(motif = rownames(se_h), tf = rowData(se_h)$motif.name)]
  padj_h <- as.data.table(assay(se_h, "negLog10Padj")); setnames(padj_h, paste0("negLog10Padj.", colnames(se_h)))
  enr_h <- cbind(enr_h, padj_h)
  fwrite(enr_h, file.path(DAT, "human_promoter_weber_motif_enrichment.tsv"), sep = "\t")
  nH <- table(hbins)
  seH <- top_n_sig(dedupe_by_tf(pick_sig(se_h)))
  save_plot(FIGS, "figS8_human_promoter_weber_motif_enrichment",
            function() draw_motif_hm(label_ids(seH),
              sprintf("HUMAN promoter TF motifs across Weber classes (HCP %s / ICP %s / LCP %s)",
                      format(nH[["HCP"]], big.mark=","), format(nH[["ICP"]], big.mark=","),
                      format(nH[["LCP"]], big.mark=",")), col_labels = TRUE),
            w = 10, h = max(5, 0.30 * nrow(seH) + 2.5))   # same sizing as the D. laeve heatmap

  # figS8_hcp_motif_human_vs_dlaeve: per-motif HCP enrichment, human versus D. laeve. Motifs off the
  # diagonal have a CpG-island-promoter preference that differs between the species.
  cmp9 <- merge(
    data.table(motif = rownames(se_w), tf = rowData(se_w)$motif.name,
               dlaeve_HCP = assay(se_w, "log2enr")[, "HCP"],
               dlaeve_padj = assay(se_w, "negLog10Padj")[, "HCP"]),
    data.table(motif = rownames(se_h),
               human_HCP = assay(se_h, "log2enr")[, "HCP"],
               human_padj = assay(se_h, "negLog10Padj")[, "HCP"]), by = "motif")
  cmp9 <- cmp9[is.finite(dlaeve_HCP) & is.finite(human_HCP)]        # intersection, both scored
  cmp9[, delta := dlaeve_HCP - human_HCP]  # delta > 0: stronger HCP enrichment in D. laeve than in human
  cmp9[, sig_both := dlaeve_padj > -log10(0.05) & human_padj > -log10(0.05)]
  setorder(cmp9, -delta)
  fwrite(cmp9, file.path(DAT, "hcp_motif_enrichment_human_vs_dlaeve.tsv"), sep = "\t")
  # STAT TEST: Pearson correlation (two-sided, 95% CI) and Spearman rank correlation of the
  # per-motif HCP log2 enrichment, human vs D. laeve, over the motifs scored in both species
  ct9 <- cor.test(cmp9$dlaeve_HCP, cmp9$human_HCP)
  sp9 <- suppressWarnings(cor.test(cmp9$dlaeve_HCP, cmp9$human_HCP, method = "spearman"))
  fwrite(data.table(n_motifs = nrow(cmp9), pearson_r = unname(ct9$estimate), ci_lo = ct9$conf.int[1],
                    ci_hi = ct9$conf.int[2], p = ct9$p.value, spearman_rho = unname(sp9$estimate), p_rho = sp9$p.value,
                    n_sig_both = sum(cmp9$sig_both)),
         file.path(DAT, "hcp_motif_human_vs_dlaeve_correlation.tsv"), sep = "\t")
  cat(sprintf("  HCP enrichment correlates across species: Pearson r = %.2f [%.2f, %.2f], P = %.3g (n = %d motifs)\n",
              ct9$estimate, ct9$conf.int[1], ct9$conf.int[2], ct9$p.value, nrow(cmp9)))
  cat("  most SLUG-specific HCP motifs:\n"); print(head(cmp9[, .(tf, motif, dlaeve_HCP, human_HCP, delta)], 8))
  cat("  most HUMAN-specific HCP motifs:\n"); print(tail(cmp9[, .(tf, motif, dlaeve_HCP, human_HCP, delta)], 8))
  lab9 <- cmp9[order(-abs(delta))][1:15]
  save_plot(FIGS, "figS8_hcp_motif_human_vs_dlaeve", function() {
    print(ggplot2::ggplot(cmp9, ggplot2::aes(human_HCP, dlaeve_HCP)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey85") +
      ggplot2::geom_vline(xintercept = 0, colour = "grey85") +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
      ggplot2::geom_point(ggplot2::aes(colour = sig_both), size = 1.1, alpha = 0.8) +
      ggplot2::scale_colour_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "grey70"),
                                   name = "FDR<0.05 in both") +
      ggrepel::geom_text_repel(data = lab9, ggplot2::aes(label = sprintf("%s (%s)", tf, motif)),
                               size = 2.2, max.overlaps = 20, segment.colour = "grey70") +
      ggplot2::labs(x = "log2 enrichment in HUMAN HCP promoters",
                    y = "log2 enrichment in D. laeve HCP promoters",
                    title = "Which TF motifs mark CpG-island promoters in each species?",
                    subtitle = sprintf("motifs scored in both (D. laeve-ortholog set vs JASPAR human set); n = %d, Pearson r = %.2f",
                                       nrow(cmp9), cor(cmp9$dlaeve_HCP, cmp9$human_HCP, use = "complete.obs"))) +
      ggplot2::theme_classic(base_size = 9) +
      ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 7, colour = "grey30")))
  }, w = 7, h = 6)
}

# ---- [6g] GC-matched genome-background check (not run) -----------------------
# No GC-matched genome-background check is run; the line below only records this in the log. The
# caveat that the Weber classes differ in GC by construction is documented by figS8_promoter_weber_gc.
cat("[6g] REMOVED — GC-matched genome-background check dropped (author, 2026-08-26)\n")

# ---- [7] DMR monaLisa run (not run) ------------------------------------------
# DMRs are not run through monaLisa: a binned DMR run would duplicate the HOMER region-set test of
# [6e] with a tool that this script reserves for binned enrichment (see the tool split in the header).
# The line below only records this in the log.
cat("[7] DMR motif enrichment: REMOVED — DMRs are tested with HOMER in §6e (see comment)\n")

writeLines(capture.output(sessionInfo()), file.path(BATCH, "sessionInfo_08_motifs.txt"))
cat("[08_motifs] done\n")
