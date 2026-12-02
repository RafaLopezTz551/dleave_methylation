# dleave_methylation

Analysis code for **"DNA methylation landscape during tail regeneration in the garden slug *Deroceras laeve*"**

Rafael Lopez Tellez, Wilbert Gutiérrez-Sarmiento, Minerva S. Trejo Arellano, Diego Alfredo Brito Domínguez, Javan Okendo,
Shawn M. Burgess, Alfredo Varela Echavarría and Jerónimo R. Miranda Rodríguez.

## What this repository reproduces

The eight analysis steps behind the figures, tables and numbers of the manuscript, from the WGBS and PacBio HiFi
methylation calls and the RNA-seq gene counts onward. It holds code only. The jobs write their tables, objects and
figures into each step folder; those outputs are not tracked in git. Read mapping and methylation calling are described
in the Methods of the manuscript and are not repeated here.

## Layout

```
run_all.slurm            master launcher: submits steps 01 to 08 in order
NN_step/scripts/         analysis code (R), one script per step
NN_step/jobs/            SLURM launcher of the step
NN_step/data/            tables written by the step
NN_step/objects/         cached R objects written by the step
NN_step/figures/         main/ and supplementary/ figure files written by the step
software_versions/       R session information per step and the cluster software used
supp_data/               Data S1 to S5 of the manuscript
```

| Step | Purpose | Reads the outputs of | Requested (CPUs, memory, wall time) |
|---|---|---|---|
| `01_genome_toolkit` | CpG composition of the D. laeve genome, the DNA methylation toolkit it encodes and expresses in tail, CpG depletion across mollusks, tail differential expression, and the transcription factor motif library used by step 08. The last sections recheck the UHRF and DNMT1 domains (RING finger) and draw the domain figure. | - | 8, 96G, 16:00:00 |
| `02_landscape` | Baseline methylome: methylation per sample, chromosome and genomic region, its relation to gene expression (gene bodies, TSS, gene segments), and the agreement between PacBio HiFi and WGBS. | 01 | 4, 96G, 12:00:00 |
| `03_promoters` | Promoter CpG classes (HCP, ICP, LCP): does D. laeve have CpG island promoters, and does promoter methylation track expression by class? Human GRCh38 is the positive control. | 01, 02 | 2, 64G, 12:00:00 |
| `04_TEs` | Transposable element methylation by class, age (Kimura divergence) and location (gene overlapping or intergenic), on the PacBio HiFi body wall methylome and the WGBS tail methylomes. | 01, 02 | 2, 48G, 12:00:00 |
| `05_differential` | Differential methylation after tail amputation: DMPs and DMRs (DSS), the label-swap null, their genomic regions and genes, and enrichment tests. | 01, 02 | 2, 128G, 48:00:00 |
| `06_decoupling` | Methylation versus expression: baseline gene body methylation against expression, and differential methylation against differential expression. | 01, 02, 03, 05 | 2, 48G, 24:00:00 |
| `07_wgcna` | Coexpression network (WGCNA) and enrichment of differential methylation in its modules and hubs. | 01, 02, 03, 05 | 16, 96G, 24:00:00 |
| `08_motifs` | UMRs and LMRs (MethylSeekR) and transcription factor motif enrichment (monaLisa, HOMER) at LMRs, promoter classes, UMR promoters and DMRs. | 01, 02, 03, 05 | 16, 128G, 24:00:00 |

## Figure to script

Every figure file the manuscript includes and the script that writes it (paths from the repository root). Each script
lists its manuscript figures in `PAPER_FIGURES` and writes only those files.

| Figure | Figure file in the manuscript (`.svg`) | Script |
|---|---|---|
| Fig. 1 | `01_genome_toolkit/figures/main/fig1a_dinucleotide_freq`  | `01_genome_toolkit/scripts/01_genome_toolkit.R` |
| Fig. 1 | `01_genome_toolkit/figures/main/fig1e_mollusc_cpg_oe`  | `01_genome_toolkit/scripts/01_genome_toolkit.R` |
| Fig. 1 | `01_genome_toolkit/figures/main/fig1c_cpg_oe_distribution`  | `01_genome_toolkit/scripts/01_genome_toolkit.R` |
| Fig. 1 | `01_genome_toolkit/figures/main/fig1d_gc_distribution`  | `01_genome_toolkit/scripts/01_genome_toolkit.R` |
| Fig. 1 | `01_genome_toolkit/figures/main/fig2a_methylation_toolkit_presence`  | `01_genome_toolkit/scripts/01_genome_toolkit.R` |
| Fig. 2 | `02_landscape/figures/main/fig2a_global_methylation_per_sample`  | `02_landscape/scripts/02_landscape.R` |
| Fig. 2 | `02_landscape/figures/main/fig2e_region_methylation`  | `02_landscape/scripts/02_landscape.R` |
| Fig. 3 | `02_landscape/figures/main/fig2f_genebody_methylation_decile_blastema`  | `02_landscape/scripts/02_landscape.R` |
| Fig. 3 | `02_landscape/figures/main/fig2g_region_decile_metagene_blastema`  | `02_landscape/scripts/02_landscape.R` |
| Fig. 3 | `02_landscape/figures/main/fig2d_tss5kb_metagene_decile`  | `02_landscape/scripts/02_landscape.R` |
| Fig. 4 | `03_promoters/figures/main/fig3e_promoter_cpg_oe_human_vs_dlaeve`  | `03_promoters/scripts/03_promoters.R` |
| Fig. 4 | `03_promoters/figures/main/fig3b_promoter_oe_distribution_by_class`  | `03_promoters/scripts/03_promoters.R` |
| Fig. 4 | `03_promoters/figures/main/fig3d_metagene_by_promoter_class`  | `03_promoters/scripts/03_promoters.R` |
| Fig. 5 | `08_motifs/figures/supplementary/figS8_promoter_weber_motif_enrichment`  | `08_motifs/scripts/08_motifs.R` |
| Fig. 5 | `03_promoters/figures/main/fig3g_dlaeve_weber_class_go`  | `03_promoters/scripts/03_promoters.R` |
| Fig. 5 | `03_promoters/figures/supplementary/figS3_human_weber_class_go`  | `03_promoters/scripts/03_promoters.R` |
| Fig. 6 | `04_TEs/figures/main/fig4a_te_methylation_by_class_bodywall`  | `04_TEs/scripts/04_TEs.R` |
| Fig. 6 | `04_TEs/figures/main/fig4b_te_methylation_by_class_location_bodywall`  | `04_TEs/scripts/04_TEs.R` |
| Fig. 6 | `04_TEs/figures/main/fig4c_te_age_by_class_location_bodywall`  | `04_TEs/scripts/04_TEs.R` |
| Fig. 7 | `05_differential/figures/main/fig5a_dmp_volcano`  | `05_differential/scripts/05_differential.R` |
| Fig. 7 | `05_differential/figures/main/fig5d_dmr_region_pie`  | `05_differential/scripts/05_differential.R` |
| Fig. 7 | `05_differential/figures/main/fig5e2_dmr_region_enrichment`  | `05_differential/scripts/05_differential.R` |
| Fig. 7 | `05_differential/figures/main/fig5h_dmp_go_dotplot`  | `05_differential/scripts/05_differential.R` |
| Fig. 8 | `05_differential/figures/supplementary/fig5j_dmp_dmr_de_venn`  | `05_differential/scripts/05_differential.R` |
| Fig. 9 | `07_wgcna/figures/main/fig7a_module_dmp_fisher`  | `07_wgcna/scripts/07_wgcna.R` |
| Fig. 9 | `07_wgcna/figures/main/fig7c_eigengene_scores_tail`  | `07_wgcna/scripts/07_wgcna.R` |
| Fig. 10 | `08_motifs/figures/main/fig8_umr_promoter_homer_motifs`  | `08_motifs/scripts/08_motifs.R` |
| Fig. 10 | `08_motifs/figures/supplementary/figS8_lmr_umr_region_pie`  | `08_motifs/scripts/08_motifs.R` |
| Fig. S1 | `01_genome_toolkit/figures/supplementary/figS_dnmt3_absence`  | `01_genome_toolkit/scripts/01_genome_toolkit.R` |
| Fig. S2 | `01_genome_toolkit/figures/supplementary/figS_uhrf_domains`  | `01_genome_toolkit/scripts/01_genome_toolkit.R` |
| Fig. S3 | `02_landscape/figures/supplementary/figS_genomewide_1mb`  | `02_landscape/scripts/02_landscape.R` |
| Fig. S3 | `02_landscape/figures/supplementary/figS_genomewide_1mb_rolling` (c) | - |
| Fig. S4 | `02_landscape/figures/supplementary/figS_mt_methylation_3groups`  | `02_landscape/scripts/02_landscape.R` |
| Fig. S5 | `02_landscape/figures/supplementary/figS_region_decile_metagene_bodywall`  | `02_landscape/scripts/02_landscape.R` |
| Fig. S6 | `02_landscape/figures/supplementary/figS_tss5kb_delta_metagene`  | `02_landscape/scripts/02_landscape.R` |
| Fig. S7 | `03_promoters/figures/supplementary/figS3_weber_class_basal_expression`  | `03_promoters/scripts/03_promoters.R` |
| Fig. S7 | `03_promoters/figures/supplementary/figS3_weber_class_meth_state_expression`  | `03_promoters/scripts/03_promoters.R` |
| Fig. S8 | `08_motifs/figures/supplementary/figS8_human_promoter_weber_motif_enrichment`  | `08_motifs/scripts/08_motifs.R` |
| Fig. S8 | `08_motifs/figures/supplementary/figS8_hcp_motif_human_vs_dlaeve`  | `08_motifs/scripts/08_motifs.R` |
| Fig. S9 | `04_TEs/figures/supplementary/figS4_te_methylation_by_class_wgbs_tail`  | `04_TEs/scripts/04_TEs.R` |
| Fig. S9 | `04_TEs/figures/supplementary/figS4_te_methylation_by_class_location_wgbs_tail`  | `04_TEs/scripts/04_TEs.R` |
| Fig. S9 | `04_TEs/figures/supplementary/figS4_te_age_by_class_location_wgbs_tail`  | `04_TEs/scripts/04_TEs.R` |
| Fig. S10 | `06_decoupling/figures/supplementary/figS6_hcp_dmr_URE`  | `06_decoupling/scripts/06_decoupling.R` |
| Fig. S10 | `06_decoupling/figures/supplementary/figS6_hcp_dmr_Kctd4`  | `06_decoupling/scripts/06_decoupling.R` |
| Fig. S10 | `06_decoupling/figures/supplementary/figS6_hcp_dmr_LOC_00014495`  | `06_decoupling/scripts/06_decoupling.R` |
| Fig. S10 | `06_decoupling/figures/supplementary/figS6_hcp_dmr_SHR2`  | `06_decoupling/scripts/06_decoupling.R` |
| Fig. S11 | `05_differential/figures/supplementary/fig5l_gene_known_unknown_pie`  | `05_differential/scripts/05_differential.R` |
| Fig. S11 | `01_genome_toolkit/figures/supplementary/figS_gene_de_volcano`  | `01_genome_toolkit/scripts/01_genome_toolkit.R` |
| Fig. S12 | `06_decoupling/figures/supplementary/figS6_dmr_unc_9`  | `06_decoupling/scripts/06_decoupling.R` |
| Fig. S12 | `06_decoupling/figures/supplementary/figS6_dmr_PDLIM3`  | `06_decoupling/scripts/06_decoupling.R` |
| Fig. S12 | `06_decoupling/figures/supplementary/figS6_dmr_Mmp16`  | `06_decoupling/scripts/06_decoupling.R` |
| Fig. S12 | `06_decoupling/figures/supplementary/figS6_dmr_Chrdl2`  | `06_decoupling/scripts/06_decoupling.R` |
| Fig. S12 | `06_decoupling/figures/supplementary/figS6_dmr_LOC_00015983`  | `06_decoupling/scripts/06_decoupling.R` |
| Fig. S13 | `07_wgcna/figures/main/fig7b_module_go_enrichment`  | `07_wgcna/scripts/07_wgcna.R` |
| Fig. S14 | `01_genome_toolkit/figures/supplementary/figS_tf_tf_annotation_workflow`  | `01_genome_toolkit/scripts/01_genome_toolkit.R` |
| Fig. S15 | `01_genome_toolkit/figures/supplementary/figS_tf_tf_family_complement`  | `01_genome_toolkit/scripts/01_genome_toolkit.R` |
| Fig. S16 | `08_motifs/figures/supplementary/figS8_promoter_weber_gc`  | `08_motifs/scripts/08_motifs.R` |
| Fig. S17 | `03_promoters/figures/supplementary/figS3_ap2_domain`  | `03_promoters/scripts/03_promoters.R` |

(c) No script in this repository writes this file.

## Data availability

| Data | Accession |
|---|---|
| WGBS reads, control and amputated tail | NCBI SRA, BioProject PRJNA1035784 (SRR41171582 to SRR41171585) |
| RNA-seq, tail | PRJNA1035784 (SRR26669388 to SRR26669394) |
| RNA-seq, body wall | PRJNA1035784 (SRR26944018 to SRR26944027) |
| RNA-seq, head, juvenile and ovotestis | BioProject PRJNA1213857 |
| Processed per-CpG methylation calls (WGBS tails; PacBio HiFi body wall) | NCBI GEO GSE356572 and GSE356574 |
| Genome assembly | GCA_051403575 |

## How to run

The code was written for, and runs on, the Fénix cluster (LAVIS-UNAM, SLURM).

```bash
cd dleave_methylation          # the repository root
bash run_all.slurm             # submits steps 01 to 08; each starts when the previous one has finished without error
```

A single step: `sbatch 03_promoters/jobs/03_promoters.slurm`, from the repository root, with `logs/` present.
The launchers take the repository root from the folder the job is submitted from.

Inputs are read from absolute paths on the cluster. Each such line in the scripts and launchers carries the comment
`cluster path: edit to run elsewhere`, and the header of every script says how many there are.

One input of step 05 is optional: the OMArk list of conserved proteins without annotation. When that file is
absent, the two conserved-unknown columns of `05_differential/data/biotype_annotation_feature_counts.tsv` are empty and
`conserved_unknown_dmp_dmr.tsv` is not written. The manuscript does not report this set.

## Software and hardware

R 4.4.1. Package versions per step are in `software_versions/sessionInfo_<step>.txt`; modules and external tools are in
`software_versions/cluster_software.txt`. The table above gives what each job requests.

## Contact and licence

Questions: open an issue in this repository, or write to the corresponding authors named in the manuscript.
Code is released under the MIT licence (`LICENSE`). To cite it, see `CITATION.cff`.
