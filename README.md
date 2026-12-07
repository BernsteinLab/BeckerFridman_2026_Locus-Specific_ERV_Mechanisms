# Genomic sources and regulatory determinants of tumor-specific endogenous retrovirus activation

Analysis code for Becker J.S.\*, Fridman D.\*, Jiang Q., Natarajan M., Dong K., Sun G., Lippincott I.E.,
Clauser K.R., Sellars M.C., Burn A., Casaní-Galdón S., Mattei E., Shoresh N., Wu C.J., Abelin J.G.,
Carr S.A., Burns K.H., Kaelin W.G. Jr., Bernstein B.E. (2026). \*Equal contribution.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17849169.svg)](https://doi.org/10.5281/zenodo.17849169)

## Summary

Endogenous retroviruses (ERVs) are repetitive elements whose transcriptional reactivation is
implicated in cancer, autoimmunity, and aging. Yet the role of individual ERVs in disease has been
difficult to ascertain given their abundance and repetitive nature. Here, we describe a targeted
long-read sequencing method that measures the sequence, methylation, and accessibility of thousands
of ERVs from families expressed in cancer. Remarkably, we find that only a minor fraction of ERVs,
~1% in any given cancer line, have accessible promoters that initiate transcription. Their activity
is explained by sequence motifs for lineage- and growth-related transcription factors, lost from
closely related family members, and by permissive chromatin. We show that transcripts initiated from
competent ERV promoters are translated into antigenic peptides and predict immune infiltration.
Together, we identify a small subset of ERVs that likely drive tumor immunogenicity and their
regulatory determinants in cancer, which could guide development of clinical biomarkers and
immunotherapies.

## Contents

Analysis directories are grouped into six top-level folders. Paths in each section below are
relative to that folder.

### `Custom_ERV_Annotations/`
- `annotate_ERV_proviruses.sh` - pipeline for custom annotation of ERV proviruses by stitching together RepeatMasker LTR repeats
- `annotations/LTR.elements.hg38_RepeatMasker_2021-08-13.bed` - input BED file of LTR repeats from hg38 RepeatMasker

### `ERV_NanoMAP/`
Note: Code for Basecalling and Post-basecalling pipelines was partly adapted from prior work (Battaglia et al, 2022 Nature Genetics - see https://github.com/BernsteinLab/targetedNOMe_2022 by kdong2395).
- `ERV_NanoMAP_analysis/Basecalling/` — WDL workflows for GPU basecalling (Dorado, Guppy)
- `ERV_NanoMAP_analysis/R10.4.1_Post-basecalling_Pipeline/` — read filtering, CpG/GpC methylation calling, covered-domain calling, accessibility signal, per-ERV promoter accessibility z-scores, quantifying CpG methylation over ERV promoters; `example_R10.4.1.sh` runs the full pipeline
- `ERV_NanoMAP_analysis/R9.4.1_Post-basecalling_Pipeline/` — equivalent pipeline for R9.4.1 chemistry (Nanopolish), plus methylation visualization
- `ERV_NanoMAP_analysis/Sequence_Correction_using_Variants/` — calling non-reference variants with Clair3; preparing NanoMAP-corrected reference genomes and ERV sequences
- `ERV_NanoMAP_analysis/Statistics_NanoMAP_Coverage/` — assay QC (read lengths, on-target rates, coverage)
- `ERV_NanoMAP_analysis/Untargeted_NanoMAP/DividingCoveredDomains_intoSubgenomes/` — dividing the covered genomic regions among 'sub-genomes' of roughly equal size (to enable parallelization for genome-wide NanoMAP accessibility analysis)
- `Guide_Design_Pipeline_for_NanoMAP_library/` — design of the pooled 64-sgRNA library targeting 9 ERV clades
- `benchmarking/` — validation of NanoMAP against orthogonal assays: CpG methylation vs. ENCODE WGBS (A549),
  accessibility vs. ENCODE ATAC-seq over 500 bp windows in peaks (HCT116), and accessibility vs. Fiber-seq FIRE scores
  over ENCODE cCREs and ERV proviruses (GM12878); `ENCODE_WGBS_processing.py` prepares strand-merged, coverage-filtered bedMethyl tables.

### `Sequence_and_Motif_Analysis/`
- `MSA_and_Phylogenetic_Analysis/` — MAFFT/PRANK alignment and ML phylogeny of HERVH LTR7-type 5'LTRs
- `Competent_annotation/` — BLAST identification of the 44 bp LTR7 insertion and classification of competent HERVH and solo-LTR7 loci by intact KLF/TEAD motifs
- `Sequence_Variation_Rate_from_Consensus/` — per-nucleotide variation relative to the accessible-locus consensus
- `HERVK_accessibility_by_HNF1_motif/` — filtering of NanoMAP accessibility data for HERVK LTR5_Hs promoters classified by HNF1 motif status
- `AP1_Motif_Analysis/` — FIMO AP-1 motif calling in HERVIP (LTR10) promoters vs. accessibility
- `Custom_ORF_database/` — ORF translation of corrected ERV sequences for immunopeptidomics search
- `mappability/` — Umap k100 mappability over ERV promoters

### `ChromBPNet/` — sequence-to-function deep learning
- bias-factorized ChromBPNet models trained on ENCODE ATAC-seq (HCT116, A549): input preprocessing, Tn5 bias and bias-corrected model training, and predicted accessibility and DeepSHAP contribution scores over ERV promoters on NanoMAP-corrected genomes; `example_ChromBPNet.sh` runs the full pipeline
- `*.ipynb` — BED10 prediction windows over ERV 5' ends and upstream sequence; nucleotide contribution logos for seqlet identification and JASPAR motif matching

### `RNA_and_Chromatin_Analysis/`
- `alignment_and_filtering/` — STAR (TE-optimized) and Bowtie2 mapping with post-alignment processing
- `ATAC/` — unique-read peak calling and ATAC signal over ERV promoters;
  `weighted_mean.bedgraph.py` is a shared utility that takes the interval-length-weighted mean of a
  bedGraph signal over annotated features (also called by `Sequence_and_Motif_Analysis/mappability/`)
- `ChIP/` — aggregate ChIP-seq profiles over HERVH 5'LTRs for KLF5 and TEAD4 at competent vs.
  non-competent loci and H3K9me3 at accessible vs. closed competent HERVH loci
- `LongReadRNA_Analysis/` — PacBio Iso-Seq pipeline and quantification of ERV-initiated transcripts
- `SalmonTE_FamilyLevel/` — family-level TE quantification in CCLE lines
- `DNMT1i_Analysis/` — DESeq2 and figures for DNMT1 inhibitor (GSK3685032) vs. DMSO
- `TCGA_RNA_analysis/` — GDC download, reprocessing, featureCounts over ERVs and RefSeq exons, aggregate TPM across competent HERVH loci

### `Genetics_and_Tumor_Immunity/`
- `ImmuneQTL_analysis/` — ERV recombination polymorphisms from the Human Pangenome, LD proxy SNP identification, TCGA genotype–immune infiltration analysis, and per-cohort GSEA
- `immune_correlates/` — association of ERV expression with tumor immune infiltration.
  `Expression_by_Immune_Infiltrate_Correlation.py` computes per-locus Pearson/Spearman correlations
  between TPM and TIMER2.0 immune deconvolution scores with BH-adjusted p-values;
  `Immune_Infiltrate_Aggregate_HERVH_Analysis_Final.ipynb` relates aggregate competent- vs.
  readthrough-HERVH expression to immune infiltration in TCGA COAD (PCA, multivariable regression);
  `TCGA_COAD_Immune_Infiltrate_Heatmaps_R.ipynb` draws the per-locus correlation heatmaps;
  `Immune_cell_ERV_expression_FINAL.ipynb` quantifies ERV expression in ENCODE primary immune cells
  versus colon cancer lines; `GSVA_CCLE.ipynb` runs GSVA of immune gene sets across CCLE lines

## Data availability

ERV NanoMAP sequencing data are deposited in GEO under accession
[GSE311293](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311293). Archived code, NanoMAP
sequence variants (VCF), and NanoMAP-corrected ERV sequences (FASTA) for HCT116 and A549 are
available on Zenodo ([10.5281/zenodo.17849168](https://doi.org/10.5281/zenodo.17849168)). Short-read
and long-read RNA sequencing data generated for this study are available at GEO accessions GSE342280
and GSE342057, respectively. Public datasets reanalyzed here are listed in the STAR Methods Key Resources Table.

## Notes

Shell pipelines were written for the Broad Institute UGER cluster and contain scheduler directives
and absolute paths that must be edited for use elsewhere. Notebooks are Python with R steps
(DESeq2, GSVA) and operate on tables produced by the upstream pipelines. Tool versions are
specified in the STAR Methods.

Correspondence: bradley_bernstein@dfci.harvard.edu
