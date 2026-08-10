# ChromBPNet analysis of ERV promoter accessibility

Bias-factorized deep learning models of ATAC-seq accessibility, used to predict accessibility over
individual ERV promoters and to attribute that accessibility to specific transcription factor motifs.

Models were trained with [ChromBPNet](https://github.com/kundajelab/chrombpnet) following the
[official tutorial](https://github.com/kundajelab/chrombpnet/wiki), run from the
`kundajelab/chrombpnet:latest` docker image on a GCP virtual machine with an NVIDIA T4 GPU.

## Pipeline

`example_ChromBPNet.sh` runs the full pipeline and documents the `docker run` invocation. Shared
paths, ENCODE accessions, and parameters live in `config.sh`, which every step sources; edit that
file rather than the individual scripts.

| Step | Script | Tutorial page |
|---|---|---|
| 1 | `1_download_inputs.sh` — ENCODE ATAC-seq BAMs, MACS2 peak calls, hg38 reference, blacklist | Download test data |
| 2 | `2_preprocess_inputs.sh` — merge replicates, filter blacklist, define folds, GC-matched non-peaks | Preprocessing |
| 3 | `3_train_bias_model.sh` — `chrombpnet bias pipeline` (Tn5 enzymatic bias; HCT116 only) | Training bias model |
| 4 | `4_train_chrombpnet_model.sh` — `chrombpnet pipeline` (bias-factorized model) | Training bias-factorized ChromBPNet |
| 5 | `5_predict_ERV_accessibility.sh` — `chrombpnet pred_bw` over ERV promoter windows | Prediction bigwigs |
| 6 | `6_ERV_contribution_scores.sh` — `chrombpnet contribs_bw` (DeepSHAP attributions) | Contribution score bigwigs |

Two notebooks bracket the prediction steps:

- `ChromBPNet_Prediction_Coordinate_Generation.ipynb` — builds the BED10 region files consumed by
  steps 5 and 6. ChromBPNet takes 2,114 bp of sequence and predicts a 1,000 bp profile centered on
  `start + column 10`, so column 10 carries the offset of the window center from the region start.
  Windows are placed 500 bp into the ERV and 500 bp into a 1 kb upstream window, accounting for
  strand, plus the HERVK #7 upstream promoter. A second file omits the upstream windows and is used
  for contribution scores.
- `ChromBPNet_nucleotide_logo.ipynb` — reads `projected_shap` out of the contribution score `.h5`
  and renders scaled nucleotide logos with `logomaker` for visual seqlet identification and JASPAR
  motif matching.

## Inputs

ATAC-seq data are isogenic replicates of filtered BAMs from ENCODE, with the matching MACS2
pseudoreplicated peak calls:

| Cell line | ATAC-seq BAMs | Peaks |
|---|---|---|
| HCT116 | ENCFF724QHH, ENCFF927YUB | ENCFF296ZZB |
| A549 | ENCFF607DTB, ENCFF616DYV, ENCFF701BDT | ENCFF899OMR |

The hg38 reference (`GRCh38_no_alt_analysis_set_GCA_000001405.15`), chromosome sizes
(`GRCh38_EBV.chrom.sizes`), and blacklist (ENCFF356LFX) also come from ENCODE.

Peak calls are filtered against the blacklist extended by 1,057 bp on both sides, so that no 2,114 bp
model input window can reach into a blacklisted region. Training uses chromosome fold 0
(test `chr1 chr3 chr6`, validation `chr8 chr20`) with GC-matched non-peak background regions.

## Provenance

The `chrombpnet`, `samtools`, and `bedtools` invocations, the ENCODE download URLs, and the fold 0
chromosome assignment follow the [ChromBPNet tutorial](https://github.com/kundajelab/chrombpnet/wiki),
which each script cites in its header. Substituted for this study are the HCT116 and A549 accessions,
the reuse of one bias model across both lines, the NanoMAP SNV-corrected genomes, and the ERV promoter
window definitions in steps 5–6.

## Notes

Tn5 transposition bias is cell-type agnostic, so step 3 is run once on HCT116 and that single bias
model is reused for bias correction in both the HCT116 and A549 ChromBPNet models. `-b` means the bias
*threshold factor* in `chrombpnet bias pipeline` (0.5 for ATAC) but a bias *model path* in
`chrombpnet pipeline` — an easy flag to transpose between steps 3 and 4.

Both QC reports must be read before proceeding: the bias model should learn the Tn5 motif and no TF
motifs, and the bias-corrected model should learn TF motifs and retain no residual Tn5 bias.

Steps 5 and 6 predict on the NanoMAP SNV-corrected reference genomes rather than hg38, so that
non-reference sequence variation in each cell line is accounted for. Those genomes are built by
`../ERV_NanoMAP/Sequence_Correction_using_Variants/alternatereference.sh` from Clair3 homozygous SNV calls.

`chrombpnet modisco_motifs` is deprecated upstream; de novo motif discovery should use
[tfmodisco-lite](https://github.com/jmschrei/tfmodisco-lite) directly.
