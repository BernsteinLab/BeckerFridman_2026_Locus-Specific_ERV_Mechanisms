#!/bin/bash
# Count number of ERVs per "targeted clade" that are covered in a set of NanoMAP experiments

### First must have run Step #2 of ERV NanoMAP analysis pipeline, to call "Covered ERV Domains" for each NanoMAP experiment
# ../../R10.4.1_Post-basecalling_Pipeline/2_call_covered_ERV_domains.sh ${EXPERIMENT_NAME}.filtered.sorted.bgr > call_covered_ERV_domains_${EXPERIMENT_NAME}.log 2>&1
#		-> produces list of ERVs with a Covered ERV domain overlapping either end:
#			"ListOfCoveredERVs.ProvirusesAndERV-intRepeats.8XCoverageAtEitherEnd.AtLeast1kb.[EXPERIMENT_NAME].txt"
# mkdir -p data && mv ListOfCoveredERVs.ProvirusesAndERV-intRepeats.8XCoverageAtEitherEnd.AtLeast1kb.*.txt data/

cd data/

# Script runs on all "ListOfCoveredERV*.txt" files in the directory:
Python3 ../count_ervs_per_clade.py > Summary_CoveredERVsPerExperiment_CountsPerTargetedClade.txt

# NOTE: this script will also run on the list of all ERVs (to count the total number of ERVs per clade)
#		"List_of_ERV_Proviruses.15TargetedFamilies.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.OnlyMainChromosomes.SimplifiedNames.V2annotations.sorted.txt"
# in order to calculate the percentage of ERVs covered per clade.
