#!/usr/bin/env python
# original Author: dfridman
#
# Two-sided Mann-Whitney U test of per-region summed signal between the two
# region groups of a deepTools computeMatrix (scale-regions) matrix.
#
# Usage: python profile_significance.py <matrix.mat.gz> <start_bin>:<end_bin>
#   Bins are 0-based and end-exclusive. With 1 kb flanks, a 1 kb body and
#   10 bp bins: 0:100 upstream, 100:200 body, 200:300 downstream.

import sys
import gzip
import json
import pandas as pd
from scipy.stats import mannwhitneyu

matrix = sys.argv[1]
start, end = map(int, sys.argv[2].split(':'))

with gzip.open(matrix, 'rt') as f:
    header = json.loads(f.readline()[1:])
mat = pd.read_csv(matrix, sep='\t', skiprows=1, header=None)

# first 6 columns are BED fields; group rows come from the header, not counts
signal = mat.iloc[:, 6 + start:6 + end].sum(axis=1)
b = header['group_boundaries']
test, control = signal.iloc[b[0]:b[1]], signal.iloc[b[1]:b[2]]

stat, p = mannwhitneyu(test, control, alternative='two-sided')
print(f"{header['group_labels'][0]} (n={len(test)}) vs. "
      f"{header['group_labels'][1]} (n={len(control)}): U = {stat:g}, p = {p:.3g}")
