"""
Process an ENCODE bedMethyl (.bed.gz) file into a strand-merged, coverage-filtered
BED-like TSV of CpG methylation values.

ENCODE bed9+ column layout (14 columns, 0-based half-open intervals):
    chrom  chromStart  chromEnd  name  score  strand
    thickStart  thickEnd  itemRgb  coverage  percentMethylation
    refGenotype  sampleGenotype  qualityScore

Usage:
    python ENCODE_WGBS_processing.py input.bed.gz
    python ENCODE_WGBS_processing.py input.bed.gz --output out.bed.gz --cov-min 10

Dependencies:
    pip install pandas numpy
"""

import argparse
import gzip
import pandas as pd
import numpy as np
from pathlib import Path


# -----------------------------
# Reader  (ENCODE bedMethyl)
# -----------------------------
def read_encode_bedmethyl(fp: str) -> pd.DataFrame:
    """
    Read an ENCODE WGBS bed9+ file (gzipped or plain).

    Skips track/browser/# header lines, reads only the columns we need
    (chrom, start, end, strand, coverage, percentMethylation), and derives
    mC and uC so the rest of the pipeline can sum counts across strands.
    """
    if not Path(fp).exists():
        raise FileNotFoundError(f"File not found: {fp}")

    # Count track/browser/# header lines to skip without loading the file.
    # Joining the whole file into a StringIO first causes OOM on large inputs.
    opener = gzip.open if str(fp).endswith((".gz", ".bgz")) else open
    n_skip = 0
    with opener(fp, "rt") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                n_skip += 1
            else:
                break

    # Read only the 6 columns we actually use (by index, file has 14 total)
    #   0=chrom  1=start  2=end  5=strand  9=coverage  10=pct_meth
    dt = pd.read_csv(
        fp,
        sep="\t",
        header=None,
        skiprows=n_skip,
        usecols=[0, 1, 2, 5, 9, 10],
        names=["chr", "start", "end", "strand", "cov", "pct_meth"],
        dtype={"chr": str, "start": int, "end": int,
               "strand": str, "cov": int, "pct_meth": float},
    )

    # Derive mC / uC from coverage and percent methylation
    dt["mC"] = (dt["cov"] * dt["pct_meth"] / 100).round().astype(int)
    dt["uC"] = dt["cov"] - dt["mC"]

    return dt[["chr", "start", "end", "strand", "mC", "uC", "cov"]]


# -----------------------------
# Merge +/- strands
# -----------------------------
def merge_cpg_strands(dt: pd.DataFrame) -> pd.DataFrame:
    """
    Collapse + and - strand rows for the same CpG dyad into a single row.

    BED coordinates are 0-based, so the - strand C at [start, start+1) is
    the complement of the + strand C at [start-1, start). Shifting - strand
    start by -1 aligns both strands to the same dyad coordinate. Read counts
    are then summed across strands.
    """
    dt = dt.copy()

    # Dyad key: align - strand to its + strand partner
    dt["cpg_start"] = np.where(dt["strand"] == "-", dt["start"] - 1, dt["start"])

    merged = (
        dt.groupby(["chr", "cpg_start"], sort=False)
        .agg(mC=("mC", "sum"), uC=("uC", "sum"))
        .reset_index()
    )

    merged["cov"]  = merged["mC"] + merged["uC"]
    merged["beta"] = np.where(merged["cov"] > 0, merged["mC"] / merged["cov"], np.nan)
    merged["end"]  = merged["cpg_start"] + 1   # 1-bp BED interval for the CpG C
    merged = merged.rename(columns={"cpg_start": "start"})
    merged = merged.sort_values(["chr", "start"]).reset_index(drop=True)

    return merged[["chr", "start", "end", "mC", "uC", "cov", "beta"]]


# -----------------------------
# Filter cov >= threshold
# -----------------------------
def filter_cov_and_report(dt: pd.DataFrame, cov_min: int = 10):
    """
    Remove CpG sites with fewer than cov_min supporting reads.
    Returns a dict with 'filtered' DataFrame and a printed stats summary.
    """
    n_total = len(dt)
    n_excl  = int((dt["cov"] < cov_min).sum())
    n_keep  = n_total - n_excl

    print(
        f"  Sites total:    {n_total:>10,}\n"
        f"  Excluded (<{cov_min}): {n_excl:>10,}  ({100*n_excl/n_total:.1f}%)\n"
        f"  Kept (>={cov_min}):  {n_keep:>10,}  ({100*n_keep/n_total:.1f}%)"
    )

    return dt[dt["cov"] >= cov_min].reset_index(drop=True)


# -----------------------------
# Save as BED-like TSV
# -----------------------------
def save_bed_tsv(dt: pd.DataFrame, out_path: str) -> None:
    """
    Write a BED-like TSV with a header line.
    Columns: chrom  start  end  name  score  strand  mC  uC  cov  beta

    start/end are 0-based half-open (standard BED).
    name = 'CpG', score = min(cov*10, 1000) mirroring ENCODE convention,
    strand = '.' because both strands have been merged.
    """
    out = pd.DataFrame({
        "chrom":  dt["chr"],
        "start":  dt["start"],
        "end":    dt["end"],
        "name":   "CpG",
        "score":  dt["cov"].clip(upper=1000),
        "strand": ".",
        "mC":     dt["mC"],
        "uC":     dt["uC"],
        "cov":    dt["cov"],
        "beta":   dt["beta"].round(4),
    })

    compress = "gzip" if str(out_path).endswith(".gz") else None
    out.to_csv(out_path, sep="\t", index=False, compression=compress)
    print(f"Saved → {out_path}")


# -----------------------------
# CLI
# -----------------------------
def parse_args():
    p = argparse.ArgumentParser(
        description="Merge CpG strands and filter by coverage from an ENCODE bedMethyl file."
    )
    p.add_argument("input", help="ENCODE bedMethyl file (.bed.gz or .bed)")
    p.add_argument(
        "--output", "-o",
        default=None,
        help="Output path (default: <input_stem>_cpg_cov<N>.bed.gz)",
    )
    p.add_argument(
        "--cov-min", "-c",
        type=int,
        default=10,
        help="Minimum read coverage to keep a CpG site (default: 10)",
    )
    return p.parse_args()


# -----------------------------
# Main
# -----------------------------
if __name__ == "__main__":
    args = parse_args()

    # Derive default output path from input name
    if args.output is None:
        stem = Path(args.input).name
        for suffix in (".bed.gz", ".bed.bgz", ".bed"):
            if stem.endswith(suffix):
                stem = stem[: -len(suffix)]
                break
        args.output = f"{stem}_cpg_cov{args.cov_min}.bed.gz"

    print(f"Reading:  {args.input}")
    dt = read_encode_bedmethyl(args.input)
    print(f"  {len(dt):,} rows loaded")

    print("Merging +/- strands...")
    dt = merge_cpg_strands(dt)
    print(f"  {len(dt):,} CpG dyads after merging")

    print(f"Filtering coverage >= {args.cov_min}...")
    dt = filter_cov_and_report(dt, cov_min=args.cov_min)

    save_bed_tsv(dt, args.output)
