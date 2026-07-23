#!/usr/bin/env python3
"""
Merge per-sample SQuIRE count files into DESeq2-ready matrices.

Produces up to three output files in --output_dir:
  squire_locus_counts.tsv     (from _TEcounts.txt files)
  squire_subfamily_counts.tsv (from _subFcounts.txt files)
  squire_gene_counts.tsv      (from _refGenecounts.txt files, if provided)
"""
import argparse
import os
import pandas as pd


def _sample_name(filepath, suffix):
    """Extract sample name by stripping the trailing suffix from the filename."""
    return os.path.basename(filepath)[: -len(suffix)]


def _read_count_file(filepath):
    """Return a Series (feature -> count) from a squire Count output file."""
    df = pd.read_csv(filepath, sep="\t", comment="#", header=0, index_col=0)
    # squire Count files have exactly one numeric column after the feature index
    return df.iloc[:, 0]


def _combine(file_list, suffix, output_path):
    frames = {}
    for fp in file_list:
        sample = _sample_name(fp, suffix)
        frames[sample] = _read_count_file(fp)
    matrix = pd.DataFrame(frames).fillna(0).astype(int)
    matrix.index.name = "feature"
    matrix.to_csv(output_path, sep="\t")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--locus_files", nargs="+", required=True,
                        help="Per-sample *_TEcounts.txt files from squire Count")
    parser.add_argument("--subfamily_files", nargs="+", required=True,
                        help="Per-sample *_subFcounts.txt files from squire Count")
    parser.add_argument("--gene_files", nargs="+", required=False,
                        help="Per-sample *_refGenecounts.txt files from squire Count")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    _combine(args.locus_files,    "_TEcounts.txt",     os.path.join(args.output_dir, "squire_locus_counts.tsv"))
    _combine(args.subfamily_files, "_subFcounts.txt",  os.path.join(args.output_dir, "squire_subfamily_counts.tsv"))
    if args.gene_files:
        _combine(args.gene_files, "_refGenecounts.txt", os.path.join(args.output_dir, "squire_gene_counts.tsv"))


if __name__ == "__main__":
    main()
