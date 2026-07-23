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


def _read_locus_counts(filepath):
    """Locus-level _TEcounts.txt: one row per (TE locus, overlapping transcript),
    so the same TE_ID can repeat with different partial counts. Sum per locus."""
    df = pd.read_csv(filepath, sep="\t", comment="#", header=0)
    return df.groupby("TE_ID")["tot_counts"].sum()


def _read_subfamily_counts(filepath):
    """Subfamily-level _subFcounts.txt: one row per subfamily already."""
    df = pd.read_csv(filepath, sep="\t", comment="#", header=0)
    return df.set_index("Subfamily:Family:Class")["tot_counts"]


_GENE_COLUMNS = ["chr", "start", "stop", "gene_id", "fpkm", "strand", "count", "transcript_id"]


def _read_gene_counts(filepath):
    """_refGenecounts.txt has no header row."""
    df = pd.read_csv(filepath, sep="\t", comment="#", header=None, names=_GENE_COLUMNS)
    return df.set_index("gene_id")["count"]


def _combine(file_list, suffix, reader, output_path):
    frames = {}
    for fp in file_list:
        sample = _sample_name(fp, suffix)
        frames[sample] = reader(fp)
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

    _combine(args.locus_files, "_TEcounts.txt", _read_locus_counts,
             os.path.join(args.output_dir, "squire_locus_counts.tsv"))
    _combine(args.subfamily_files, "_subFcounts.txt", _read_subfamily_counts,
             os.path.join(args.output_dir, "squire_subfamily_counts.tsv"))
    if args.gene_files:
        _combine(args.gene_files, "_refGenecounts.txt", _read_gene_counts,
                 os.path.join(args.output_dir, "squire_gene_counts.tsv"))


if __name__ == "__main__":
    main()
