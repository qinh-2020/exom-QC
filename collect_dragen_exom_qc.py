#!/usr/bin/env python3

import csv
import glob
import gzip
import os
from collections import defaultdict

out_cols = [
    "sample",
    "total_input_reads",
    "q30_bases_pct",
    "mapped_reads_pct",
    "duplicate_marked_reads_pct",
    "mapq40_pct",
    "insert_size_mean",
    "insert_size_median",
    "mean_depth_over_QC_region",
    "at_dropout",
    "gc_dropout",
    "number_of_segments",
    "total_variants_prefilter",
    "titv_ratio_prefilter",
    "total_variants_postfilter",
    "titv_ratio_postfilter",
    "CNV",
]

data = defaultdict(dict)


def sample_from_filename(filename):
    base = os.path.basename(filename)
    return base.split(".GRCh38")[0]


def read_csv_rows(filename):
    with open(filename, newline="") as f:
        return list(csv.reader(f))


def get_metric(rows, section, metric, value_col=3):
    for row in rows:
        if len(row) > value_col and row[0] == section and row[2] == metric:
            return row[value_col]
    return "NA"


# mapping metrics
for f in glob.glob("*.mapping_metrics.csv"):
    sample = sample_from_filename(f)
    rows = read_csv_rows(f)

    data[sample]["total_input_reads"] = get_metric(rows, "MAPPING/ALIGNING SUMMARY", "Total input reads", 3)
    data[sample]["q30_bases_pct"] = get_metric(rows, "MAPPING/ALIGNING SUMMARY", "Q30 bases", 4)
    data[sample]["mapped_reads_pct"] = get_metric(rows, "MAPPING/ALIGNING SUMMARY", "Mapped reads", 4)
    data[sample]["duplicate_marked_reads_pct"] = get_metric(rows, "MAPPING/ALIGNING SUMMARY", "Number of duplicate marked reads", 4)
    data[sample]["mapq40_pct"] = get_metric(rows, "MAPPING/ALIGNING SUMMARY", "Reads with MAPQ [40:inf)", 4)
    data[sample]["insert_size_mean"] = get_metric(rows, "MAPPING/ALIGNING SUMMARY", "Insert length: mean", 3)
    data[sample]["insert_size_median"] = get_metric(rows, "MAPPING/ALIGNING SUMMARY", "Insert length: median", 3)


# coverage metrics
for f in glob.glob("*.qc-coverage-region-1_coverage_metrics.csv"):
    sample = sample_from_filename(f)
    rows = read_csv_rows(f)

    data[sample]["mean_depth_over_QC_region"] = get_metric(
        rows,
        "COVERAGE SUMMARY",
        "Average alignment coverage over QC coverage region",
        3
    )


# GC metrics
for f in glob.glob("*.gc_metrics.csv"):
    sample = sample_from_filename(f)
    rows = read_csv_rows(f)

    data[sample]["at_dropout"] = get_metric(rows, "GC METRICS SUMMARY", "AT Dropout", 3)
    data[sample]["gc_dropout"] = get_metric(rows, "GC METRICS SUMMARY", "GC Dropout", 3)


# CNV metrics
for f in glob.glob("*.cnv_metrics.csv"):
    sample = sample_from_filename(f)
    rows = read_csv_rows(f)

    data[sample]["number_of_segments"] = get_metric(rows, "CNV SUMMARY", "Number of segments", 3)


# CNV calls: count all non-header records in each compressed CNV VCF
for f in glob.glob("*.cnv.vcf.gz"):
    sample = sample_from_filename(f)

    with gzip.open(f, "rt") as cnv_file:
        data[sample]["CNV"] = sum(
            1 for line in cnv_file if not line.startswith("#")
        )


# VC metrics
for f in glob.glob("*.vc_metrics.csv"):
    sample = sample_from_filename(f)
    rows = read_csv_rows(f)

    data[sample]["total_variants_prefilter"] = get_metric(rows, "JOINT CALLER PREFILTER", "Total", 3)
    data[sample]["titv_ratio_prefilter"] = get_metric(rows, "JOINT CALLER PREFILTER", "Ti/Tv ratio", 3)
    data[sample]["total_variants_postfilter"] = get_metric(rows, "JOINT CALLER POSTFILTER", "Total", 3)
    data[sample]["titv_ratio_postfilter"] = get_metric(rows, "JOINT CALLER POSTFILTER", "Ti/Tv ratio", 3)


with open("qc_summary.tsv", "w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=out_cols, delimiter="\t")
    writer.writeheader()

    for sample in sorted(data):
        row = {"sample": sample}
        for col in out_cols[1:]:
            row[col] = data[sample].get(col, "NA")
        writer.writerow(row)

print("Written: qc_summary.tsv")

