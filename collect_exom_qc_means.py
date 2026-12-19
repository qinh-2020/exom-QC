#!/usr/bin/env python3

import argparse
from pathlib import Path
import pandas as pd


def main():

    parser = argparse.ArgumentParser(
        description="Collect QC summaries from all EXOM runs and calculate mean QC metrics."
    )

    parser.add_argument(
        "-i",
        "--input-dir",
        required=True,
        help="Root directory containing EXOM run folders"
    )

    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output TSV file"
    )

    args = parser.parse_args()

    root_dir = Path(args.input_dir)
    output_file = Path(args.output)

    rows = []
    original_column_order = []

    qc_files = sorted(root_dir.glob("*/blood-samples/*_qc_summary.tsv"))

    print(f"Found {len(qc_files)} QC summary files")

    for qc_file in qc_files:

        run_name = qc_file.stem.replace("_qc_summary", "")

        try:
            df = pd.read_csv(qc_file, sep="\t")

            # Capture column order from the first readable input file
            if not original_column_order:
                original_column_order = [col for col in df.columns if col != "sample"]

            # Treat every column except the sample identifier as a QC metric.
            metric_columns = [col for col in df.columns if col != "sample"]

            numeric_df = df[metric_columns].copy()
            for col in metric_columns:
                numeric_df[col] = pd.to_numeric(
                    numeric_df[col]
                    .astype(str)
                    .str.strip()
                    .str.replace(",", ".", regex=False),
                    errors="coerce"
                )

            # Exclude only columns that contain no numeric values at all.
            numeric_df = numeric_df.dropna(axis=1, how="all")

            if numeric_df.empty:
                print(f"WARNING: No numeric columns in {qc_file}")
                continue

            means = numeric_df.mean()

            row = {
                "run": run_name
            }

            row.update(means.to_dict())

            rows.append(row)

        except Exception as e:
            print(f"ERROR processing {qc_file}: {e}")

    summary = pd.DataFrame(rows)

    # Reorder columns to match the input file sequence (retaining 'run' as first column)
    final_columns = ["run"] + [col for col in original_column_order if col in summary.columns]
    
    # Add any extra metrics that weren't in the first file to the end
    extra_cols = [col for col in summary.columns if col not in final_columns]
    final_columns.extend(extra_cols)

    summary = summary.reindex(columns=final_columns)
    summary.sort_values("run", inplace=True)

    summary.to_csv(
        output_file,
        sep="\t",
        index=False,
        float_format="%.4f"
    )

    print(f"Wrote {len(summary)} runs to {output_file}")


if __name__ == "__main__":
    main()
