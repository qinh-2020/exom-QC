#!/usr/bin/env python3
import os
import glob

def parse_hsmetrics():
    # Find all target files in current folder
    metric_files = glob.glob("*_hsmetrics.txt")
    
    if not metric_files:
        print("No *_hsmetrics.txt files found in the current directory.")
        return

    output_file = "collated_hsmetrics.tsv"
    header_written = False

    with open(output_file, 'w') as out_f:
        for file_path in sorted(metric_files):
            # Extract sample name by stripping the common suffix
            sample_name = os.path.basename(file_path).replace("_hsmetrics.txt", "")
            
            with open(file_path, 'r') as in_f:
                lines = in_f.readlines()
                
            header_idx = None
            data_idx = None
            
            # Locate the METRICS CLASS block
            for idx, line in enumerate(lines):
                if line.startswith("## METRICS CLASS"):
                    header_idx = idx + 1
                    data_idx = idx + 2
                    break
            
            if header_idx is not None and data_idx < len(lines):
                # Split columns dynamically by whitespace
                headers = lines[header_idx].strip().split('\t')
                data_values = lines[data_idx].strip().split('\t')
                
                # Write global header row once
                if not header_written:
                    out_f.write("SAMPLE\t" + "\t".join(headers) + "\n")
                    header_written = True
                
                # Append data row for this sample
                out_f.write(f"{sample_name}\t" + "\t".join(data_values) + "\n")

    print(f"Success! Compiled data into: {output_file}")

if __name__ == "__main__":
    parse_hsmetrics()
