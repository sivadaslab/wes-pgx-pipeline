#!/usr/bin/env python3
"""
Regenerate Aldy_allele_calls.csv from raw .aldy files.
Reads column 4 (Major) from data rows instead of regex matching.
This fixes the loss of compound alleles and second alleles.

Usage:
    python3 regenerate_aldy_csv.py [aldy_results_dir]
"""

import os
import sys
import csv
import glob

ALDY_DIR = sys.argv[1] if len(sys.argv) > 1 else "/mnt/win_nfs/PGx/pgx_pipeline/output/results/aldy"

allele_csv = os.path.join(ALDY_DIR, "Aldy_allele_calls.csv")
allele_csv_old = allele_csv + ".old"

# Backup old file
if os.path.exists(allele_csv):
    os.rename(allele_csv, allele_csv_old)
    print(f"Backed up old CSV to {allele_csv_old}")

# Counters for reporting
total = 0
fixed = 0
heterozygous = 0

with open(allele_csv, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["Sample_ID", "Gene", "Allele_1", "Allele_2"])
    
    for sample_dir in sorted(glob.glob(os.path.join(ALDY_DIR, "*"))):
        if not os.path.isdir(sample_dir):
            continue
        
        sid = os.path.basename(sample_dir)
        
        for aldy_file in sorted(glob.glob(os.path.join(sample_dir, "*.aldy"))):
            gene = os.path.basename(aldy_file).replace(".aldy", "")
            
            # Check file has content
            if os.path.getsize(aldy_file) < 10:
                continue
            
            diplotype = None
            with open(aldy_file) as rf:
                for line in rf:
                    if line.startswith("#"):
                        continue
                    cols = line.strip().split("\t")
                    # Column 4 (index 3) = Major = full diplotype
                    if len(cols) >= 4 and "*" in cols[3]:
                        diplotype = cols[3].strip()
                        break
            
            if not diplotype:
                continue
            
            total += 1
            
            if "/" in diplotype:
                parts = diplotype.split("/")
                a1 = parts[0].strip()
                a2 = parts[1].strip()
                writer.writerow([sid, gene, a1, a2])
                
                if a1 != a2:
                    heterozygous += 1
                
                # Check if old parser would have missed this
                if os.path.exists(allele_csv_old):
                    # Simple check — would the old regex have matched?
                    if "+" in a1 or "+" in a2 or "." in a1 or "." in a2:
                        fixed += 1
            else:
                writer.writerow([sid, gene, diplotype.strip(), "-"])

print(f"\nRegenerated: {allele_csv}")
print(f"  Total calls: {total}")
print(f"  Heterozygous calls: {heterozygous}")
print(f"  Calls with compound notation (likely fixed): {fixed}")

# Compare old vs new
if os.path.exists(allele_csv_old):
    old_lines = open(allele_csv_old).readlines()
    new_lines = open(allele_csv).readlines()
    
    old_dict = {}
    for line in old_lines[1:]:  # skip header
        parts = line.strip().split(",")
        if len(parts) >= 4:
            key = (parts[0], parts[1])
            old_dict[key] = (parts[2], parts[3])
    
    new_dict = {}
    for line in new_lines[1:]:
        parts = line.strip().split(",")
        if len(parts) >= 4:
            key = (parts[0], parts[1])
            new_dict[key] = (parts[2], parts[3])
    
    changed = 0
    critical = 0
    print(f"\n  === CHANGES FROM OLD TO NEW ===")
    for key in new_dict:
        if key in old_dict:
            old_a1, old_a2 = old_dict[key]
            new_a1, new_a2 = new_dict[key]
            if old_a1 != new_a1 or old_a2 != new_a2:
                changed += 1
                # Critical: old had "-" but new has an actual allele
                if old_a2 == "-" and new_a2 != "-" and new_a1 != new_a2:
                    critical += 1
                    print(f"    *** CRITICAL: {key[0]}/{key[1]}")
                    print(f"        OLD: {old_a1} / {old_a2}")
                    print(f"        NEW: {new_a1} / {new_a2}")
    
    print(f"\n  Total changes: {changed}")
    print(f"  CRITICAL (lost heterozygous second allele): {critical}")
    print(f"  These {critical} samples had a DIFFERENT second allele that was lost by the old parser")

print("\nNext steps:")
print("  1. python3 normalize_consensus.py CONSENSUS_REPORT.csv CONSENSUS_REPORT_NORMALIZED.csv")
print("  2. Rscript PGx_All_Figures.R")
