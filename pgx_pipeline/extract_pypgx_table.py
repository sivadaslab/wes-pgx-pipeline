#!/usr/bin/env python3
"""Extract PyPGx diplotype table for all samples × target genes"""

import subprocess
import os
import csv
import glob

PYPGX_DIR = "/mnt/win_nfs/PGx/pgx_pipeline/output/results/pypgx"
ALDY_DIR = "/mnt/win_nfs/PGx/pgx_pipeline/output/results/aldy"
OUTPUT = "/home/claude/PGx_Diplotype_Table.csv"

# Target genes and their associated variants
TARGET_GENES = {
    "DPYD": "DPYD (*2A, *13, 2846A>T, HapB3, *4)",
    "CYP3A5": "CYP3A5 (*3, *6, *7)",
    "CYP3A4": "CYP3A4 (*22)",
    "ABCB1": "ABCB1 (3435T>C)",
}

# Collect all sample directories from PyPGx
pypgx_samples = sorted([
    d for d in os.listdir(PYPGX_DIR)
    if os.path.isdir(os.path.join(PYPGX_DIR, d))
    and not d.startswith(".")
    and d not in ("depth-of-coverage.zip", "control-statistics-VDR.zip", "bam_list.txt")
])

# Also collect from Aldy for cross-reference
aldy_samples = sorted([
    d for d in os.listdir(ALDY_DIR)
    if os.path.isdir(os.path.join(ALDY_DIR, d))
]) if os.path.isdir(ALDY_DIR) else []

# Merge sample lists
all_samples = sorted(set(pypgx_samples + aldy_samples))
print(f"Total samples: {len(all_samples)}")

# Extract PyPGx results
def get_pypgx_call(sample_dir, gene):
    """Read PyPGx results.zip for a gene"""
    results_zip = os.path.join(PYPGX_DIR, sample_dir, gene, "results.zip")
    if not os.path.exists(results_zip):
        return "", ""
    
    try:
        result = subprocess.run(
            ["pypgx", "print-data", results_zip],
            capture_output=True, text=True, timeout=10
        )
        if result.returncode != 0:
            return "", ""
        
        lines = result.stdout.strip().split("\n")
        if len(lines) < 2:
            return "", ""
        
        # Header: Genotype Phenotype ...
        cols = lines[1].split("\t")
        genotype = cols[1] if len(cols) > 1 else ""
        phenotype = cols[2] if len(cols) > 2 else ""
        return genotype, phenotype
    except Exception:
        return "", ""

# Extract Aldy results
def get_aldy_call(sample_dir, gene):
    """Read Aldy .aldy file"""
    aldy_file = os.path.join(ALDY_DIR, sample_dir, f"{gene}.aldy")
    if not os.path.exists(aldy_file):
        return ""
    
    try:
        with open(aldy_file) as f:
            content = f.read()
        import re
        match = re.search(r'(\*\S+)\s*/\s*(\*\S+)', content)
        if match:
            return f"{match.group(1)}/{match.group(2)}"
    except Exception:
        pass
    return ""

# Build the table
rows = []
genes = ["DPYD", "CYP3A5", "CYP3A4", "ABCB1"]

print("Extracting results...")
for i, sample in enumerate(all_samples):
    if (i+1) % 20 == 0:
        print(f"  {i+1}/{len(all_samples)}...")
    
    row = {"Sample": sample}
    
    for gene in genes:
        # PyPGx
        pypgx_geno, pypgx_pheno = get_pypgx_call(sample, gene)
        row[f"{gene}_PyPGx_Diplotype"] = pypgx_geno
        row[f"{gene}_PyPGx_Phenotype"] = pypgx_pheno
        
        # Aldy
        aldy_geno = get_aldy_call(sample, gene)
        row[f"{gene}_Aldy_Diplotype"] = aldy_geno
        
        # Flag specific alleles of interest
        combined = f"{pypgx_geno} {aldy_geno}".upper()
        
        if gene == "DPYD":
            row["Has_DPYD_2A"] = "YES" if "*2A" in combined else "NO"
            row["Has_DPYD_13"] = "YES" if "*13" in combined else "NO"
            row["Has_DPYD_4"] = "YES" if "*4" in combined else "NO"
            row["Has_DPYD_5"] = "YES" if "*5" in combined else "NO"
        elif gene == "CYP3A5":
            row["Has_CYP3A5_3"] = "YES" if "*3" in combined else "NO"
            row["Has_CYP3A5_6"] = "YES" if "*6" in combined else "NO"
            row["Has_CYP3A5_7"] = "YES" if "*7" in combined else "NO"
            # Determine CYP3A5 metabolizer status
            if "*3/*3" in pypgx_geno or "*3 / *3" in pypgx_geno or "*3/*3" in aldy_geno:
                row["CYP3A5_Status"] = "Poor Metabolizer"
            elif "*3" in combined and "*1" in combined:
                row["CYP3A5_Status"] = "Intermediate Metabolizer"
            elif "*1/*1" in pypgx_geno or "*1 / *1" in pypgx_geno or "*1/*1" in aldy_geno:
                row["CYP3A5_Status"] = "Normal Metabolizer (Expressor)"
            else:
                row["CYP3A5_Status"] = pypgx_pheno or "Unknown"
        elif gene == "CYP3A4":
            row["Has_CYP3A4_22"] = "YES" if "*22" in combined else "NO"
        elif gene == "ABCB1":
            pass  # ABCB1 may not have PyPGx/Aldy results
    
    rows.append(row)

# Define column order
fieldnames = ["Sample"]
for gene in genes:
    fieldnames.append(f"{gene}_PyPGx_Diplotype")
    fieldnames.append(f"{gene}_PyPGx_Phenotype")
    fieldnames.append(f"{gene}_Aldy_Diplotype")

# Add flag columns
fieldnames.extend([
    "Has_DPYD_2A", "Has_DPYD_13", "Has_DPYD_4", "Has_DPYD_5",
    "Has_CYP3A5_3", "Has_CYP3A5_6", "Has_CYP3A5_7", "CYP3A5_Status",
    "Has_CYP3A4_22",
])

# Write CSV
with open(OUTPUT, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction='ignore')
    writer.writeheader()
    writer.writerows(rows)

print(f"\nTable written to: {OUTPUT}")
print(f"Samples: {len(rows)}")
print(f"Columns: {len(fieldnames)}")

# Print summary
print("\n=== CARRIER SUMMARY ===")
for flag in ["Has_DPYD_2A", "Has_DPYD_13", "Has_DPYD_4", "Has_DPYD_5",
             "Has_CYP3A5_3", "Has_CYP3A5_6", "Has_CYP3A5_7", "Has_CYP3A4_22"]:
    yes = sum(1 for r in rows if r.get(flag) == "YES")
    print(f"  {flag}: {yes}/{len(rows)} carriers")

