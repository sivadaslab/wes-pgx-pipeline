#!/usr/bin/env python3
"""
Generate allele-level callability reports by intersecting
PharmCAT allele definitions against the KAPA HyperExome BED file.

Outputs:
  ALLELE_CALLABILITY_REPORT.csv  — per-allele callability
  ALLELE_CALLABILITY_SUMMARY.csv — per-gene summary

Usage:
  python3 generate_callability.py [BED_FILE] [OUTPUT_DIR]
"""

import json, csv, os, sys, subprocess

# ── Defaults ──
BED_FILE = sys.argv[1] if len(sys.argv) > 1 else "/mnt/win_nfs/PGx/pgx_pipeline/reference/KAPA_HyperExome_hg38_primary_targets.bed"
OUTPUT_DIR = sys.argv[2] if len(sys.argv) > 2 else "."

GENES = "CYP2C19 CYP2C9 CYP3A5 CYP3A4 CYP2D6 CYP2B6 CYP4F2 DPYD SLCO1B1 TPMT NUDT15 UGT1A1 G6PD VKORC1 CFTR".split()
ALLELE_DIR = os.path.join(OUTPUT_DIR, "pharmcat_alleles")
BASE_URL = "https://raw.githubusercontent.com/PharmGKB/PharmCAT/development/src/main/resources/org/pharmgkb/pharmcat/definition/alleles"

# ── Load BED intervals ──
print(f"Loading BED file: {BED_FILE}")
if not os.path.exists(BED_FILE):
    print(f"ERROR: BED file not found at {BED_FILE}")
    print("Usage: python3 generate_callability.py /path/to/KAPA.bed [output_dir]")
    sys.exit(1)

bed_intervals = {}
with open(BED_FILE) as f:
    for line in f:
        cols = line.strip().split("\t")
        if len(cols) < 3:
            continue
        chrom, start, end = cols[0], int(cols[1]), int(cols[2])
        bed_intervals.setdefault(chrom, []).append((start, end))

for chrom in bed_intervals:
    bed_intervals[chrom].sort()

def is_captured(chrom, pos):
    if chrom not in bed_intervals:
        return False
    for start, end in bed_intervals[chrom]:
        if start <= pos <= end:
            return True
        if start > pos:
            break
    return False

# ── Download PharmCAT allele definition JSONs ──
os.makedirs(ALLELE_DIR, exist_ok=True)

for gene in GENES:
    outf = os.path.join(ALLELE_DIR, f"{gene}_translation.json")
    if os.path.exists(outf):
        # Verify it's valid JSON
        try:
            json.load(open(outf))
            continue
        except:
            pass
    
    url = f"{BASE_URL}/{gene}_translation.json"
    print(f"Downloading {gene}...")
    subprocess.run(["curl", "-sL", "-o", outf, url], check=False)
    
    try:
        json.load(open(outf))
        print(f"  ✅ {gene}")
    except:
        print(f"  ❌ {gene} — download failed")

# ── Parse each gene's allele definitions ──
results = []
gene_summary = []

for gene in GENES:
    json_file = os.path.join(ALLELE_DIR, f"{gene}_translation.json")
    if not os.path.exists(json_file):
        print(f"  Skipping {gene} — no definition file")
        continue
    
    with open(json_file) as f:
        data = json.load(f)
    
    gene_name = data.get("gene", gene)
    chrom = data.get("chromosome", "")
    
    # Get all variant positions
    variants = data.get("variants", [])
    positions = []
    for v in variants:
        pos = v.get("position", 0)
        rsid = v.get("rsid", "")
        chrom_str = f"chr{chrom}" if not chrom.startswith("chr") else chrom
        positions.append({"pos": pos, "rsid": rsid, "chrom": chrom_str})
    
    # Check each named allele
    alleles = data.get("namedAlleles", [])
    gene_callable = 0
    gene_partial = 0
    gene_uncallable = 0
    
    for allele in alleles:
        name = allele.get("name", "")
        allele_variants = allele.get("alleles", [])
        
        # Find which positions this allele uses (non-null entries)
        defining_positions = []
        for i, av in enumerate(allele_variants):
            if av is not None and i < len(positions):
                defining_positions.append(positions[i])
        
        if not defining_positions:
            # Reference allele (*1) — always callable
            results.append({
                "Gene": gene_name, "Allele": name,
                "Total_Defining_Positions": 0,
                "Captured": 0, "Missed": 0,
                "Callability": "REFERENCE",
                "Missed_rsIDs": ""
            })
            gene_callable += 1
            continue
        
        # Check each defining position against BED
        captured = 0
        missed = []
        for p in defining_positions:
            if is_captured(p["chrom"], p["pos"]):
                captured += 1
            else:
                missed.append(p["rsid"] or str(p["pos"]))
        
        total = len(defining_positions)
        if captured == total:
            callability = "CALLABLE"
            gene_callable += 1
        elif captured > 0:
            callability = "PARTIAL"
            gene_partial += 1
        else:
            callability = "UNCALLABLE"
            gene_uncallable += 1
        
        results.append({
            "Gene": gene_name, "Allele": name,
            "Total_Defining_Positions": total,
            "Captured": captured,
            "Missed": total - captured,
            "Callability": callability,
            "Missed_rsIDs": "; ".join(missed)
        })
    
    total_alleles = gene_callable + gene_partial + gene_uncallable
    pct = round(100 * gene_callable / total_alleles, 1) if total_alleles > 0 else 0
    gene_summary.append({
        "Gene": gene_name,
        "Total_Alleles": total_alleles,
        "Fully_Callable": gene_callable,
        "Partial": gene_partial,
        "Uncallable": gene_uncallable,
        "Pct_Callable": pct
    })

# ── Write output CSVs ──
report_file = os.path.join(OUTPUT_DIR, "ALLELE_CALLABILITY_REPORT.csv")
summary_file = os.path.join(OUTPUT_DIR, "ALLELE_CALLABILITY_SUMMARY.csv")

with open(report_file, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(results[0].keys()))
    writer.writeheader()
    writer.writerows(results)

with open(summary_file, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(gene_summary[0].keys()))
    writer.writeheader()
    writer.writerows(gene_summary)

# ── Print summary ──
total_callable = sum(g["Fully_Callable"] for g in gene_summary)
total_all = sum(g["Total_Alleles"] for g in gene_summary)
total_partial = sum(g["Partial"] for g in gene_summary)
total_uncallable = sum(g["Uncallable"] for g in gene_summary)

print(f"\n{'='*60}")
print(f"  ALLELE CALLABILITY SUMMARY")
print(f"{'='*60}")
print(f"\n  {'Gene':<10} {'Total':>6} {'Callable':>9} {'Partial':>8} {'Uncall':>7} {'%':>7}")
print(f"  {'-'*48}")
for gs in sorted(gene_summary, key=lambda x: -x["Pct_Callable"]):
    print(f"  {gs['Gene']:<10} {gs['Total_Alleles']:>6} {gs['Fully_Callable']:>9} "
          f"{gs['Partial']:>8} {gs['Uncallable']:>7} {gs['Pct_Callable']:>6.1f}%")

print(f"\n  OVERALL: {total_callable}/{total_all} ({round(100*total_callable/total_all,1)}%) fully callable")
print(f"  Partial: {total_partial}, Uncallable: {total_uncallable}")

# ── List uncallable/partial alleles ──
print(f"\n  UNCALLABLE or PARTIAL alleles:")
for r in results:
    if r["Callability"] in ("UNCALLABLE", "PARTIAL"):
        print(f"    {r['Gene']:<10} {r['Allele']:<12} {r['Callability']:<12} Missed: {r['Missed_rsIDs']}")

print(f"\n  Output files:")
print(f"    {report_file}")
print(f"    {summary_file}")
