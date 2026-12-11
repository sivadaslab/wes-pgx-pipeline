#!/usr/bin/env python3
"""
╔══════════════════════════════════════════════════════════════╗
║  PGx Consensus Report Normalizer                             ║
║                                                               ║
║  Reads:  CONSENSUS_REPORT.csv (raw, with split sample IDs    ║
║          and tool-specific allele naming)                      ║
║                                                               ║
║  Writes: CONSENSUS_REPORT_NORMALIZED.csv (merged samples,     ║
║          harmonized allele names, recomputed concordance)      ║
║                                                               ║
║  Two normalizations:                                          ║
║    1. Sample ID: strips run suffixes (_DDMMYY_KIT_LANE)       ║
║    2. Allele names: converts Stargazer S-alleles, PharmCAT    ║
║       naming, Aldy compound notation to PharmVar standard     ║
╚══════════════════════════════════════════════════════════════╝
"""

import csv
import re
import sys
import os
from collections import defaultdict, Counter

# ── Configuration ──
INPUT_FILE  = sys.argv[1] if len(sys.argv) > 1 else "CONSENSUS_REPORT.csv"
OUTPUT_FILE = sys.argv[2] if len(sys.argv) > 2 else "CONSENSUS_REPORT_NORMALIZED.csv"

TOOLS = ["Aldy", "PharmCAT", "Stargazer", "PyPGx"]

# ══════════════════════════════════════════════════════════════
# PART 1: ALLELE NOMENCLATURE MAPPINGS
# ══════════════════════════════════════════════════════════════

# ── Stargazer S-allele → PharmVar mappings ──
# Built from empirical analysis of Stargazer genotype-calls.tsv output
# Each S-allele is defined by a specific variant at a specific position

STARGAZER_TO_PHARMVAR = {
    # ── DPYD ──
    "DPYD": {
        "*S3":  "*2A",       # rs3918290 (chr1:97450058 C>T, splice defect)
        "*S5":  "*4",        # rs1801158 (chr1:97515865 C>T, S534N)
        "*S6":  "*5",        # rs1801159 (chr1:97515839 T>C, I543V)
        "*S7":  "*rs1801160",# rs1801160 (chr1:97305364 C>T, V732I) — no PharmVar star allele
        "*S10": "*9A",       # rs1801265 (chr1:97883329 A>G, C29R)
        "*S20": "*rs17376848",# rs17376848 (chr1:97699535 T>C, M166V) — no PharmVar star allele
        "*S22": "*rs56038477",# (chr1:97450068 A>G, F632F synonymous) — HapB3 region tag
    },
    # ── G6PD ──
    # Stargazer uses *1 for the normal allele; Aldy uses *B
    "G6PD": {
        "*B":   "*1",        # Aldy→Stargazer direction (normalize Aldy *B to *1)
        "*A":   "*A",        # Keep as-is
    },
    # ── UGT1A1 ──
    # PharmCAT reports *80/*80 when it sees rs887829 but not the TA repeat
    # Aldy reports *28 when it detects the TA repeat
    # Stargazer reports *28/*80
    "UGT1A1": {
        "*28_80": "*28",     # PharmCAT compound notation → just *28
    },
    # ── CYP2B6 ──
    # No S-alleles observed, but *9 vs *6 confusion documented
    "CYP2B6": {},
    # ── CYP2D6 ──
    # S-alleles likely exist but CYP2D6 is excluded from clinical reporting
    "CYP2D6": {},
}

# ── PharmCAT-specific naming → PharmVar standard ──
PHARMCAT_TO_PHARMVAR = {
    "G6PD": {
        "B (wildtype)": "*1",
        "B(wildtype)": "*1",
    },
    "CFTR": {
        "ivacaftor non-responsive CFTR sequence": "*WT",
    },
    "DPYD": {
        "Reference": "*1",
        "c.1905+1G>A (*2A)": "*2A",
        "c.1627A>G (*5)": "*5",
        "c.85T>C (*9A)": "*9A",
        "c.1601G>A (*4)": "*4",
        "c.2194G>A (*6)": "*6",
        "c.1679T>G (*13)": "*13",
    },
    "VKORC1": {
        "rs9923231 reference (C)": "REF",
        "rs9923231 variant (T)": "VAR",
    },
    "ABCG2": {
        "rs2231142 reference (G)": "REF",
        "rs2231142 variant (T)": "VAR",
    },
    "IFNL3": {
        "rs12979860 reference (C)": "REF",
        "rs12979860 variant (T)": "VAR",
    },
    "F2": {
        "rs1799963 reference (G)": "REF",
    },
    "F5": {
        "rs6025 reference (C)": "REF",
    },
}

# ── Aldy compound allele simplification ──
# Aldy outputs *5+rs1801160+rs1801265 — extract the primary star allele
# and attach extras as annotations
ALDY_COMPOUND_PATTERN = re.compile(
    r'^(\*\w+)(\+rs\d+)*$'
)


# ══════════════════════════════════════════════════════════════
# PART 2: NORMALIZATION FUNCTIONS
# ══════════════════════════════════════════════════════════════

def normalize_sample_id(sid):
    """
    Normalize sample ID to short form by stripping run-level suffixes.

    Many sequencing facilities append date, kit, and lane info after the
    core sample ID with an underscore separator, e.g.:
        MBWE0010_030225_WES_ROCHE_R  → MBWE0010
        LABX001_260425_WES_ROCHE     → LABX001
        WGS42_120526_ILLUMINA        → WGS42

    IDs that don't match the <prefix>_<digits>_ pattern are returned
    unchanged (e.g. NGS-WE260009Merged-SHREEJAA-4754718).
    """
    # Strip everything from the first _DDMMYY_ (6-digit date) onward
    m = re.match(r'^(.+?)_\d{6}_', sid)
    if m:
        return m.group(1)
    return sid


def normalize_allele_name(gene, allele, tool=None):
    """
    Normalize a single allele name to PharmVar standard.
    Handles:
      - Stargazer S-alleles (*S6 → *5)
      - Stargazer rsID-based names (*rs1801160 → *rs1801160)
      - PharmCAT descriptive names (Reference → *1)
      - PharmCAT bracket compound notation ([c.85T>C (*9A) + c.496A>G] → *9A)
      - Aldy compound notation (*5+rs1801160 → *5)
      - Sub-allele stripping (*1.002 → *1, *3.001 → *3)
      - Whitespace and case normalization
    """
    if not allele or allele.strip() == "":
        return ""
    
    allele = allele.strip()
    
    # ── PharmCAT bracket compound notation ──
    # [c.85T>C (*9A) + c.496A>G] → extract the star allele inside
    # [c.85T>C (*9A) + c.1129-5923C>G, c.1236G>A (HapB3)] → *9A
    bracket_match = re.search(r'\[.*?\(\*(\w+)\).*?\]', allele)
    if bracket_match:
        return "*" + bracket_match.group(1)
    
    # Also handle: [c.85T>C (*9A) + c.496A>G + c.1896T>C] format
    if allele.startswith("[") and "]" in allele:
        star_match = re.search(r'\(\*(\w+)\)', allele)
        if star_match:
            return "*" + star_match.group(1)
        # No star allele inside brackets — it's a variant combination
        # Extract the HGVS and map if possible
        return "*1"  # Default: unknown compound = reference-like
    
    # ── PharmCAT HGVS with star allele: c.85T>C (*9A) → *9A ──
    hgvs_star = re.search(r'\(\*(\w+)\)', allele)
    if hgvs_star:
        return "*" + hgvs_star.group(1)
    
    # ── PharmCAT bare HGVS: c.496A>G, c.1896T>C, c.1371C>T → *1 ──
    # These are variants without a star allele designation
    if re.match(r'^c\.\d+', allele):
        return "*1"
    
    # ── PharmCAT descriptive names ──
    if gene in PHARMCAT_TO_PHARMVAR:
        pharmcat_map = PHARMCAT_TO_PHARMVAR[gene]
        if allele in pharmcat_map:
            return pharmcat_map[allele]
        # Try case-insensitive
        for k, v in pharmcat_map.items():
            if allele.lower() == k.lower():
                return v
    
    # ── Stargazer S-alleles ──
    if gene in STARGAZER_TO_PHARMVAR:
        sg_map = STARGAZER_TO_PHARMVAR[gene]
        # Direct lookup
        if allele in sg_map:
            return sg_map[allele]
    
    # ── Stargazer rsID-based alleles (*rs1801160) ──
    # These are variants without a PharmVar star allele
    # Map known ones to *1 (normal function) for concordance purposes
    RSID_TO_FUNCTION = {
        "*rs1801160": "*1",    # V732I — normal function
        "*rs17376848": "*1",   # M166V — normal function
        "*rs56038477": "*1",   # HapB3 tag (synonymous) — normal function as standalone
        "*rs2297595": "*1",    # I543V at different position — normal function
    }
    if allele in RSID_TO_FUNCTION:
        return RSID_TO_FUNCTION[allele]
    
    # ── G6PD: normalize Aldy *B to *1 for cross-tool comparison ──
    if gene == "G6PD" and allele == "*B":
        return "*1"
    
    # ── Aldy compound alleles: extract primary star allele ──
    # *5+rs1801160+rs1801265 → *5
    # *2A+rs1801160 → *2A
    if "+" in allele and allele.startswith("*"):
        parts = allele.split("+")
        primary = parts[0]  # The first part is the star allele
        # Keep only the star allele, drop rsID annotations
        return primary
    
    # ── Sub-allele stripping: *1.002 → *1, *3.001 → *3 ──
    # But preserve meaningful sub-alleles like *2A, *3A, *9A
    m = re.match(r'^(\*\d+[A-Za-z]?)\.?\d*$', allele)
    if m:
        return m.group(1)
    
    # ── Handle *ref → *1 ──
    if allele.lower() in ("*ref", "ref", "reference", "*wt", "wt"):
        return "*1"
    
    # ── Handle haplotype notation: *H2, *H5, *H7 for VKORC1 ──
    # Keep as-is for now — VKORC1 uses haplotype groups
    
    return allele


def normalize_diplotype(gene, diplotype, tool=None):
    """
    Normalize a full diplotype call.
    Splits into alleles, normalizes each, sorts, rejoins.
    Handles single-allele calls by treating them as homozygous.
    """
    if not diplotype or diplotype.strip() == "":
        return ""
    
    diplotype = diplotype.strip()
    
    # Handle PharmCAT compound diplotypes
    # Split on / but NOT inside brackets [...]
    # First, temporarily replace / inside brackets
    temp = re.sub(r'\[([^\]]*)\]', lambda m: m.group(0).replace("/", "|||"), diplotype)
    
    if " / " in temp:
        parts = [p.strip().replace("|||", "/") for p in temp.split(" / ")]
    elif "/" in temp:
        parts = [p.strip().replace("|||", "/") for p in temp.split("/")]
    else:
        # Single allele call (e.g., Aldy returns "*9A" or "*1")
        # Treat as homozygous: *9A → *9A/*9A, *1 → *1/*1
        single = normalize_allele_name(gene, diplotype, tool)
        if single:
            return f"{single}/{single}"
        return ""
    
    if len(parts) < 2:
        single = normalize_allele_name(gene, parts[0], tool)
        if single:
            return f"{single}/{single}"
        return ""
    
    # Normalize each allele
    normed = [normalize_allele_name(gene, a, tool) for a in parts]
    
    # Remove empty entries
    normed = [n for n in normed if n]
    
    if len(normed) == 0:
        return ""
    if len(normed) == 1:
        return f"{normed[0]}/{normed[0]}"
    
    # Sort for consistent ordering
    normed.sort()
    
    return "/".join(normed)


# ══════════════════════════════════════════════════════════════
# PART 3: PHENOTYPE INFERENCE
# ══════════════════════════════════════════════════════════════

ACTIVITY_SCORES = {
    "CYP2C19": {"*1":1,"*2":0,"*3":0,"*4":0,"*5":0,"*6":0,"*7":0,"*8":0,
                "*17":1.5,"*22":0,"*24":0,"*25":0,"*35":1},
    "CYP2C9":  {"*1":1,"*2":0.5,"*3":0,"*5":0.5,"*6":0,"*8":0.5,"*11":0.5,
                "*13":0,"*15":0,"*14":0.5},
    "CYP3A5":  {"*1":1,"*3":0,"*6":0,"*7":0},
    "CYP3A4":  {"*1":1,"*22":0.5},
    "CYP2D6":  {"*1":1,"*2":1,"*3":0,"*4":0,"*5":0,"*6":0,"*9":0.5,"*10":0.5,
                "*17":0.5,"*29":0.5,"*41":0.5,"*16":0,"*79":1,"*122":0},
    "CYP2B6":  {"*1":1,"*4":1,"*5":1,"*6":0,"*9":0.5,"*18":0,"*22":1},
    "DPYD":    {"*1":1,"*2A":0,"*4":1,"*5":1,"*6":1,"*9A":1,"*9B":1,"*13":0,
                "*rs1801160":1,"*rs17376848":1,"*rs56038477":1,"*rs2297595":1},
    "TPMT":    {"*1":1,"*2":0,"*3A":0,"*3B":0,"*3C":0,"*4":0},
    "NUDT15":  {"*1":1,"*2":0,"*3":0,"*4":0.5,"*5":0.5,"*6":0},
    "SLCO1B1": {"*1":1,"*1B":1,"*5":0.5,"*14":0,"*15":0.5,"*17":0.5,
                "*31":0.5,"*37":0,"*42":0.5,"*45":0.5,"*52":0.5},
    "UGT1A1":  {"*1":1,"*6":0.5,"*28":0.5,"*36":1,"*37":0.5,"*80":1},
    "G6PD":    {"*1":1,"*A":1,"*A-":0,"*Mediterranean":0,"*Canton":0},
    "CYP4F2":  {"*1":1,"*2":1,"*3":0.5},
    "NAT2":    {"*1":1,"*4":1,"*5":0.5,"*6":0.5,"*7":0.5,"*13":1,"*14":0.5,
                "*16":0.5,"*34":0.5},
    "VKORC1":  {},
}

PHENOTYPE_RANGES = {
    "CYP2C19": [(0,0,"Poor Metabolizer"),(0.5,1.5,"Intermediate Metabolizer"),
                (2,2,"Normal Metabolizer"),(2.5,2.5,"Rapid Metabolizer"),
                (3,99,"Ultrarapid Metabolizer")],
    "CYP2C9":  [(0,0.5,"Poor Metabolizer"),(1,1.5,"Intermediate Metabolizer"),
                (2,2,"Normal Metabolizer")],
    "CYP3A5":  [(0,0,"Poor Metabolizer"),(0.5,1,"Intermediate Metabolizer"),
                (1.5,2,"Normal Metabolizer")],
    "CYP3A4":  [(0,1.5,"Normal Metabolizer"),(2,2,"Normal Metabolizer")],
    "CYP2D6":  [(0,0,"Poor Metabolizer"),(0.25,1.25,"Intermediate Metabolizer"),
                (1.5,2.25,"Normal Metabolizer"),(2.5,99,"Ultrarapid Metabolizer")],
    "CYP2B6":  [(0,0,"Poor Metabolizer"),(0.5,1,"Intermediate Metabolizer"),
                (1.5,2,"Normal Metabolizer")],
    "DPYD":    [(0,0.5,"Poor Metabolizer"),(1,1.5,"Intermediate Metabolizer"),
                (2,2,"Normal Metabolizer")],
    "TPMT":    [(0,0,"Poor Metabolizer"),(0.5,1,"Intermediate Metabolizer"),
                (1.5,2,"Normal Metabolizer")],
    "NUDT15":  [(0,0,"Poor Metabolizer"),(0.5,1,"Intermediate Metabolizer"),
                (1.5,2,"Normal Metabolizer")],
    "SLCO1B1": [(0,0.5,"Poor Function"),(1,1.5,"Decreased Function"),
                (2,2,"Normal Function")],
    "UGT1A1":  [(0,0.5,"Poor Metabolizer"),(1,1.5,"Intermediate Metabolizer"),
                (2,2,"Normal Metabolizer")],
    "G6PD":    [(0,0,"Deficient"),(0.5,0.5,"Variable"),(1,2,"Normal")],
    "CYP4F2":  [(0,2,"Normal")],
    "NAT2":    [(0,0.5,"Slow Acetylator"),(1,1.5,"Intermediate Acetylator"),
                (2,2,"Rapid Acetylator")],
}

def get_activity_score(gene, allele):
    """Look up activity score for a normalized allele."""
    scores = ACTIVITY_SCORES.get(gene, {})
    if allele in scores:
        return scores[allele]
    # Strip trailing letters for lookup: *3A → *3
    stripped = re.sub(r'^(\*\d+)[A-Za-z]+$', r'\1', allele)
    if stripped in scores:
        return scores[stripped]
    # Default to 1 (normal function) for unknown alleles
    return 1.0

def infer_phenotype(gene, normalized_diplotype):
    """Infer CPIC phenotype from normalized diplotype."""
    if not normalized_diplotype or normalized_diplotype in ("", "REVIEW"):
        return "Unknown"
    
    ranges = PHENOTYPE_RANGES.get(gene)
    if not ranges:
        return "Unknown"
    
    alleles = normalized_diplotype.split("/")
    if len(alleles) < 2:
        return "Unknown"
    
    total_as = get_activity_score(gene, alleles[0]) + get_activity_score(gene, alleles[1])
    
    for lo, hi, pheno in ranges:
        if lo <= total_as <= hi:
            return pheno
    
    return "Unknown"


# ══════════════════════════════════════════════════════════════
# PART 4: MAIN PROCESSING
# ══════════════════════════════════════════════════════════════

def main():
    # ── Read input ──
    rows = []
    with open(INPUT_FILE, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        input_fields = reader.fieldnames
        for row in reader:
            rows.append(row)
    
    print(f"Read {len(rows)} rows from {INPUT_FILE}")
    print(f"  Unique sample IDs (raw): {len(set(r['Sample'] for r in rows))}")
    
    # ── Step 1: Normalize allele names per tool ──
    tool_map = {"Aldy": "Aldy", "PharmCAT": "PharmCAT",
                "Stargazer": "Stargazer", "PyPGx": "PyPGx"}
    
    for row in rows:
        gene = row.get("Gene", "")
        for tool in TOOLS:
            raw_call = row.get(tool, "").strip()
            if raw_call:
                row[tool] = normalize_diplotype(gene, raw_call, tool)
    
    # ── Step 2: Merge split sample IDs ──
    merged = {}
    
    for row in rows:
        sid = normalize_sample_id(row["Sample"])
        gene = row["Gene"]
        key = (sid, gene)
        
        if key not in merged:
            merged[key] = dict(row)
            merged[key]["Sample"] = sid
        else:
            # Merge tool columns
            existing = merged[key]
            for tool in TOOLS:
                if not existing.get(tool, "").strip() and row.get(tool, "").strip():
                    existing[tool] = row[tool]
    
    print(f"  After merge: {len(merged)} rows, "
          f"{len(set(k[0] for k in merged))} unique patients")
    
    # ── Step 3: Recompute concordance ──
    output_fields = [
        "Sample", "Gene",
        "Aldy", "PharmCAT", "Stargazer", "PyPGx",
        "Aldy_Raw", "PharmCAT_Raw", "Stargazer_Raw", "PyPGx_Raw",
        "N_Called", "Concordance_Pattern", "N_Concordant",
        "Consensus_Diplotype",
        "Pheno_Aldy", "Pheno_PharmCAT", "Pheno_Stargazer", "Pheno_PyPGx",
        "Phenotype_Concordance", "Consensus_Phenotype",
        "Flag"
    ]
    
    final_rows = []
    
    for key, row in sorted(merged.items()):
        gene = row["Gene"]
        
        # Collect normalized calls
        calls = {}
        for tool in TOOLS:
            c = row.get(tool, "").strip()
            if c:
                calls[tool] = c
        
        n_called = len(calls)
        
        # ── Diplotype concordance ──
        def sort_dip(s):
            """Lowercase and sort alleles for comparison."""
            parts = sorted(s.lower().split("/"))
            return "/".join(parts)
        
        if n_called >= 2:
            normed = {t: sort_dip(c) for t, c in calls.items()}
            counts = Counter(normed.values())
            most_common, most_count = counts.most_common(1)[0]
            
            if len(set(normed.values())) == 1:
                pattern = f"ALL_AGREE_{n_called}of{n_called}"
                consensus_dip = list(calls.values())[0]
            elif most_count >= 2:
                # Find majority
                minority = n_called - most_count
                pattern = f"{most_count}vs{minority}"
                for t, c in calls.items():
                    if sort_dip(c) == most_common:
                        consensus_dip = c
                        break
            else:
                pattern = "ALL_DIFFERENT"
                consensus_dip = "REVIEW"
                most_count = 0
        elif n_called == 1:
            pattern = "SINGLE_CALLER"
            consensus_dip = list(calls.values())[0]
            most_count = 1
        else:
            pattern = "NO_DATA"
            consensus_dip = ""
            most_count = 0
        
        # ── Phenotype concordance ──
        phenos = {}
        for tool in TOOLS:
            c = calls.get(tool, "")
            if c:
                p = infer_phenotype(gene, c)
                phenos[tool] = p
            else:
                phenos[tool] = ""
        
        # Check phenotype agreement
        valid_phenos = [p for p in phenos.values() if p and p != "Unknown"]
        if len(valid_phenos) >= 2:
            if len(set(valid_phenos)) == 1:
                pheno_concordance = "ALL_AGREE"
                consensus_pheno = valid_phenos[0]
            else:
                pheno_counts = Counter(valid_phenos)
                top_pheno, top_count = pheno_counts.most_common(1)[0]
                if top_count >= 2:
                    pheno_concordance = f"{top_count}vs{len(valid_phenos)-top_count}"
                    consensus_pheno = top_pheno
                else:
                    pheno_concordance = "ALL_DIFFERENT"
                    consensus_pheno = "REVIEW"
        elif len(valid_phenos) == 1:
            pheno_concordance = "SINGLE"
            consensus_pheno = valid_phenos[0]
        else:
            pheno_concordance = "NO_DATA"
            consensus_pheno = ""
        
        # ── Determine overall flag ──
        if pattern.startswith("ALL_AGREE"):
            flag = "HIGH"
        elif "vs" in pattern and not "ALL_DIFFERENT" in pattern:
            flag = "MODERATE"
        elif pattern == "SINGLE_CALLER":
            flag = "SINGLE"
        elif pattern == "ALL_DIFFERENT":
            if pheno_concordance == "ALL_AGREE":
                flag = "DIPLO_DISCORDANT_PHENO_CONCORDANT"
            else:
                flag = "LOW"
        else:
            flag = "UNKNOWN"
        
        out_row = {
            "Sample": row["Sample"],
            "Gene": gene,
            "Aldy": calls.get("Aldy", ""),
            "PharmCAT": calls.get("PharmCAT", ""),
            "Stargazer": calls.get("Stargazer", ""),
            "PyPGx": calls.get("PyPGx", ""),
            "N_Called": str(n_called),
            "Concordance_Pattern": pattern,
            "N_Concordant": str(most_count),
            "Consensus_Diplotype": consensus_dip,
            "Pheno_Aldy": phenos.get("Aldy", ""),
            "Pheno_PharmCAT": phenos.get("PharmCAT", ""),
            "Pheno_Stargazer": phenos.get("Stargazer", ""),
            "Pheno_PyPGx": phenos.get("PyPGx", ""),
            "Phenotype_Concordance": pheno_concordance,
            "Consensus_Phenotype": consensus_pheno,
            "Flag": flag,
        }
        
        final_rows.append(out_row)
    
    # ── Write output ──
    with open(OUTPUT_FILE, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=output_fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(final_rows)
    
    # ── Print summary ──
    n_patients = len(set(r["Sample"] for r in final_rows))
    n_genes = len(set(r["Gene"] for r in final_rows))
    
    print(f"\nOutput: {OUTPUT_FILE}")
    print(f"  Patients: {n_patients}")
    print(f"  Genes: {n_genes}")
    print(f"  Total rows: {len(final_rows)}")
    
    # Tool coverage
    for tool in TOOLS:
        n = sum(1 for r in final_rows if r.get(tool, "").strip())
        print(f"  {tool} calls: {n}")
    
    # Concordance tiers
    n4 = sum(1 for r in final_rows if int(r["N_Called"]) >= 4)
    n3 = sum(1 for r in final_rows if int(r["N_Called"]) >= 3)
    n2 = sum(1 for r in final_rows if int(r["N_Called"]) >= 2)
    print(f"\n  4-tool rows: {n4}")
    print(f"  3+ tool rows: {n3}")
    print(f"  2+ tool rows: {n2}")
    
    # ── Per-gene concordance summary ──
    CORE = {"CYP2C19","CYP2C9","CYP3A5","CYP3A4","CYP2D6","CYP2B6","CYP4F2",
            "DPYD","SLCO1B1","TPMT","NUDT15","UGT1A1","G6PD","NAT2","VKORC1"}
    
    print(f"\n{'Gene':<12} {'N':>4} {'DipConc%':>8} {'PhenoConc%':>10} {'Uplift':>7} {'Flag'}")
    print("-" * 55)
    
    for gene in sorted(CORE):
        gene_rows = [r for r in final_rows if r["Gene"] == gene and int(r["N_Called"]) >= 2]
        n = len(gene_rows)
        if n == 0:
            continue
        
        # Diplotype concordance
        dip_agree = sum(1 for r in gene_rows
                        if "ALL_AGREE" in r["Concordance_Pattern"]
                        or (r["Concordance_Pattern"].count("vs") == 1
                            and "ALL_DIFFERENT" not in r["Concordance_Pattern"]
                            and int(r["Concordance_Pattern"].split("vs")[0]) > 
                                int(r["Concordance_Pattern"].split("vs")[1])))
        dip_pct = round(100 * dip_agree / n, 1)
        
        # Phenotype concordance
        pheno_rows = [r for r in gene_rows
                      if r["Phenotype_Concordance"] not in ("NO_DATA", "SINGLE", "")]
        pheno_n = len(pheno_rows)
        pheno_agree = sum(1 for r in pheno_rows
                          if r["Phenotype_Concordance"] == "ALL_AGREE"
                          or (r["Phenotype_Concordance"].count("vs") == 1
                              and int(r["Phenotype_Concordance"].split("vs")[0]) >
                                  int(r["Phenotype_Concordance"].split("vs")[1])))
        pheno_pct = round(100 * pheno_agree / pheno_n, 1) if pheno_n > 0 else 0
        
        uplift = round(pheno_pct - dip_pct, 1)
        
        if dip_pct >= 90:
            status = "HIGH"
        elif dip_pct >= 70:
            status = "MODERATE"
        elif dip_pct >= 50:
            status = "LOW"
        else:
            status = "UNRELIABLE"
        
        print(f"{gene:<12} {n:>4} {dip_pct:>7.1f}% {pheno_pct:>9.1f}% {uplift:>+6.1f}% {status}")
    
    # ── Pairwise concordance ──
    print(f"\nPairwise Diplotype Concordance (core genes):")
    for i in range(len(TOOLS)):
        for j in range(i+1, len(TOOLS)):
            t1, t2 = TOOLS[i], TOOLS[j]
            agree = total = 0
            for r in final_rows:
                if r["Gene"] not in CORE:
                    continue
                c1 = r.get(t1, "").strip().lower()
                c2 = r.get(t2, "").strip().lower()
                if c1 and c2:
                    total += 1
                    n1 = "/".join(sorted(c1.split("/")))
                    n2 = "/".join(sorted(c2.split("/")))
                    if n1 == n2:
                        agree += 1
            pct = f"{100*agree/total:.1f}%" if total else "N/A"
            print(f"  {t1:10s} vs {t2:10s}: {agree:>5d}/{total:>5d} = {pct}")
    
    # ── Actionable patients ──
    actionable_patients = defaultdict(int)
    for r in final_rows:
        if r["Gene"] not in CORE:
            continue
        pheno = r.get("Consensus_Phenotype", "")
        if pheno and pheno not in ("Normal Metabolizer", "Normal Function",
                                    "Normal", "Rapid Acetylator",
                                    "Unknown", "REVIEW", ""):
            actionable_patients[r["Sample"]] += 1
    
    total_patients = len(set(r["Sample"] for r in final_rows))
    with_actionable = sum(1 for v in actionable_patients.values() if v > 0)
    mean_act = (sum(actionable_patients.values()) / len(actionable_patients)
                if actionable_patients else 0)
    
    print(f"\nActionable patients: {with_actionable}/{total_patients} "
          f"({100*with_actionable/total_patients:.1f}%)")
    print(f"Mean actionable per patient: {mean_act:.1f}")
    
    print(f"\nDone. Output saved to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
