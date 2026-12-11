#!/usr/bin/env python3
"""
Generate PGx_Diplotype_Table_Extended.xlsx from CONSENSUS_REPORT.csv
Merges short-form (Aldy+PharmCAT) and long-form (Stargazer+PyPGx) sample IDs
Derives carrier flags from star-allele calls + VCF-confirmed carriers
Infers CPIC phenotypes from activity scores
"""

import csv
import re
import sys
from collections import defaultdict
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

INPUT_CSV = "CONSENSUS_REPORT.csv"
OUTPUT_XLSX = "PGx_Diplotype_Table_Extended.xlsx"

# Target genes
TARGET_GENES = ["DPYD", "CYP3A5", "CYP3A4", "TPMT", "NUDT15", "ABCB1"]

# ---- VCF-confirmed carriers (from earlier bcftools queries) ----
# These were found by direct VCF position queries and may not appear
# in the star-allele calls in the consensus report.
# Populate with your own sample IDs and confirmed variants, e.g.:
#   "SAMPLE001": {
#       "Has_DPYD_rs112766203": "HET",  # chr1:97305278 G>A, T760I
#       "DPYD_note": "*9A/*rs112766203 (VCF-confirmed)"
#   },
VCF_CONFIRMED = {}

# ---- CPIC Activity Score Tables ----
DPYD_SCORES = {
    "*1": 1.0, "*2A": 0.0, "*4": 1.0, "*5": 1.0, "*6": 0.5,
    "*9A": 0.5, "*9B": 0.5, "*10": 0.5, "*13": 0.0,
    "*rs67376798": 0.5, "*rs17376848": 1.0, "*rs75017182": 1.0,
    "*rs56038477": 1.0, "*rs112766203": 0.5,
}

CYP3A5_SCORES = {"*1": 1.0, "*3": 0.0, "*6": 0.0, "*7": 0.0}

TPMT_SCORES = {
    "*1": 1.0, "*2": 0.0, "*3A": 0.0, "*3B": 0.0, "*3C": 0.0,
    "*4": 0.0, "*5": 0.0, "*6": 0.0, "*7": 0.0, "*8": 0.0,
}

NUDT15_SCORES = {
    "*1": 1.0, "*2": 0.0, "*3": 0.0, "*4": 0.5, "*5": 0.5,
    "*6": 0.0, "*7": 0.0, "*9": 1.0,
}


def extract_star_alleles_from_pharmcat(call_str):
    """Extract all star alleles mentioned in a PharmCAT HGVS-format call.

    Examples:
      'c.1905+1G>A (*2A)/[c.85T>C (*9A) + c.1627A>G (*5)]'
        -> ['*2A', '*9A', '*5']
      'Reference/c.85T>C (*9A)'
        -> ['*1', '*9A']
    """
    if not call_str:
        return []
    alleles = []
    # Find all (*XX) patterns
    star_matches = re.findall(r'\(\*([^)]+)\)', call_str)
    for m in star_matches:
        alleles.append("*" + m)
    # Check for Reference = *1
    if 'Reference' in call_str or 'reference' in call_str:
        alleles.append("*1")
    return alleles


def parse_diplotype(call_str):
    """Extract two alleles from a diplotype string like '*1/*3' or '*1/*3A'.
    Handles PharmCAT bracket notation, compound alleles, etc."""
    if not call_str or call_str.strip() in ("", "-", "NA", "REVIEW", "NO_DATA"):
        return None, None

    s = call_str.strip()

    # Handle PharmCAT long notation with HGVS + parenthetical star alleles
    # e.g. "c.1905+1G>A (*2A)/[c.85T>C (*9A) + c.1627A>G (*5) + c.2194G>A (*6)]"
    # or "Reference/c.85T>C (*9A)"
    if '(' in s and '/' in s:
        parts = s.split('/')
        allele1_stars = []
        allele2_stars = []

        # First part (before /)
        p1 = parts[0].strip()
        stars1 = re.findall(r'\(\*([^)]+)\)', p1)
        if stars1:
            allele1_stars = ["*" + stars1[0]]  # Take the primary star allele
        elif 'reference' in p1.lower():
            allele1_stars = ["*1"]

        # Second part (after /)
        rest = '/'.join(parts[1:]).strip()
        stars2 = re.findall(r'\(\*([^)]+)\)', rest)
        if stars2:
            allele2_stars = ["*" + stars2[0]]  # Take the primary star allele
        elif 'reference' in rest.lower():
            allele2_stars = ["*1"]

        a1 = allele1_stars[0] if allele1_stars else None
        a2 = allele2_stars[0] if allele2_stars else None
        return a1, a2

    # Handle PharmCAT "Reference/Reference"
    if s.lower() == "reference/reference":
        return "*1", "*1"
    if s.lower().startswith("reference/"):
        rest = s.split("/", 1)[1].strip()
        stars = re.findall(r'\(\*([^)]+)\)', rest)
        if stars:
            return "*1", "*" + stars[0]
        return "*1", rest if rest.startswith("*") else None

    # Handle Stargazer S-notation
    sg_map = {
        "*S3": "*2A", "*S5": "*4", "*S6": "*5", "*S7": "*rs1801160",
        "*S10": "*9A", "*S20": "*rs17376848", "*S22": "*rs56038477",
    }

    # Standard star-allele diplotype: *X/*Y (possibly with + for compound)
    if '/' in s:
        parts = s.split('/', 1)
        a1 = parts[0].strip()
        a2 = parts[1].strip()
        # Clean compound alleles: take first allele before +
        a1 = re.split(r'\s*\+\s*', a1)[0]
        a2 = re.split(r'\s*\+\s*', a2)[0]
        # Remove bracket wrappers
        a1 = a1.strip('[]')
        a2 = a2.strip('[]')
        # Apply Stargazer S-mapping
        a1 = sg_map.get(a1, a1)
        a2 = sg_map.get(a2, a2)
        return a1, a2

    # Single allele (hemizygous or incomplete)
    s = sg_map.get(s, s)
    return s, None


def get_activity_score(allele, gene):
    """Look up CPIC activity score for a single allele."""
    score_table = {
        "DPYD": DPYD_SCORES,
        "CYP3A5": CYP3A5_SCORES,
        "TPMT": TPMT_SCORES,
        "NUDT15": NUDT15_SCORES,
    }
    table = score_table.get(gene, {})
    if not allele:
        return None
    return table.get(allele, None)


def infer_phenotype(a1, a2, gene):
    """Infer CPIC phenotype from two alleles and gene-specific rules."""
    s1 = get_activity_score(a1, gene)
    s2 = get_activity_score(a2, gene) if a2 else s1  # hemizygous uses same

    if s1 is None or s2 is None:
        return "Unknown"

    total = s1 + s2

    if gene == "DPYD":
        if total >= 2.0:
            return "Normal Metabolizer"
        elif total >= 1.5:
            return "Normal/Intermediate Metabolizer"
        elif total >= 1.0:
            return "Intermediate Metabolizer"
        elif total > 0.0:
            return "Intermediate/Poor Metabolizer"
        else:
            return "Poor Metabolizer"
    elif gene == "CYP3A5":
        if total >= 1.0:
            return "Extensive/Intermediate Metabolizer"
        else:
            return "Poor Metabolizer"
    elif gene in ("TPMT", "NUDT15"):
        if total >= 2.0:
            return "Normal Metabolizer"
        elif total >= 1.0:
            return "Intermediate Metabolizer"
        else:
            return "Poor Metabolizer"
    return "Unknown"


def cyp3a5_status(a1, a2):
    """Derive CYP3A5 expresser status."""
    alleles = [a1, a2]
    if any(a == "*1" for a in alleles if a):
        return "Expresser"
    else:
        return "Non-Expresser"


def carrier_label_from_set(allele_set, target):
    """Count occurrences in the merged allele set across tools.
    For HOM detection, we need the primary diplotype call."""
    if target in allele_set:
        return "HET"  # Conservative: mark as HET from allele set
    return ""


def carrier_label(a1, a2, target_allele):
    """Return HET, HOM, or empty based on diplotype."""
    matches = sum(1 for a in [a1, a2] if a and a == target_allele)
    if matches >= 2:
        return "HOM"
    elif matches == 1:
        return "HET"
    return ""


def collect_all_alleles(gene_data, gene):
    """Collect all star alleles mentioned across all tools for a gene."""
    alleles = set()
    for tool in ["Aldy", "PyPGx", "Stargazer"]:
        call = gene_data.get(tool, "")
        a1, a2 = parse_diplotype(call)
        if a1: alleles.add(a1)
        if a2: alleles.add(a2)
    # PharmCAT: also extract from HGVS notation
    pc_call = gene_data.get("PharmCAT", "")
    pc_alleles = extract_star_alleles_from_pharmcat(pc_call)
    for a in pc_alleles:
        alleles.add(a)
    # Also parse normally
    a1, a2 = parse_diplotype(pc_call)
    if a1: alleles.add(a1)
    if a2: alleles.add(a2)
    return alleles


def main():
    # ---- Load consensus report ----
    data = defaultdict(lambda: defaultdict(dict))

    with open(INPUT_CSV, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            raw_id = row["Sample"]
            gene = row["Gene"]
            aldy = row.get("Aldy", "")
            pharmcat = row.get("PharmCAT", "")
            stargazer = row.get("Stargazer", "")
            pypgx = row.get("PyPGx", "")

            # Determine short sample ID
            if '_' in raw_id:
                short_id = raw_id.split('_')[0]
            else:
                short_id = raw_id

            if gene not in TARGET_GENES:
                continue

            entry = data[short_id][gene]

            if aldy:
                entry["Aldy"] = aldy
            if pharmcat:
                entry["PharmCAT"] = pharmcat
            if stargazer:
                entry["Stargazer"] = stargazer
            if pypgx:
                entry["PyPGx"] = pypgx

    samples = sorted(data.keys())
    print(f"Loaded {len(samples)} samples")

    # ---- Build table rows ----
    headers = [
        "Sample",
        # DPYD
        "DPYD_Aldy_Diplotype",
        "DPYD_PyPGx_Diplotype",
        "DPYD_PharmCAT_Diplotype",
        "DPYD_Stargazer_Diplotype",
        "DPYD_Consensus_Phenotype",
        # CYP3A5
        "CYP3A5_Aldy_Diplotype",
        "CYP3A5_PyPGx_Diplotype",
        "CYP3A5_PharmCAT_Diplotype",
        "CYP3A5_Stargazer_Diplotype",
        "CYP3A5_Consensus_Phenotype",
        "CYP3A5_Status",
        # CYP3A4
        "CYP3A4_Aldy_Diplotype",
        "CYP3A4_PyPGx_Diplotype",
        "CYP3A4_PharmCAT_Diplotype",
        "CYP3A4_Stargazer_Diplotype",
        # TPMT
        "TPMT_Aldy_Diplotype",
        "TPMT_PyPGx_Diplotype",
        "TPMT_PharmCAT_Diplotype",
        "TPMT_Stargazer_Diplotype",
        "TPMT_Consensus_Phenotype",
        # NUDT15
        "NUDT15_Aldy_Diplotype",
        "NUDT15_PyPGx_Diplotype",
        "NUDT15_PharmCAT_Diplotype",
        "NUDT15_Stargazer_Diplotype",
        "NUDT15_Consensus_Phenotype",
        # ABCB1
        "ABCB1_Stargazer_Diplotype",
        # Carrier flags - DPYD
        "Has_DPYD_2A",
        "Has_DPYD_13",
        "Has_DPYD_4",
        "Has_DPYD_5",
        "Has_DPYD_9A",
        "Has_DPYD_rs112766203",
        # Carrier flags - CYP3A5
        "Has_CYP3A5_3",
        "Has_CYP3A5_6",
        "Has_CYP3A5_7",
        # CYP3A4
        "Has_CYP3A4_22",
        # TPMT
        "Has_TPMT_2",
        "Has_TPMT_3A",
        "Has_TPMT_3B",
        "Has_TPMT_3C",
        # NUDT15
        "Has_NUDT15_2",
        "Has_NUDT15_3",
        "Has_NUDT15_4",
        "Has_NUDT15_5",
        "Has_NUDT15_6",
    ]

    rows = []
    for sample in samples:
        row = {"Sample": sample}
        gene_data = data[sample]

        # ---- DPYD ----
        dpyd = gene_data.get("DPYD", {})
        row["DPYD_Aldy_Diplotype"] = dpyd.get("Aldy", "")
        row["DPYD_PyPGx_Diplotype"] = dpyd.get("PyPGx", "")
        row["DPYD_PharmCAT_Diplotype"] = dpyd.get("PharmCAT", "")
        row["DPYD_Stargazer_Diplotype"] = dpyd.get("Stargazer", "")

        # Phenotype: prefer Aldy call, fallback PyPGx, then PharmCAT
        dpyd_call = dpyd.get("Aldy", "") or dpyd.get("PyPGx", "") or dpyd.get("PharmCAT", "")
        a1, a2 = parse_diplotype(dpyd_call)

        # Override for VCF-confirmed samples
        if sample in VCF_CONFIRMED and "DPYD_note" in VCF_CONFIRMED[sample]:
            # Example: *9A/*rs112766203, activity = 0.5 + 0.5 = 1.0
            row["DPYD_Consensus_Phenotype"] = "Intermediate Metabolizer"
        else:
            row["DPYD_Consensus_Phenotype"] = infer_phenotype(a1, a2, "DPYD")

        # Carrier flags: check across ALL tools
        all_dpyd = collect_all_alleles(dpyd, "DPYD")
        row["Has_DPYD_2A"] = carrier_label(a1, a2, "*2A") if "*2A" in all_dpyd else ""
        if not row["Has_DPYD_2A"] and "*2A" in all_dpyd:
            row["Has_DPYD_2A"] = "HET"
        row["Has_DPYD_13"] = carrier_label(a1, a2, "*13") if "*13" in all_dpyd else ""
        if not row["Has_DPYD_13"] and "*13" in all_dpyd:
            row["Has_DPYD_13"] = "HET"
        row["Has_DPYD_4"] = "HET" if "*4" in all_dpyd else ""
        row["Has_DPYD_5"] = "HET" if "*5" in all_dpyd else ""
        row["Has_DPYD_9A"] = carrier_label(a1, a2, "*9A")
        if not row["Has_DPYD_9A"] and "*9A" in all_dpyd:
            row["Has_DPYD_9A"] = "HET"
        row["Has_DPYD_rs112766203"] = ""
        if any("rs112766203" in a for a in all_dpyd):
            row["Has_DPYD_rs112766203"] = "HET"

        # Apply VCF-confirmed overrides
        if sample in VCF_CONFIRMED:
            for key, val in VCF_CONFIRMED[sample].items():
                if key.startswith("Has_"):
                    row[key] = val

        # ---- CYP3A5 ----
        cyp3a5 = gene_data.get("CYP3A5", {})
        row["CYP3A5_Aldy_Diplotype"] = cyp3a5.get("Aldy", "")
        row["CYP3A5_PyPGx_Diplotype"] = cyp3a5.get("PyPGx", "")
        row["CYP3A5_PharmCAT_Diplotype"] = cyp3a5.get("PharmCAT", "")
        row["CYP3A5_Stargazer_Diplotype"] = cyp3a5.get("Stargazer", "")
        cyp3a5_call = cyp3a5.get("Aldy", "") or cyp3a5.get("PyPGx", "") or cyp3a5.get("PharmCAT", "")
        ca1, ca2 = parse_diplotype(cyp3a5_call)
        row["CYP3A5_Consensus_Phenotype"] = infer_phenotype(ca1, ca2, "CYP3A5")
        row["CYP3A5_Status"] = cyp3a5_status(ca1, ca2)

        all_3a5 = collect_all_alleles(cyp3a5, "CYP3A5")
        row["Has_CYP3A5_3"] = carrier_label(ca1, ca2, "*3")
        if not row["Has_CYP3A5_3"] and "*3" in all_3a5:
            row["Has_CYP3A5_3"] = "HET"
        row["Has_CYP3A5_6"] = "HET" if "*6" in all_3a5 else ""
        row["Has_CYP3A5_7"] = "HET" if "*7" in all_3a5 else ""

        # ---- CYP3A4 ----
        cyp3a4 = gene_data.get("CYP3A4", {})
        row["CYP3A4_Aldy_Diplotype"] = cyp3a4.get("Aldy", "")
        row["CYP3A4_PyPGx_Diplotype"] = cyp3a4.get("PyPGx", "")
        row["CYP3A4_PharmCAT_Diplotype"] = cyp3a4.get("PharmCAT", "")
        row["CYP3A4_Stargazer_Diplotype"] = cyp3a4.get("Stargazer", "")
        all_3a4 = collect_all_alleles(cyp3a4, "CYP3A4")
        row["Has_CYP3A4_22"] = "HET" if "*22" in all_3a4 else ""

        # ---- TPMT ----
        tpmt = gene_data.get("TPMT", {})
        row["TPMT_Aldy_Diplotype"] = tpmt.get("Aldy", "")
        row["TPMT_PyPGx_Diplotype"] = tpmt.get("PyPGx", "")
        row["TPMT_PharmCAT_Diplotype"] = tpmt.get("PharmCAT", "")
        row["TPMT_Stargazer_Diplotype"] = tpmt.get("Stargazer", "")
        tpmt_call = tpmt.get("Aldy", "") or tpmt.get("PyPGx", "") or tpmt.get("PharmCAT", "")
        t1, t2 = parse_diplotype(tpmt_call)
        row["TPMT_Consensus_Phenotype"] = infer_phenotype(t1, t2, "TPMT")

        all_tpmt = collect_all_alleles(tpmt, "TPMT")
        row["Has_TPMT_2"] = "HET" if "*2" in all_tpmt else ""
        row["Has_TPMT_3A"] = "HET" if "*3A" in all_tpmt else ""
        row["Has_TPMT_3B"] = "HET" if "*3B" in all_tpmt else ""
        row["Has_TPMT_3C"] = carrier_label(t1, t2, "*3C")
        if not row["Has_TPMT_3C"] and "*3C" in all_tpmt:
            row["Has_TPMT_3C"] = "HET"

        # ---- NUDT15 ----
        nudt15 = gene_data.get("NUDT15", {})
        row["NUDT15_Aldy_Diplotype"] = nudt15.get("Aldy", "")
        row["NUDT15_PyPGx_Diplotype"] = nudt15.get("PyPGx", "")
        row["NUDT15_PharmCAT_Diplotype"] = nudt15.get("PharmCAT", "")
        row["NUDT15_Stargazer_Diplotype"] = nudt15.get("Stargazer", "")
        nudt_call = nudt15.get("Aldy", "") or nudt15.get("PyPGx", "") or nudt15.get("PharmCAT", "")
        n1, n2 = parse_diplotype(nudt_call)
        row["NUDT15_Consensus_Phenotype"] = infer_phenotype(n1, n2, "NUDT15")

        all_nudt = collect_all_alleles(nudt15, "NUDT15")
        row["Has_NUDT15_2"] = carrier_label(n1, n2, "*2")
        if not row["Has_NUDT15_2"] and "*2" in all_nudt:
            row["Has_NUDT15_2"] = "HET"
        row["Has_NUDT15_3"] = carrier_label(n1, n2, "*3")
        if not row["Has_NUDT15_3"] and "*3" in all_nudt:
            row["Has_NUDT15_3"] = "HET"
        row["Has_NUDT15_4"] = "HET" if "*4" in all_nudt else ""
        row["Has_NUDT15_5"] = "HET" if "*5" in all_nudt else ""
        row["Has_NUDT15_6"] = "HET" if "*6" in all_nudt else ""

        # ---- ABCB1 ----
        abcb1 = gene_data.get("ABCB1", {})
        row["ABCB1_Stargazer_Diplotype"] = abcb1.get("Stargazer", "")

        rows.append(row)

    print(f"Built {len(rows)} rows")

    # ---- Write Excel ----
    wb = Workbook()
    ws = wb.active
    ws.title = "Diplotype Table"

    # Styles
    header_fill = PatternFill(start_color="4472C4", end_color="4472C4", fill_type="solid")
    header_font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
    data_font = Font(name="Calibri", size=10)
    het_fill = PatternFill(start_color="FFFF00", end_color="FFFF00", fill_type="solid")
    hom_fill = PatternFill(start_color="FF6666", end_color="FF6666", fill_type="solid")
    expresser_fill = PatternFill(start_color="92D050", end_color="92D050", fill_type="solid")
    non_expresser_fill = PatternFill(start_color="FFC000", end_color="FFC000", fill_type="solid")
    thin_border = Border(
        left=Side(style="thin"),
        right=Side(style="thin"),
        top=Side(style="thin"),
        bottom=Side(style="thin"),
    )

    # Gene-specific header background colors
    gene_header_fills = {
        "DPYD": PatternFill(start_color="2F5496", end_color="2F5496", fill_type="solid"),
        "CYP3A5": PatternFill(start_color="548235", end_color="548235", fill_type="solid"),
        "CYP3A4": PatternFill(start_color="BF8F00", end_color="BF8F00", fill_type="solid"),
        "TPMT": PatternFill(start_color="C55A11", end_color="C55A11", fill_type="solid"),
        "NUDT15": PatternFill(start_color="7030A0", end_color="7030A0", fill_type="solid"),
        "ABCB1": PatternFill(start_color="808080", end_color="808080", fill_type="solid"),
        "Has_DPYD": PatternFill(start_color="2F5496", end_color="2F5496", fill_type="solid"),
        "Has_CYP3A5": PatternFill(start_color="548235", end_color="548235", fill_type="solid"),
        "Has_CYP3A4": PatternFill(start_color="BF8F00", end_color="BF8F00", fill_type="solid"),
        "Has_TPMT": PatternFill(start_color="C55A11", end_color="C55A11", fill_type="solid"),
        "Has_NUDT15": PatternFill(start_color="7030A0", end_color="7030A0", fill_type="solid"),
    }

    def get_header_fill(col_name):
        for prefix, fill in gene_header_fills.items():
            if col_name.startswith(prefix):
                return fill
        return header_fill

    # Write headers
    for col_idx, h in enumerate(headers, 1):
        cell = ws.cell(row=1, column=col_idx, value=h)
        cell.font = header_font
        cell.fill = get_header_fill(h)
        cell.alignment = Alignment(horizontal="center", wrap_text=True)
        cell.border = thin_border

    # Write data
    for row_idx, row_data in enumerate(rows, 2):
        for col_idx, h in enumerate(headers, 1):
            val = row_data.get(h, "")
            cell = ws.cell(row=row_idx, column=col_idx, value=val)
            cell.font = data_font
            cell.border = thin_border
            cell.alignment = Alignment(horizontal="center")

            # Color coding for carrier flags
            if val == "HET":
                cell.fill = het_fill
                cell.font = Font(name="Calibri", size=10, bold=True)
            elif val == "HOM":
                cell.fill = hom_fill
                cell.font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")

            # CYP3A5 Status coloring
            if h == "CYP3A5_Status":
                if val == "Expresser":
                    cell.fill = expresser_fill
                elif val == "Non-Expresser":
                    cell.fill = non_expresser_fill

            # Phenotype coloring
            if "Phenotype" in h:
                if "Poor" in str(val):
                    cell.fill = PatternFill(start_color="FF6666", end_color="FF6666", fill_type="solid")
                    cell.font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
                elif "Intermediate" in str(val) and "Normal" not in str(val):
                    cell.fill = PatternFill(start_color="FFC000", end_color="FFC000", fill_type="solid")
                    cell.font = Font(name="Calibri", size=10, bold=True)

    # Auto-width columns
    for col_idx in range(1, len(headers) + 1):
        max_len = len(str(headers[col_idx - 1]))
        for row_idx in range(2, min(len(rows) + 2, 52)):  # Sample first 50 rows
            cell_val = ws.cell(row=row_idx, column=col_idx).value
            if cell_val:
                max_len = max(max_len, len(str(cell_val)))
        ws.column_dimensions[get_column_letter(col_idx)].width = min(max_len + 3, 40)

    # Freeze panes
    ws.freeze_panes = "B2"

    # ---- Carrier Summary sheet ----
    ws2 = wb.create_sheet("Carrier Summary")
    summary_headers = ["Variant", "HET Count", "HOM Count", "Total Carriers",
                       "Carrier Freq (%)", "Population Context"]
    for ci, sh in enumerate(summary_headers, 1):
        cell = ws2.cell(row=1, column=ci, value=sh)
        cell.font = Font(bold=True, name="Calibri", size=10)
        cell.fill = PatternFill(start_color="D9E2F3", end_color="D9E2F3", fill_type="solid")
        cell.border = thin_border

    # Population context notes
    pop_context = {
        "Has_DPYD_2A": "AF ~1-2% globally; ~0.1% in South Asians",
        "Has_DPYD_13": "Very rare globally (<0.1%)",
        "Has_DPYD_4": "AF ~0.1% globally",
        "Has_DPYD_5": "AF ~5-10% in South Asians",
        "Has_DPYD_9A": "AF ~15-25% in South Asians",
        "Has_DPYD_rs112766203": "Rare; CPIC activity score 0.5",
        "Has_CYP3A5_3": "AF ~70-95% depending on ethnicity",
        "Has_CYP3A5_6": "More common in African populations",
        "Has_CYP3A5_7": "More common in African populations",
        "Has_CYP3A4_22": "AF ~3-8% globally",
        "Has_TPMT_2": "AF ~0.2-0.5% globally",
        "Has_TPMT_3A": "AF ~3-5% in Europeans; rare in Asians",
        "Has_TPMT_3B": "Rare globally",
        "Has_TPMT_3C": "AF ~2-4% in East/South Asians",
        "Has_NUDT15_2": "AF ~1-3% in East/South Asians",
        "Has_NUDT15_3": "AF ~7-10% in East/South Asians",
        "Has_NUDT15_4": "Rare globally",
        "Has_NUDT15_5": "AF ~1-3% globally",
        "Has_NUDT15_6": "AF ~1-2% in South Asians",
    }

    carrier_cols = [h for h in headers if h.startswith("Has_")]
    for i, cc in enumerate(carrier_cols, 2):
        het_count = sum(1 for r in rows if r.get(cc, "") == "HET")
        hom_count = sum(1 for r in rows if r.get(cc, "") == "HOM")
        total = het_count + hom_count
        freq = (total / len(rows) * 100) if rows else 0
        ws2.cell(row=i, column=1, value=cc).border = thin_border
        ws2.cell(row=i, column=2, value=het_count).border = thin_border
        ws2.cell(row=i, column=3, value=hom_count).border = thin_border
        ws2.cell(row=i, column=4, value=total).border = thin_border
        ws2.cell(row=i, column=5, value=round(freq, 1)).border = thin_border
        ws2.cell(row=i, column=6, value=pop_context.get(cc, "")).border = thin_border

        # Highlight rows with carriers
        if total > 0:
            for ci2 in range(1, 7):
                ws2.cell(row=i, column=ci2).fill = PatternFill(
                    start_color="E2EFDA", end_color="E2EFDA", fill_type="solid"
                )

    for col_idx in range(1, 7):
        ws2.column_dimensions[get_column_letter(col_idx)].width = [25, 12, 12, 15, 15, 45][col_idx-1]

    # ---- Legend sheet ----
    ws3 = wb.create_sheet("Legend")
    legend_data = [
        ("Color Code", "Meaning"),
        ("Yellow (HET)", "Heterozygous carrier for the variant allele"),
        ("Red (HOM)", "Homozygous carrier for the variant allele"),
        ("Green (CYP3A5 Status)", "CYP3A5 Expresser: carries at least one *1 allele"),
        ("Orange (CYP3A5 Status)", "CYP3A5 Non-Expresser: no functional *1 allele"),
        ("Orange (Phenotype)", "Intermediate Metabolizer: reduced enzyme activity"),
        ("Red (Phenotype)", "Poor Metabolizer: minimal or absent enzyme activity"),
        ("", ""),
        ("Abbreviation", "Definition"),
        ("HET", "Heterozygous: one copy of the variant allele"),
        ("HOM", "Homozygous: two copies of the variant allele"),
        ("", ""),
        ("Tools Used", "Version"),
        ("Aldy", "v4.8.3 (BAM-based star-allele caller)"),
        ("PyPGx", "BAM-based batch NGS pipeline"),
        ("PharmCAT", "v3.4.0 (Beagle-phased VCF to clinical report)"),
        ("Stargazer", "v2.0.3 (BAM+VCF, depth-normalized genotyping)"),
        ("", ""),
        ("Notes", ""),
        ("Phenotype inference", "Based on CPIC activity scores (June 2025 guidelines)"),
        ("Carrier flags", "Derived from star-allele calls across all 4 tools"),
        ("VCF-confirmed", "Carriers confirmed by direct bcftools VCF position query"),
        ("", "Example: DPYD rs112766203 HET = *9A/*rs112766203 (activity 0.5+0.5=1.0, IM)"),
        ("", "Example: NUDT15 *2 (c.415C>T + c.55_56insGAGTCG in cis)"),
        ("", ""),
        ("Cohort", "N=151 pediatric WES samples (Roche KAPA HyperExome, Illumina NovaSeq)"),
        ("Institution", "St. John's Medical College Hospital, Bangalore"),
    ]
    for i, (a, b) in enumerate(legend_data, 1):
        c1 = ws3.cell(row=i, column=1, value=a)
        c2 = ws3.cell(row=i, column=2, value=b)
        if i == 1 or a in ("Abbreviation", "Tools Used", "Notes"):
            c1.font = Font(bold=True, name="Calibri", size=10)
            c2.font = Font(bold=True, name="Calibri", size=10)
        else:
            c1.font = Font(name="Calibri", size=10)
            c2.font = Font(name="Calibri", size=10)
    ws3.column_dimensions["A"].width = 25
    ws3.column_dimensions["B"].width = 65

    # Save
    wb.save(OUTPUT_XLSX)
    print(f"Saved to {OUTPUT_XLSX}")

    # Print stats
    print(f"\n=== Carrier Summary (N={len(rows)}) ===")
    for cc in carrier_cols:
        het = sum(1 for r in rows if r.get(cc, "") == "HET")
        hom = sum(1 for r in rows if r.get(cc, "") == "HOM")
        total = het + hom
        if total > 0:
            print(f"  {cc}: {het} HET + {hom} HOM = {total} carriers ({total/len(rows)*100:.1f}%)")

    # Print phenotype distributions for key genes
    print(f"\n=== Phenotype Distributions ===")
    for gene in ["DPYD", "CYP3A5", "TPMT", "NUDT15"]:
        col = f"{gene}_Consensus_Phenotype"
        pheno_counts = defaultdict(int)
        for r in rows:
            p = r.get(col, "Unknown")
            pheno_counts[p] += 1
        print(f"  {gene}:")
        for p, c in sorted(pheno_counts.items(), key=lambda x: -x[1]):
            print(f"    {p}: {c} ({c/len(rows)*100:.1f}%)")


if __name__ == "__main__":
    main()
