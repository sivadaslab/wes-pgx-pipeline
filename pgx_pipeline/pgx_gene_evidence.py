#!/usr/bin/env python3
"""
╔══════════════════════════════════════════════════════════════════╗
║       GENE EVIDENCE MODULE — WES Callability & Confidence        ║
║                                                                   ║
║  Capture kit: Roche KAPA HyperExome                               ║
║  References:                                                       ║
║    Lin et al. 2026    — KAPA + Aldy WES/WGS validation, N=3562    ║
║    Maggo et al. 2025  — DRAGEN + PyPGx on pediatric WES, N=1777  ║
║    Cardoso-Moreira et al. 2025 — 4-tool benchmark (GeT-RM)       ║
║    Tafazoli et al. 2022 — multi-tool concordance, N=100          ║
║    Halman et al. 2024 — depth-dependent tool evaluation          ║
║    Twesigomwe et al. 2020 — CYP2D6 ensemble genotyping           ║
╚══════════════════════════════════════════════════════════════════╝

Consensus design:
  The consensus algorithm uses UNWEIGHTED majority voting across all four
  tools. No tool's call is pre-privileged as "Tier 1." The Aldy_PyPGx
  agreement column is INFORMATIONAL — published benchmarks show these two
  tend to be most accurate, so their agreement/disagreement is useful
  context for manual review, but it does not override the consensus.

  Allele normalization handles: diplotype order (*4/*1 = *1/*4),
  sub-allele notation (*3A ≈ *3 for concordance), and separator variants.

Import into unified_pgx_pipeline.py:
    from pgx_gene_evidence import GENE_EVIDENCE, generate_callability_report, ...

Or run standalone:
    python3 pgx_gene_evidence.py --output-dir /path/to/results
"""

import csv
import os
import logging
from collections import defaultdict, Counter
from datetime import datetime
import re

# ╔══════════════════════════════════════════════════════════════╗
# ║           GENE EVIDENCE DICTIONARY                           ║
# ║  One entry per CPIC-actionable pharmacogene                  ║
# ╚══════════════════════════════════════════════════════════════╝
#
# Fields:
#   wes_confidence:  HIGH / MODERATE / LOW
#   benchmark_top_performers: Tools shown to be most accurate in published benchmarks (informational)
#   lin_concordance: WES/WGS concordance from Lin et al. 2026 (%)
#   callable_alleles:   Star alleles whose defining variants are fully in exons
#   partial_alleles:    Alleles partially captured (some defining variants missing)
#   uncallable_alleles: Alleles whose key variants are outside WES capture
#   uncallable_reason:  Why certain alleles can't be called
#   clinical_note:      Interpretive guidance for the clinician
#   citations:          Key references supporting the evidence

GENE_EVIDENCE = {

    # ── HIGH CONFIDENCE (Lin et al. 100% WES/WGS concordance) ──────

    "CYP2C9": {
        "wes_confidence": "HIGH",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": 100,
        "callable_alleles": [
            "*1", "*2", "*3", "*5", "*6", "*8", "*11", "*12", "*13", "*14",
            "*15", "*18", "*27", "*29", "*31", "*33", "*39", "*43",
        ],
        "partial_alleles": [],
        "uncallable_alleles": [],
        "uncallable_reason": "None — all common defining variants are exonic",
        "clinical_note": (
            "Fully callable from Roche KAPA WES. All CPIC-level alleles have "
            "exonic defining variants. Tafazoli et al. showed 98% inter-tool "
            "agreement for this gene. Cardoso-Moreira 2025 confirmed Aldy and "
            "PyPGx are co-equal top performers."
        ),
        "citations": ["Lin 2026", "Tafazoli 2022", "Cardoso-Moreira 2025"],
    },

    "CYP2C19": {
        "wes_confidence": "HIGH",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": 100,
        "callable_alleles": [
            "*1", "*2", "*3", "*4A", "*4B", "*5", "*6", "*7", "*8", "*9",
            "*10", "*13", "*15", "*22", "*24", "*25", "*28", "*35", "*38",
        ],
        "partial_alleles": [],
        "uncallable_alleles": [],
        "uncallable_reason": (
            "BED FILE VERIFIED: rs12248560 (*17 promoter) has a specific 1bp "
            "probe at chr10:94761899-94761900 in the KAPA HyperExome BED. "
            "This variant IS captured, contrary to general WES assumptions. "
            "However, 1bp probes may yield variable coverage — verify empirically "
            "with per-sample depth at this position."
        ),
        "clinical_note": (
            "REVISED — *17 IS captured by KAPA HyperExome (1bp probe confirmed "
            "in BED file). All major CYP2C19 alleles are callable from this kit. "
            "Clinically significant for clopidogrel and PPIs."
        ),
        "citations": ["Lin 2026", "Tafazoli 2022", "van der Lee 2020", "Maggo 2025",
                       "BED file empirical verification"],
    },

    "CYP3A5": {
        "wes_confidence": "HIGH",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": 100,
        "callable_alleles": ["*1", "*3", "*6", "*7"],
        "partial_alleles": [],
        "uncallable_alleles": [],
        "uncallable_reason": (
            "*3 (rs776746) is intronic but near a splice site; most WES kits "
            "including KAPA HyperExome capture this region. Lin et al. confirmed "
            "100% concordance."
        ),
        "clinical_note": (
            "Fully callable on KAPA HyperExome. *3 is the most clinically relevant "
            "allele (tacrolimus dosing) and is reliably captured by KAPA HyperExome. "
            "Note: Maggo et al. 2025 found their exome kit (non-KAPA) missed *3 — "
            "callability of this allele is kit-dependent. Verify your BED file "
            "covers rs776746."
        ),
        "citations": ["Lin 2026", "Maggo 2025"],
    },

    "CYP4F2": {
        "wes_confidence": "HIGH",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": 100,
        "callable_alleles": ["*1", "*2", "*3", "*4"],
        "partial_alleles": [],
        "uncallable_alleles": [],
        "uncallable_reason": "None — all defining variants are exonic",
        "clinical_note": "Fully callable. Relevant for warfarin dose adjustment.",
        "citations": ["Lin 2026"],
    },

    "DPYD": {
        "wes_confidence": "HIGH",
        "benchmark_top_performers": "PyPGx >= Aldy",
        "lin_concordance": 100,
        "callable_alleles": [
            "*1", "*2A", "*5", "*6", "*9A", "*9B", "*10", "*13",
            "rs67376798", "rs17376848", "rs75017182",
        ],
        "partial_alleles": [],
        "uncallable_alleles": [],
        "uncallable_reason": (
            "*2A (c.1905+1G>A, rs3918290) is an intronic splice-site variant "
            "but is captured by most WES kits including KAPA. Lin et al. "
            "confirmed 100% concordance."
        ),
        "clinical_note": (
            "Fully callable for CPIC-actionable variants. Critical for "
            "fluoropyrimidine (5-FU, capecitabine) toxicity prevention. "
            "Maggo et al. 2025 showed PyPGx correctly called *9/*9 diplotypes "
            "that DRAGEN missed on exome data, suggesting PyPGx may have a "
            "slight edge for DPYD complex haplotypes on WES."
        ),
        "citations": ["Lin 2026", "Maggo 2025", "Cardoso-Moreira 2025"],
    },

    "G6PD": {
        "wes_confidence": "HIGH",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": 100,
        "callable_alleles": [
            "*B", "*A", "*A-", "*Mediterranean", "*Canton", "*Kaiping",
            "*Chatham", "*Coimbra", "*Orissa", "*Kalyan-Kerala",
            "*Taiwan-Hakka",
        ],
        "partial_alleles": [],
        "uncallable_alleles": [],
        "uncallable_reason": "None — all common defining variants are exonic",
        "clinical_note": (
            "Fully callable. X-linked gene — males are hemizygous. "
            "Females heterozygous for G6PD variants have 'variable' phenotype "
            "due to X-inactivation; ~10% may have enzyme activity <30% of normal."
        ),
        "citations": ["Lin 2026"],
    },

    "IFNL3": {
        "wes_confidence": "HIGH",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": 100,
        "callable_alleles": ["rs12979860"],
        "partial_alleles": [],
        "uncallable_alleles": [],
        "uncallable_reason": "None",
        "clinical_note": "Fully callable. Relevant for HCV treatment response prediction.",
        "citations": ["Lin 2026"],
    },

    "NUDT15": {
        "wes_confidence": "HIGH",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": 100,
        "callable_alleles": ["*1", "*2", "*3", "*4", "*5", "*6", "*7", "*9"],
        "partial_alleles": [],
        "uncallable_alleles": [],
        "uncallable_reason": "None — all defining variants are exonic",
        "clinical_note": (
            "Fully callable. Critical for thiopurine dosing (azathioprine, "
            "mercaptopurine). Particularly important in East/South Asian "
            "populations where *2 and *3 are common (~10.5% combined AF in "
            "Taiwanese)."
        ),
        "citations": ["Lin 2026"],
    },

    "SLCO1B1": {
        "wes_confidence": "HIGH",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": 100,
        "callable_alleles": [
            "*1", "*5", "*14", "*15", "*17", "*20", "*31", "*37", "*45",
        ],
        "partial_alleles": ["*1B"],
        "uncallable_alleles": [],
        "uncallable_reason": (
            "*1B (rs2306283, c.388A>G) is exonic and captured. Note: "
            "Tafazoli et al. reported 43% full agreement, but discrepancies "
            "were largely due to nomenclature differences between tools, "
            "not variant-level disagreement."
        ),
        "clinical_note": (
            "Fully callable for clinically actionable alleles. Relevant for "
            "statin myopathy risk. *5 (rs4149056) is the primary variant of "
            "interest for CPIC statin guidelines."
        ),
        "citations": ["Lin 2026", "Tafazoli 2022"],
    },

    "TPMT": {
        "wes_confidence": "HIGH",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": 100,
        "callable_alleles": [
            "*1", "*2", "*3A", "*3B", "*3C", "*3D", "*4", "*5", "*6",
            "*7", "*8", "*9", "*10", "*12", "*23",
        ],
        "partial_alleles": [],
        "uncallable_alleles": [],
        "uncallable_reason": "None — all defining variants are exonic",
        "clinical_note": (
            "Fully callable. Used with NUDT15 for thiopurine dosing. "
            "*3A is the most common reduced-function allele in Europeans."
        ),
        "citations": ["Lin 2026"],
    },

    "UGT1A1": {
        "wes_confidence": "HIGH",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": 100,
        "callable_alleles": [
            "*1", "*6", "*27", "*36", "*37", "*60", "*80", "*93", "*112",
        ],
        "partial_alleles": ["*28"],
        "uncallable_alleles": [],
        "uncallable_reason": (
            "*28 is a TA repeat (TA)7 vs (TA)6 in the TATA box promoter "
            "region. Some WES kits capture this; Lin et al. showed 100% "
            "concordance with KAPA HyperExome, suggesting the kit does cover "
            "this region. However, indel calling of short tandem repeats is "
            "inherently noisy — validate carefully."
        ),
        "clinical_note": (
            "Callable with caveats. *28 detection depends on kit probe design "
            "and indel caller sensitivity. Relevant for atazanavir and "
            "irinotecan dosing."
        ),
        "citations": ["Lin 2026", "Tafazoli 2022"],
    },

    "CFTR": {
        "wes_confidence": "HIGH",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": 100,
        "callable_alleles": ["*WT", "*F508del", "*G551D", "*R117H"],
        "partial_alleles": [],
        "uncallable_alleles": [],
        "uncallable_reason": "None — defining variants are exonic",
        "clinical_note": "Fully callable. Relevant for ivacaftor/lumacaftor eligibility.",
        "citations": ["Lin 2026"],
    },

    # ── MODERATE CONFIDENCE ─────────────────────────────────────────

    "CYP2B6": {
        "wes_confidence": "MODERATE",
        "benchmark_top_performers": "Consensus",
        "lin_concordance": 90,
        "callable_alleles": [
            "*1", "*4", "*5", "*6", "*7", "*9", "*18", "*22", "*26",
        ],
        "partial_alleles": ["*6", "*9"],
        "uncallable_alleles": [],
        "uncallable_reason": (
            "CYP2B7 pseudogene has high sequence homology with CYP2B6, "
            "causing short-read misalignment. Lin et al. showed 90% concordance "
            "(1 of 10 samples miscalled *9 instead of *6 from WES). "
            "Halman 2024 confirmed ~85.7% concordance across all tools for "
            "this gene. No single tool is clearly superior."
        ),
        "clinical_note": (
            "Use with caution. *6 vs *9 disambiguation is unreliable from WES "
            "due to CYP2B7 pseudogene interference. Multi-tool consensus "
            "provides better confidence than any single caller. Relevant for "
            "efavirenz and methadone dosing."
        ),
        "citations": ["Lin 2026", "Tafazoli 2022", "Halman 2024"],
    },

    "NAT2": {
        "wes_confidence": "MODERATE",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": None,  # Not tested by Lin et al.
        "callable_alleles": [
            "*4", "*5A", "*5B", "*5C", "*6A", "*6B", "*7A", "*7B",
            "*12A", "*13", "*14",
        ],
        "partial_alleles": [],
        "uncallable_alleles": [],
        "uncallable_reason": (
            "Most NAT2 variants are in a single exon and are well-captured. "
            "However, NAT2 was only recently transferred to PharmVar (2024) "
            "and nomenclature underwent substantial changes, so tool support "
            "may be inconsistent."
        ),
        "clinical_note": (
            "Likely callable but not validated on KAPA kit specifically. "
            "Relevant for isoniazid dosing in TB treatment."
        ),
        "citations": ["Cardoso-Moreira 2025"],
    },

    # ── LOW CONFIDENCE ─────────────────────────────────────────────

    "CYP2D6": {
        "wes_confidence": "LOW",
        "benchmark_top_performers": "None — WGS or targeted panel required",
        "lin_concordance": None,  # Excluded from validation
        "callable_alleles": [
            "*2", "*3", "*6", "*7", "*8", "*9", "*10", "*14",
            "*17", "*29", "*41",
        ],
        "partial_alleles": ["*4", "*41"],
        "uncallable_alleles": [
            "*5 (whole-gene deletion)",
            "*13 (CYP2D6/2D7 hybrid)",
            "*36 (gene conversion)",
            "*68 (CYP2D6::CYP2D7 hybrid)",
            "Gene duplications (*1xN, *2xN, *4xN)",
        ],
        "uncallable_reason": (
            "CYP2D6 is surrounded by the CYP2D7 and CYP2D8 pseudogenes "
            "with >90% sequence identity. WES short reads mismap between "
            "these loci. Structural variants (deletions, duplications, "
            "hybrid genes) cannot be detected from WES because copy number "
            "calling requires uniform coverage, which WES does not provide. "
            "*4 (rs3892097) is an intronic splice variant that may or may not "
            "be captured depending on probe design. Lin et al. excluded CYP2D6 "
            "entirely. Tafazoli et al. showed only 8% full agreement across "
            "4 tools on WES data."
        ),
        "clinical_note": (
            "DO NOT use WES-based CYP2D6 calls for clinical decisions. "
            "SNV-based alleles (*2, *10, etc.) may be called but cannot be "
            "combined with CNV data, making diplotype assignment unreliable. "
            "CYP2D6 metabolizes ~25% of drugs — use WGS, long-read sequencing, "
            "or a validated CYP2D6-specific assay (e.g., Cyrius, TaqMan CNV)."
        ),
        "citations": ["Lin 2026", "Tafazoli 2022", "Twesigomwe 2020"],
    },

    "VKORC1": {
        "wes_confidence": "MODERATE",
        "benchmark_top_performers": "Consensus — tool-dependent accuracy",
        "lin_concordance": 30,
        "callable_alleles": [],
        "partial_alleles": ["*H1–*H7 (all defining variants have probes in BED)"],
        "uncallable_alleles": [],
        "uncallable_reason": (
            "BED FILE VERIFIED: rs9923231 (-1639G>A, the critical warfarin variant) "
            "has a specific 1bp probe at chr16:31096367-31096368. Additionally, "
            "rs9934438, rs2359612, rs7294, rs8050894, rs17708472, rs2884737, and "
            "rs7196161 all have dedicated probes. The KAPA kit explicitly targets "
            "the entire VKORC1 haplotype-defining variant set. Lin et al.'s 30% "
            "concordance was likely a TOOL-SIDE issue (Aldy not correctly handling "
            "1bp probe coverage), not a capture issue. Upgraded from LOW to MODERATE."
        ),
        "clinical_note": (
            "REVISED — All key VKORC1 variants ARE captured by KAPA HyperExome "
            "(8 dedicated probes verified in BED file). Low concordance in Lin et al. "
            "was tool-dependent. Multi-tool consensus may recover accuracy. "
            "Verify per-sample coverage depth at rs9923231. Critical for warfarin dosing."
        ),
        "citations": ["Lin 2026", "Tafazoli 2022", "BED file empirical verification"],
    },

    "CYP3A4": {
        "wes_confidence": "MODERATE",
        "benchmark_top_performers": "Aldy, PyPGx",
        "lin_concordance": None,  # Not in Lin et al. core list
        "callable_alleles": ["*1", "*2", "*3", "*6", "*8", "*11", "*12", "*13", "*17", "*18", "*22"],
        "partial_alleles": ["*1B"],
        "uncallable_alleles": [],
        "uncallable_reason": (
            "*1B (rs2740574) is in the promoter/5'-flanking region and may not "
            "be captured. Most other alleles have exonic defining variants."
        ),
        "clinical_note": (
            "Mostly callable. *22 (intron 6, rs35599367) is a key allele for "
            "reduced function — check if your kit captures this specific region."
        ),
        "citations": ["Halman 2024"],
    },
}


# ╔══════════════════════════════════════════════════════════════╗
# ║         CALLABILITY REPORT GENERATOR                         ║
# ╚══════════════════════════════════════════════════════════════╝

def generate_callability_report(output_dir):
    """
    Write a CSV documenting which alleles are callable, partially callable,
    or uncallable from Roche KAPA HyperExome WES data, for each gene.
    """
    report_path = os.path.join(output_dir, "WES_CALLABILITY_REPORT.csv")
    os.makedirs(output_dir, exist_ok=True)

    with open(report_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "Gene",
            "WES_Confidence",
            "Benchmark_Top_Performers",
            "Lin_WES_WGS_Concordance_%",
            "Callable_Alleles",
            "Partially_Callable_Alleles",
            "Uncallable_Alleles",
            "Uncallable_Reason",
            "Clinical_Note",
            "Citations",
        ])

        for gene in sorted(GENE_EVIDENCE.keys()):
            ev = GENE_EVIDENCE[gene]
            writer.writerow([
                gene,
                ev["wes_confidence"],
                ev["benchmark_top_performers"],
                ev["lin_concordance"] if ev["lin_concordance"] is not None else "Not tested",
                "; ".join(ev["callable_alleles"]) if ev["callable_alleles"] else "None",
                "; ".join(ev["partial_alleles"]) if ev["partial_alleles"] else "None",
                "; ".join(ev["uncallable_alleles"]) if ev["uncallable_alleles"] else "None",
                ev["uncallable_reason"],
                ev["clinical_note"],
                "; ".join(ev["citations"]),
            ])

    logging.info(f"  ✅ Callability report: {report_path}")
    return report_path


# ╔══════════════════════════════════════════════════════════════╗
# ║                 ALLELE NORMALIZATION                         ║
# ╚══════════════════════════════════════════════════════════════╝

def normalize_diplotype(raw_call):
    """
    Normalize a star-allele diplotype string for comparison.

    Handles:
      1. Whitespace removal
      2. Case normalization
      3. Diplotype allele ordering (*4/*1 → *1/*4)
      4. Sub-allele stripping for comparison (*3A → *3)
      5. Common separator variants (/, |, ,)

    Returns (normalized_string, sort_key) where sort_key is used for
    comparison and normalized_string preserves some readability.
    """
    if not raw_call or raw_call.strip() in ("", "-", "NA", "N/A", "None"):
        return ("", "")

    s = raw_call.strip()

    # Strip gene name prefixes before star-allele notation
    # Handles: "CYP2C19 *2/*3", "CYP2D6*1/*4", "SLCO1B1 *5/*15"
    if "*" in s:
        s = "*" + s.split("*", 1)[1]

    # Normalize separators: accept / | , as diplotype delimiters
    s = re.sub(r"\s*[/|,]\s*", "/", s)

    # Split into alleles
    alleles = s.split("/")

    normalized_alleles = []
    sort_alleles = []

    for allele in alleles:
        a = allele.strip().lower()
        # Remove leading/trailing whitespace within allele
        a = re.sub(r"\s+", "", a)

        # Ensure star prefix consistency
        if a and not a.startswith("*") and re.match(r"^\d", a):
            a = "*" + a

        normalized_alleles.append(a)

        # For the sort key: strip sub-allele letters for comparison
        # *3A, *3B, *3C all compare as *3
        # But keep the full version in normalized output
        sort_a = re.sub(r"^(\*\d+)[a-z]+$", r"\1", a)
        sort_alleles.append(sort_a)

    # Sort alleles so *1/*4 == *4/*1
    paired_norm = sorted(zip(sort_alleles, normalized_alleles))
    sort_key = "/".join(s for s, _ in paired_norm)
    normalized = "/".join(n for _, n in paired_norm)

    return (normalized, sort_key)


def diplotypes_match(call_a, call_b):
    """
    Compare two diplotype calls after normalization.
    Returns True if they represent the same genotype.
    """
    _, key_a = normalize_diplotype(call_a)
    _, key_b = normalize_diplotype(call_b)
    if not key_a or not key_b:
        return False
    return key_a == key_b


# ╔══════════════════════════════════════════════════════════════╗
# ║    CONFLICT CLASSIFICATION (Tafazoli et al. style)           ║
# ╚══════════════════════════════════════════════════════════════╝

def classify_conflict(call_list):
    """
    Given a list of (pipeline_name, raw_call) tuples, classify the
    conflict pattern following Tafazoli et al.'s categories.

    Uses normalized diplotype comparison so that:
      *1/*4 == *4/*1 (allele order)
      *3A == *3 (sub-allele level, for concordance purposes)

    Returns (pattern_label, n_concordant, consensus_call)
    """
    # Normalize all calls
    entries = []
    for name, raw in call_list:
        norm, sort_key = normalize_diplotype(raw)
        if sort_key:  # skip empty calls
            entries.append((name, raw, norm, sort_key))

    n = len(entries)
    if n == 0:
        return ("NO_DATA", 0, "")

    sort_keys = [sk for _, _, _, sk in entries]
    counts = Counter(sort_keys)
    most_common_key, most_common_count = counts.most_common(1)[0]

    # Find the original call for the most common normalized key
    consensus_raw = ""
    for _, raw, _, sk in entries:
        if sk == most_common_key:
            consensus_raw = raw
            break

    if n == 1:
        return ("SINGLE_CALLER", 1, consensus_raw)

    n_unique = len(counts)

    if n_unique == 1:
        return (f"ALL_AGREE_{n}of{n}", n, consensus_raw)

    if most_common_count >= 3:
        minority = n - most_common_count
        return (f"{most_common_count}vs{minority}", most_common_count, consensus_raw)

    if most_common_count == 2:
        remaining = sorted(counts.values(), reverse=True)
        if len(remaining) == 2 and remaining[1] == 2:
            return ("2vs2", 0, "REVIEW")
        elif len(remaining) == 2 and remaining[1] == 1:
            return ("2vs1", 2, consensus_raw)
        elif len(remaining) >= 3:
            return ("2vs1vs1", 2, consensus_raw)

    return ("ALL_DIFFERENT", 0, "REVIEW")


# ╔══════════════════════════════════════════════════════════════╗
# ║        CPIC-BASED PHENOTYPE INFERENCE FROM DIPLOTYPES        ║
# ╚══════════════════════════════════════════════════════════════╝
#
# Activity Score (AS) system per CPIC guidelines.
# Each star allele has a function value → mapped to an activity score.
# Diplotype AS = allele1_AS + allele2_AS → maps to phenotype.
#
# Sources: CPIC gene-specific guideline supplements, PharmGKB
#          allele functionality tables (accessed 2025).

# Allele → Activity Score mapping per gene
# Convention: Normal=1.0, Decreased=0.5, No Function=0, Increased=1.5 or 2.0
# Gene-specific where CPIC defines different scoring

ALLELE_ACTIVITY_SCORES = {

    "CYP2C19": {
        # Increased function
        "*17": 2.0,
        # Normal function
        "*1": 1.0, "*15": 1.0, "*28": 1.0, "*33": 1.0, "*35": 1.0,
        # Decreased function — not currently defined for CYP2C19 in CPIC
        # No function
        "*2": 0, "*3": 0, "*4A": 0, "*4B": 0, "*5": 0, "*6": 0,
        "*7": 0, "*8": 0, "*22": 0, "*24": 0, "*25": 0, "*38": 0,
        # Uncertain / unknown
        "*9": None, "*10": None, "*13": None,
    },

    "CYP2C9": {
        # Normal function (AS = 1)
        "*1": 1.0,
        # Decreased function (AS = 0.5)
        "*2": 0.5, "*5": 0.5, "*8": 0.5, "*11": 0.5,
        # No function (AS = 0)
        "*3": 0, "*6": 0, "*13": 0, "*15": 0,
        # Uncertain
        "*12": None, "*14": None, "*27": None,
    },

    "CYP3A5": {
        # Normal function
        "*1": 1.0,
        # No function
        "*3": 0, "*6": 0, "*7": 0,
    },

    "CYP2D6": {
        # Increased function (gene duplication)
        # Note: WES cannot reliably detect duplications
        # Normal function (AS = 1)
        "*1": 1.0, "*2": 1.0, "*27": 1.0, "*39": 1.0,
        # Decreased function (AS = 0.5)
        "*9": 0.5, "*10": 0.5, "*17": 0.5, "*29": 0.5, "*41": 0.5,
        # No function (AS = 0)
        "*3": 0, "*4": 0, "*5": 0, "*6": 0, "*7": 0, "*8": 0,
        "*11": 0, "*12": 0, "*13": 0, "*14": 0, "*15": 0, "*36": 0,
        "*56": 0, "*68": 0,
        # Uncertain
        "*22": None,
    },

    "CYP2B6": {
        # Normal function
        "*1": 1.0, "*4": 1.0, "*22": 1.0,
        # Decreased function
        "*9": 0.5,
        # No function
        "*6": 0, "*18": 0,
        # Increased function
        "*26": 1.5,
    },

    "DPYD": {
        # DPYD uses a different AS system (0, 0.5, 1, 1.5, 2 per allele)
        # Normal activity (AS = 1)
        "*1": 1.0, "*4": 1.0, "*6": 1.0, "*9A": 1.0, "*9B": 1.0,
        # Decreased activity (AS = 0.5)
        "*2A": 0, "rs67376798": 0.5, "rs75017182": 0.5,
        "rs17376848": 1.0,  # Normal function per CPIC
        # No activity (AS = 0)
        "*13": 0, "*5": 0.5,
    },

    "SLCO1B1": {
        # SLCO1B1 uses function categories
        # Normal function (AS = 1)
        "*1": 1.0, "*1b": 1.0, "*1B": 1.0,
        # Decreased function (AS = 0.5)
        "*5": 0.5, "*15": 0.5, "*17": 0.5, "*31": 0.5, "*45": 0.5,
        # Poor function (AS = 0)
        "*14": 0, "*37": 0,
    },

    "TPMT": {
        # Normal function
        "*1": 1.0,
        # No function
        "*2": 0, "*3a": 0, "*3b": 0, "*3c": 0, "*3A": 0, "*3B": 0, "*3C": 0,
        "*3": 0, "*4": 0,
    },

    "NUDT15": {
        # Normal function
        "*1": 1.0,
        # Uncertain/decreased
        "*4": 0.5, "*5": 0.5, "*7": 0.5, "*9": 0.5,
        # No function
        "*2": 0, "*3": 0, "*6": 0,
    },

    "UGT1A1": {
        # Normal function
        "*1": 1.0, "*36": 1.0,
        # Decreased function
        "*6": 0.5, "*28": 0.5, "*37": 0.5, "*80": 1.0,
        # UGT1A1 often uses *80+*28 combinations; simplified here
        "*60": 1.0, "*93": 1.0, "*112": 1.0,
    },

    "CYP4F2": {
        "*1": 1.0,
        "*2": 1.0,  # Normal
        "*3": 0.5,  # Increased warfarin dose phenotype
    },

    "G6PD": {
        # G6PD uses WHO class system, not activity scores
        # Normal
        "*B": 1.0,
        # Deficient (Class II/III)
        "*A": 1.0,  # A is normal
        "*A-": 0,   # A- is deficient
        "*Mediterranean": 0,
        "*Canton": 0,
        "*Kaiping": 0,
        "*Chatham": 0,
        "*Coimbra": 0,
        "*Taiwan-Hakka": 0,
    },

    "IFNL3": {
        # Binary: favorable vs unfavorable
        "rs12979860 C/C": 1.0,
        "rs12979860 C/T": 0.5,
        "rs12979860 T/T": 0,
    },
}

# Diplotype total AS → Phenotype mapping per gene
# These follow CPIC's diplotype-to-phenotype translation tables

PHENOTYPE_THRESHOLDS = {
    "CYP2C19": [
        # (min_AS, max_AS, phenotype)
        (0, 0, "Poor Metabolizer"),
        (0.5, 1.0, "Intermediate Metabolizer"),
        (1.5, 1.5, "Normal Metabolizer"),        # *1/*1 variant
        (2.0, 2.0, "Normal Metabolizer"),         # standard *1/*1
        (2.5, 2.5, "Rapid Metabolizer"),
        (3.0, 4.0, "Ultrarapid Metabolizer"),
    ],
    "CYP2C9": [
        (0, 0, "Poor Metabolizer"),
        (0.5, 0.5, "Poor Metabolizer"),
        (1.0, 1.0, "Intermediate Metabolizer"),
        (1.5, 1.5, "Intermediate Metabolizer"),
        (2.0, 2.0, "Normal Metabolizer"),
    ],
    "CYP3A5": [
        (0, 0, "Poor Metabolizer"),
        (0.5, 1.0, "Intermediate Metabolizer"),
        (1.5, 2.0, "Normal Metabolizer"),
    ],
    "CYP2D6": [
        (0, 0, "Poor Metabolizer"),
        (0.25, 1.0, "Intermediate Metabolizer"),
        (1.25, 2.25, "Normal Metabolizer"),
        (2.5, 99, "Ultrarapid Metabolizer"),
    ],
    "CYP2B6": [
        (0, 0, "Poor Metabolizer"),
        (0.5, 1.0, "Intermediate Metabolizer"),
        (1.5, 2.0, "Normal Metabolizer"),
        (2.5, 99, "Rapid Metabolizer"),
    ],
    "DPYD": [
        (0, 0, "Poor Metabolizer"),
        (0.5, 1.0, "Intermediate Metabolizer"),
        (1.5, 2.0, "Normal Metabolizer"),
    ],
    "SLCO1B1": [
        (0, 0.5, "Poor Function"),
        (1.0, 1.5, "Decreased Function"),
        (2.0, 2.0, "Normal Function"),
    ],
    "TPMT": [
        (0, 0, "Poor Metabolizer"),
        (0.5, 1.0, "Intermediate Metabolizer"),
        (1.5, 2.0, "Normal Metabolizer"),
    ],
    "NUDT15": [
        (0, 0, "Poor Metabolizer"),
        (0.5, 1.0, "Intermediate Metabolizer"),
        (1.5, 2.0, "Normal Metabolizer"),
    ],
    "UGT1A1": [
        (0, 0.5, "Poor Metabolizer"),
        (1.0, 1.5, "Intermediate Metabolizer"),
        (2.0, 2.0, "Normal Metabolizer"),
    ],
    "G6PD": [
        (0, 0, "Deficient"),
        (0.5, 0.5, "Variable (heterozygous female)"),
        (1.0, 2.0, "Normal"),
    ],
}


def infer_phenotype(gene, diplotype_str):
    """
    Given a gene name and a diplotype string (e.g., "*1/*4"),
    infer the CPIC metabolizer phenotype using activity scores.

    Returns (phenotype_string, total_AS, confidence) where confidence is:
      "FULL"    — both alleles have known activity scores
      "PARTIAL" — one allele has unknown/uncertain function
      "UNKNOWN" — gene not in mapping or both alleles unknown
    """
    gene_upper = gene.upper()

    # Get the allele→AS map for this gene
    as_map = ALLELE_ACTIVITY_SCORES.get(gene_upper)
    if not as_map:
        return ("Unknown", None, "UNKNOWN")

    # Normalize and extract alleles
    _, sort_key = normalize_diplotype(diplotype_str)
    if not sort_key:
        return ("Unknown", None, "UNKNOWN")

    alleles = sort_key.split("/")
    if len(alleles) < 2:
        # Hemizygous (G6PD in males) or single allele
        alleles = [alleles[0], alleles[0]]

    scores = []
    confidence = "FULL"

    for allele in alleles:
        # Try exact match first, then variants
        a = allele.strip()
        score = as_map.get(a)

        if score is None:
            # Try original case (before lowering)
            score = as_map.get(a.upper())

        if score is None:
            # Try with sub-allele letter: *3a
            score = as_map.get(a)

        if score is None:
            # Try stripping sub-allele entirely: *3a → *3
            stripped = re.sub(r"^(\*\d+)[a-zA-Z]+$", r"\1", a)
            score = as_map.get(stripped)

        if score is None:
            # Try case variants of stripped form
            stripped_upper = re.sub(r"^(\*\d+)[a-zA-Z]+$", r"\1", a.upper())
            score = as_map.get(stripped_upper)

        if score is None:
            confidence = "PARTIAL"
            score = 1.0  # Assume normal if unknown (conservative)

        scores.append(score)

    total_as = sum(scores)

    # Look up phenotype from thresholds
    thresholds = PHENOTYPE_THRESHOLDS.get(gene_upper)
    if not thresholds:
        return ("Unknown", total_as, confidence)

    phenotype = "Unknown"
    for min_as, max_as, pheno in thresholds:
        if min_as <= total_as <= max_as:
            phenotype = pheno
            break

    if phenotype == "Unknown":
        # AS fell outside defined ranges
        confidence = "PARTIAL"

    return (phenotype, total_as, confidence)


def phenotypes_match(gene, call_a, call_b):
    """
    Compare two diplotype calls at the PHENOTYPE level.
    Returns True if both calls map to the same metabolizer phenotype,
    even if the star alleles differ.

    Example:
      CYP2C19 *1/*2 → Intermediate Metabolizer
      CYP2C19 *1/*3 → Intermediate Metabolizer
      → phenotypes_match = True (even though diplotypes differ)
    """
    pheno_a, _, _ = infer_phenotype(gene, call_a)
    pheno_b, _, _ = infer_phenotype(gene, call_b)
    if pheno_a == "Unknown" or pheno_b == "Unknown":
        return None  # Can't determine
    return pheno_a == pheno_b


def build_enhanced_consensus(calls_dict, output_dir):
    """
    Build the consensus report with:
    - Proper diplotype normalization (allele order, sub-allele, whitespace)
    - Tafazoli-style conflict categories (ALL_AGREE, 3vs1, 2vs2, etc.)
    - UNWEIGHTED majority vote (no Tier 1 decisional bias)
    - Aldy/PyPGx agreement as INFORMATIONAL column (not decisional)
    - Gene-specific WES confidence tiers
    - Per-gene concordance summary

    Design principle:
      The consensus is determined by unweighted majority vote across all
      four tools. No tool's call is pre-privileged. The Aldy_PyPGx column
      is informational — benchmark studies show these two are typically
      most accurate, so their agreement/disagreement is useful context
      for manual review, but it does not override the consensus algorithm.

    calls_dict: {sample: {gene: {pipeline: call_string}}}
    """
    pipelines = ["Aldy", "PharmCAT", "Stargazer", "PyPGx"]
    consensus_csv = os.path.join(output_dir, "CONSENSUS_REPORT.csv")

    rows = []

    for sid in sorted(calls_dict):
        for gene in sorted(calls_dict[sid]):
            row_calls = {p: calls_dict[sid][gene].get(p, "") for p in pipelines}

            # Build list of (pipeline, raw_call) for non-empty calls
            non_empty = [(p, v) for p, v in row_calls.items() if v.strip()]

            # Conflict classification with normalized comparison (DIPLOTYPE level)
            pattern, n_conc, consensus = classify_conflict(non_empty)

            # Gene-specific confidence (informational)
            gene_upper = gene.upper()
            ev = GENE_EVIDENCE.get(gene_upper, {})
            wes_conf = ev.get("wes_confidence", "UNKNOWN")

            # ── Aldy + PyPGx agreement (INFORMATIONAL, not decisional) ──
            aldy_call = row_calls.get("Aldy", "").strip()
            pypgx_call = row_calls.get("PyPGx", "").strip()

            if aldy_call and pypgx_call:
                if diplotypes_match(aldy_call, pypgx_call):
                    t1_agreement = "AGREE"
                else:
                    t1_agreement = "DISAGREE"
            elif aldy_call and not pypgx_call:
                t1_agreement = "Aldy only"
            elif pypgx_call and not aldy_call:
                t1_agreement = "PyPGx only"
            else:
                t1_agreement = "Neither called"

            # ── PHENOTYPE INFERENCE per tool ──
            tool_phenotypes = {}
            for p in pipelines:
                raw = row_calls.get(p, "").strip()
                if raw:
                    pheno, as_val, conf = infer_phenotype(gene_upper, raw)
                    tool_phenotypes[p] = pheno
                else:
                    tool_phenotypes[p] = ""

            # ── PHENOTYPE CONCORDANCE ──
            non_empty_phenos = [(p, ph) for p, ph in tool_phenotypes.items()
                                if ph and ph != "Unknown"]
            pheno_values = [ph for _, ph in non_empty_phenos]

            if len(pheno_values) == 0:
                pheno_pattern = "NO_DATA"
                pheno_consensus = ""
            elif len(pheno_values) == 1:
                pheno_pattern = "SINGLE_CALLER"
                pheno_consensus = pheno_values[0]
            else:
                pheno_counts = Counter(pheno_values)
                most_common_pheno, most_common_count = pheno_counts.most_common(1)[0]
                n_pheno = len(pheno_values)
                n_unique_pheno = len(pheno_counts)

                if n_unique_pheno == 1:
                    pheno_pattern = f"ALL_AGREE_{n_pheno}of{n_pheno}"
                    pheno_consensus = most_common_pheno
                elif most_common_count >= 3:
                    pheno_pattern = f"{most_common_count}vs{n_pheno - most_common_count}"
                    pheno_consensus = most_common_pheno
                elif most_common_count == 2 and n_unique_pheno == 2:
                    remaining = sorted(pheno_counts.values(), reverse=True)
                    if remaining[1] == 2:
                        pheno_pattern = "2vs2"
                        pheno_consensus = "REVIEW"
                    else:
                        pheno_pattern = "2vs1"
                        pheno_consensus = most_common_pheno
                else:
                    pheno_pattern = "ALL_DIFFERENT"
                    pheno_consensus = "REVIEW"

            # ── Determine if diplotype discordance matters clinically ──
            if pattern.startswith("ALL_AGREE"):
                clinical_impact = "Concordant"
            elif pheno_pattern.startswith("ALL_AGREE") and not pattern.startswith("ALL_AGREE"):
                clinical_impact = "Diplotype discordant but phenotype concordant"
            elif pheno_pattern in ("ALL_DIFFERENT", "2vs2") or pheno_consensus == "REVIEW":
                clinical_impact = "Clinically discordant — review"
            elif "AGREE" in pheno_pattern:
                clinical_impact = "Phenotype concordant (majority)"
            elif pheno_pattern == "SINGLE_CALLER":
                clinical_impact = "Insufficient data"
            elif pheno_pattern == "NO_DATA":
                clinical_impact = "No phenotype data"
            else:
                clinical_impact = "Review"

            row = {
                "Sample": sid,
                "Gene": gene_upper,
                "Aldy": aldy_call,
                "PharmCAT": row_calls.get("PharmCAT", ""),
                "Stargazer": row_calls.get("Stargazer", ""),
                "PyPGx": pypgx_call,
                "N_Called": len(non_empty),
                "Diplotype_Pattern": pattern,
                "Diplotype_N_Concordant": n_conc,
                "Diplotype_Consensus": consensus,
                "Pheno_Aldy": tool_phenotypes.get("Aldy", ""),
                "Pheno_PharmCAT": tool_phenotypes.get("PharmCAT", ""),
                "Pheno_Stargazer": tool_phenotypes.get("Stargazer", ""),
                "Pheno_PyPGx": tool_phenotypes.get("PyPGx", ""),
                "Phenotype_Pattern": pheno_pattern,
                "Phenotype_Consensus": pheno_consensus,
                "Clinical_Impact": clinical_impact,
                "Aldy_PyPGx_Agreement": t1_agreement,
                "WES_Confidence": wes_conf,
            }
            rows.append(row)

    # Write main report
    fieldnames = [
        "Sample", "Gene",
        "Aldy", "PharmCAT", "Stargazer", "PyPGx",
        "N_Called", "Diplotype_Pattern", "Diplotype_N_Concordant", "Diplotype_Consensus",
        "Pheno_Aldy", "Pheno_PharmCAT", "Pheno_Stargazer", "Pheno_PyPGx",
        "Phenotype_Pattern", "Phenotype_Consensus", "Clinical_Impact",
        "Aldy_PyPGx_Agreement", "WES_Confidence",
    ]

    with open(consensus_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    logging.info(f"  ✅ Enhanced consensus report: {consensus_csv}")

    # ── Per-gene concordance summary (Tafazoli Figure 5 equivalent) ──
    summary_csv = os.path.join(output_dir, "CONCORDANCE_SUMMARY.csv")
    gene_stats = defaultdict(lambda: defaultdict(int))

    for row in rows:
        gene = row["Gene"]
        dip_pattern = row["Diplotype_Pattern"]
        pheno_pattern = row["Phenotype_Pattern"]
        gene_stats[gene]["total"] += 1

        # Diplotype level
        if dip_pattern.startswith("ALL_AGREE"):
            gene_stats[gene]["dip_all_agree"] += 1
        elif dip_pattern.startswith(("3vs", "4vs")):
            gene_stats[gene]["dip_majority"] += 1
        elif dip_pattern == "2vs2":
            gene_stats[gene]["dip_split"] += 1
        elif dip_pattern in ("2vs1", "2vs1vs1"):
            gene_stats[gene]["dip_partial"] += 1
        elif dip_pattern == "ALL_DIFFERENT":
            gene_stats[gene]["dip_all_diff"] += 1
        elif dip_pattern == "SINGLE_CALLER":
            gene_stats[gene]["dip_single"] += 1
        elif dip_pattern == "NO_DATA":
            gene_stats[gene]["dip_nodata"] += 1

        # Phenotype level
        if pheno_pattern.startswith("ALL_AGREE"):
            gene_stats[gene]["pheno_agree"] += 1
        elif "AGREE" not in pheno_pattern and pheno_pattern not in ("SINGLE_CALLER", "NO_DATA"):
            gene_stats[gene]["pheno_discord"] += 1

    with open(summary_csv, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "Gene", "WES_Confidence", "Lin_Concordance_%",
            "Total_Samples",
            "Dip_All_Agree", "Dip_Majority", "Dip_Split_2v2",
            "Dip_Partial", "Dip_All_Different", "Single_Caller", "No_Data",
            "Diplotype_Concordance_%",
            "Phenotype_Concordance_%",
            "Phenotype_Uplift_%",
        ])

        for gene in sorted(gene_stats.keys()):
            gs = gene_stats[gene]
            ev = GENE_EVIDENCE.get(gene, {})
            total = gs["total"]

            dip_agree = gs["dip_all_agree"] + gs["dip_majority"]
            dip_rate = round(100 * dip_agree / total, 1) if total > 0 else 0

            pheno_agree = gs["pheno_agree"]
            pheno_rate = round(100 * pheno_agree / total, 1) if total > 0 else 0

            # Phenotype uplift: how much higher is phenotype concordance
            # vs diplotype concordance? This quantifies cases where tools
            # call different star alleles but agree on clinical phenotype.
            uplift = round(pheno_rate - dip_rate, 1)

            writer.writerow([
                gene,
                ev.get("wes_confidence", "UNKNOWN"),
                ev.get("lin_concordance", "N/A"),
                total,
                gs["dip_all_agree"],
                gs["dip_majority"],
                gs["dip_split"],
                gs["dip_partial"],
                gs["dip_all_diff"],
                gs["dip_single"],
                gs["dip_nodata"],
                dip_rate,
                pheno_rate,
                uplift,
            ])

    logging.info(f"  ✅ Per-gene concordance summary: {summary_csv}")

    return consensus_csv, summary_csv


# ╔══════════════════════════════════════════════════════════════╗
# ║     BED-VERIFIED PGx VARIANT POSITIONS (Roche KAPA)          ║
# ║     Empirically verified from the actual BED file             ║
# ╚══════════════════════════════════════════════════════════════╝
#
# These positions were extracted directly from the uploaded
# KAPA_HyperExome_hg38_primary_targets.bed file (242,137 regions).
# The kit includes targeted single-nucleotide probes for key PGx
# variants that fall OUTSIDE exonic regions — a significant finding
# that revises prior assumptions about WES callability.

KAPA_PGX_PROBES = {
    # Gene: {rsID: (chrom, start, end, allele_implication, note)}
    "CYP2C19": {
        "rs12248560": ("chr10", 94761899, 94761900, "*17 promoter",
                       "1bp probe targeting *17 increased-function promoter variant. "
                       "Roche specifically added this — previously assumed uncallable from WES."),
    },
    "CYP2D6": {
        "rs3892097": ("chr22", 42128783, 42128945, "*4 intronic splice",
                      "163bp region covering the intron 3/exon 4 boundary. "
                      "*4 (splice defect) IS captured despite being intronic."),
        "rs267608275": ("chr22", 42130047, 42130048, "ClinVar variant",
                        "1bp probe for a ClinVar-reported pathogenic variant."),
    },
    "CYP3A5": {
        "rs776746": ("chr7", 99672915, 99672916, "*3 intronic splice",
                     "1bp probe for the critical *3 allele (intron 3). "
                     "Confirmed captured — explains Lin et al. 100% concordance."),
        "rs4646450": ("chr7", 99668694, 99668695, "Intronic variant",
                      "1bp probe."),
    },
    "CYP3A4": {
        "rs2740574": ("chr7", 99784472, 99784473, "*1B promoter",
                      "1bp probe for the *1B 5'-flanking variant. "
                      "Previously assumed uncallable from WES."),
    },
    "VKORC1": {
        "rs9923231": ("chr16", 31096367, 31096368, "-1639G>A promoter",
                      "1bp probe for THE critical warfarin-dosing variant. "
                      "Lin et al. 30% concordance may be tool-side, not capture-side."),
        "rs9934438": ("chr16", 31093556, 31093557, "Intron 1 (1173C>T)", "1bp probe."),
        "rs2359612": ("chr16", 31092474, 31092475, "Intron 1", "1bp probe."),
        "rs7294": ("chr16", 31090999, 31091000, "3'UTR", "1bp probe."),
        "rs8050894": ("chr16", 31093187, 31093188, "Intron 1", "1bp probe."),
        "rs17708472": ("chr16", 31094031, 31094032, "Intron 2", "1bp probe."),
        "rs2884737": ("chr16", 31094232, 31094233, "Intron 2", "1bp probe."),
        "rs7196161": ("chr16", 31099659, 31099660, "Upstream", "1bp probe."),
    },
    "DPYD": {
        "rs3918290": ("chr1", 97450057, 97450223, "*2A intronic splice",
                      "167bp region covering the splice site. Confirmed captured."),
    },
    "CYP2B6": {
        "rs4803419": ("chr19", 41006886, 41006887, "Intronic", "1bp probe."),
        "rs2279345": ("chr19", 41009796, 41009797, "Intronic", "1bp probe."),
    },
    "SLCO1B1": {
        "rs4149015": ("chr12", 21130387, 21130388, "Intronic variant", "1bp probe."),
        "rs11045879": ("chr12", 21229684, 21229685, "Intronic variant", "1bp probe."),
    },
    "TPMT": {
        "rs1800584": ("chr6", 18130667, 18130781, "*3 region", "115bp probe region."),
    },
}


def verify_bed_overlap(bed_file, output_dir):
    """
    Check which key PGx variant positions fall within the WES capture
    regions defined in the BED file. This gives EMPIRICAL callability
    rather than literature-based assumptions.

    Writes BED_OVERLAP_REPORT.csv to output_dir.
    """
    logging.info("=" * 65)
    logging.info("BED Overlap Verification — Empirical Callability Check")
    logging.info("=" * 65)

    if not os.path.exists(bed_file):
        logging.warning(f"  ⚠️  BED file not found: {bed_file}")
        return None

    report_path = os.path.join(output_dir, "BED_OVERLAP_REPORT.csv")
    os.makedirs(output_dir, exist_ok=True)

    results = []

    for gene, variants in sorted(KAPA_PGX_PROBES.items()):
        for rsid, (chrom, start, end, allele, note) in sorted(variants.items()):
            # Check if this position falls within any BED region
            found = False
            with open(bed_file) as f:
                for line in f:
                    cols = line.strip().split("\t")
                    if len(cols) < 3:
                        continue
                    b_chrom, b_start, b_end = cols[0], int(cols[1]), int(cols[2])
                    if b_chrom == chrom and b_start <= start and b_end >= end:
                        found = True
                        break

            results.append({
                "Gene": gene,
                "rsID": rsid,
                "Chrom": chrom,
                "Position": f"{start}-{end}",
                "Allele_Implication": allele,
                "In_Capture": "YES" if found else "NO",
                "Probe_Size_bp": end - start,
                "Note": note,
            })

            icon = "✅" if found else "❌"
            logging.info(f"  {icon} {gene:10s} {rsid:15s} ({allele}) — {'CAPTURED' if found else 'NOT IN BED'}")

    with open(report_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0].keys()))
        writer.writeheader()
        writer.writerows(results)

    logging.info(f"  ✅ BED overlap report: {report_path}")
    return report_path


# ╔══════════════════════════════════════════════════════════════╗
# ║     PER-SAMPLE PHARMACOGENE COVERAGE QC                      ║
# ╚══════════════════════════════════════════════════════════════╝

# Genomic coordinates of core pharmacogenes (hg38)
PGX_GENE_COORDS = {
    "CYP2C19": ("chr10", 94762681, 94855547),
    "CYP2C9":  ("chr10", 94938657, 94990091),
    "CYP3A5":  ("chr7",  99648194, 99680437),
    "CYP3A4":  ("chr7",  99756960, 99784200),
    "CYP2D6":  ("chr22", 42126499, 42130881),
    "CYP2B6":  ("chr19", 41006915, 41032127),
    "VKORC1":  ("chr16", 31090875, 31096368),
    "DPYD":    ("chr1",  97077743, 97921049),
    "SLCO1B1": ("chr12", 21130035, 21239839),
    "TPMT":    ("chr6",  18128547, 18155374),
    "NUDT15":  ("chr13", 48037685, 48052486),
    "UGT1A1":  ("chr2",  233757687, 233773299),
    "G6PD":    ("chrX",  154531391, 154547572),
    "CYP4F2":  ("chr19", 15879180, 15905729),
    "NAT2":    ("chr8",  18170508, 18182262),
    "CFTR":    ("chr7",  117119539, 117308718),
    "ABCG2":   ("chr4",  88090269, 88231626),
}


def compute_pgx_coverage(bam_path, sample_id, output_dir, min_depth=20):
    """
    Compute per-gene mean coverage depth for all pharmacogene regions
    using samtools depth. Flags genes with inadequate coverage.

    Returns dict: {gene: {mean_depth, pct_above_min, flag}}
    """
    import subprocess

    qc_dir = os.path.join(output_dir, "coverage_qc")
    os.makedirs(qc_dir, exist_ok=True)

    results = {}

    for gene, (chrom, start, end) in sorted(PGX_GENE_COORDS.items()):
        region = f"{chrom}:{start}-{end}"
        cmd = f"samtools depth -r {region} {bam_path}"

        try:
            proc = subprocess.run(
                cmd, shell=True, capture_output=True, text=True, timeout=60
            )
            lines = proc.stdout.strip().split("\n")
            depths = [int(l.split("\t")[2]) for l in lines if l.strip() and len(l.split("\t")) >= 3]

            if depths:
                mean_depth = sum(depths) / len(depths)
                above_min = sum(1 for d in depths if d >= min_depth) / len(depths) * 100
            else:
                mean_depth = 0
                above_min = 0

            flag = "PASS" if mean_depth >= min_depth and above_min >= 80 else "LOW_COVERAGE"

            results[gene] = {
                "mean_depth": round(mean_depth, 1),
                "pct_above_min": round(above_min, 1),
                "positions_covered": len(depths),
                "gene_length": end - start,
                "flag": flag,
            }
        except Exception as e:
            results[gene] = {
                "mean_depth": 0, "pct_above_min": 0,
                "positions_covered": 0, "gene_length": end - start,
                "flag": f"ERROR: {e}",
            }

    # Write per-sample coverage report
    cov_csv = os.path.join(qc_dir, f"{sample_id}_pgx_coverage.csv")
    with open(cov_csv, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "Gene", "Mean_Depth", f"Pct_Above_{min_depth}x",
            "Positions_Covered", "Gene_Length_bp", "Flag",
        ])
        for gene in sorted(results):
            r = results[gene]
            writer.writerow([
                gene, r["mean_depth"], r["pct_above_min"],
                r["positions_covered"], r["gene_length"], r["flag"],
            ])

    logging.info(f"  ✅ Coverage QC for {sample_id}: {cov_csv}")
    return results


def aggregate_coverage_qc(all_coverage, output_dir):
    """
    Combine per-sample coverage results into a single summary matrix.
    Rows = genes, Columns = samples, Values = mean depth.
    """
    if not all_coverage:
        return None

    qc_dir = os.path.join(output_dir, "coverage_qc")
    os.makedirs(qc_dir, exist_ok=True)

    samples = sorted(all_coverage.keys())
    genes = sorted(PGX_GENE_COORDS.keys())

    matrix_csv = os.path.join(qc_dir, "COVERAGE_MATRIX.csv")
    with open(matrix_csv, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["Gene"] + samples + ["Mean_Across_Samples", "Min_Sample", "Flag"])

        for gene in genes:
            row = [gene]
            depths = []
            for sid in samples:
                d = all_coverage.get(sid, {}).get(gene, {}).get("mean_depth", 0)
                row.append(d)
                depths.append(d)

            mean_all = round(sum(depths) / len(depths), 1) if depths else 0
            min_d = min(depths) if depths else 0
            flag = "PASS" if min_d >= 20 else "LOW_IN_SOME_SAMPLES"
            row.extend([mean_all, min_d, flag])
            writer.writerow(row)

    logging.info(f"  ✅ Coverage matrix: {matrix_csv}")
    return matrix_csv


# ╔══════════════════════════════════════════════════════════════╗
# ║            TOOL VERSION RECORDING                            ║
# ╚══════════════════════════════════════════════════════════════╝

def record_tool_versions(output_dir):
    """
    Capture versions of all tools used in the pipeline for reproducibility.
    """
    import subprocess

    version_cmds = {
        "bwa": "bwa 2>&1 | head -3 | grep Version",
        "samtools": "samtools --version | head -1",
        "bcftools": "bcftools --version | head -1",
        "tabix": "tabix --version 2>&1 | head -1",
        "java": "java -version 2>&1 | head -1",
        "python": "python3 --version",
        "aldy": "aldy --version 2>&1 || echo 'not installed'",
        "pypgx": "python3 -c 'import pypgx; print(f\"PyPGx {pypgx.__version__}\")' 2>&1 || echo 'not installed'",
        "stargazer": "echo 'Local install — check STARGAZER_MAIN path'",
        "beagle": "echo 'JAR file — check CONFIG beagle_jar path'",
        "pharmcat": "echo 'JAR file — check CONFIG pharmcat_jar path'",
    }

    versions = {}
    for tool, cmd in version_cmds.items():
        try:
            result = subprocess.run(
                cmd, shell=True, executable="/bin/bash",
                capture_output=True, text=True, timeout=10,
            )
            ver = result.stdout.strip() or result.stderr.strip() or "unknown"
            versions[tool] = ver.split("\n")[0]
        except Exception:
            versions[tool] = "error detecting version"

    # Write version report
    ver_file = os.path.join(output_dir, "TOOL_VERSIONS.txt")
    os.makedirs(output_dir, exist_ok=True)
    with open(ver_file, "w") as f:
        f.write(f"Tool versions recorded at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write("=" * 60 + "\n")
        for tool, ver in sorted(versions.items()):
            f.write(f"  {tool:15s}: {ver}\n")
            logging.info(f"  {tool:15s}: {ver}")

    logging.info(f"  ✅ Tool versions: {ver_file}")
    return versions


# ╔══════════════════════════════════════════════════════════════╗
# ║        REFERENCE-CALL vs NO-CALL DISAMBIGUATION              ║
# ╚══════════════════════════════════════════════════════════════╝

def flag_reference_defaults(calls_dict, coverage_data=None):
    """
    Identify cases where a tool returned *1/*1 (reference/wildtype)
    that might be a default rather than a confirmed genotype.

    A *1/*1 call is flagged as POSSIBLE_DEFAULT when:
      1. Only one tool calls *1/*1 and others call nothing
      2. Coverage at the gene is below 20x (if coverage data available)
      3. All tools call *1/*1 but coverage is extremely low

    Modifies calls_dict in-place by adding a '_ref_flag' sub-dict.
    Returns a list of flagged entries.
    """
    flagged = []
    ref_patterns = {"*1/*1", "*wt/*wt", "*b/*b"}

    for sid in calls_dict:
        for gene in calls_dict[sid]:
            tools = calls_dict[sid][gene]
            non_empty = {p: v for p, v in tools.items() if v.strip()}

            ref_callers = []
            non_ref_callers = []

            for p, v in non_empty.items():
                _, sort_key = normalize_diplotype(v)
                if sort_key in ref_patterns:
                    ref_callers.append(p)
                else:
                    non_ref_callers.append(p)

            # Case 1: Only some tools call *1/*1, others call nothing
            no_call_count = 4 - len(non_empty)
            if ref_callers and not non_ref_callers and no_call_count >= 2:
                flag = "POSSIBLE_DEFAULT — only {}/{} tools called, all *1/*1".format(
                    len(ref_callers), 4
                )
                flagged.append((sid, gene, flag))

            # Case 2: Coverage too low for reliable calling
            if coverage_data and sid in coverage_data:
                gene_cov = coverage_data[sid].get(gene.upper(), {})
                depth = gene_cov.get("mean_depth", 999)
                if depth < 10 and ref_callers:
                    flag = f"LOW_COVERAGE_REF — mean depth {depth}x, *1/*1 may be default"
                    flagged.append((sid, gene, flag))

    return flagged


# ╔══════════════════════════════════════════════════════════════╗
# ║     PGx VARIANT ANNOTATION                                   ║
# ║                                                               ║
# ║  ACMG criteria are NOT appropriate for PGx variants:          ║
# ║  - BS1 (too common) penalises common functional PGx alleles   ║
# ║  - PM2 (absent from controls) is irrelevant — PGx variants    ║
# ║    are normal population polymorphisms                         ║
# ║  - PGx variants aren't "pathogenic" — they affect drug        ║
# ║    metabolism, not disease causation                           ║
# ║                                                               ║
# ║  Instead, we use PGx-specific criteria:                       ║
# ║  1. Is it in a pharmacogene?                                  ║
# ║  2. What is the variant consequence? (missense/LOF/splice)    ║
# ║  3. Does SIFT/PolyPhen/CADD predict functional impact?        ║
# ║  4. Is it a KNOWN star-allele defining variant?               ║
# ║  5. If novel, what's the predicted effect on enzyme function?  ║
# ║  6. Population frequency is CONTEXT, not a filter             ║
# ╚══════════════════════════════════════════════════════════════╝

# Load PharmCAT allele-defining positions for novelty checking
# This is populated from pharmcat_positions.vcf if available
_PHARMCAT_POSITIONS = None  # {(chrom, pos): rsid}


def load_pharmcat_positions(vcf_path):
    """
    Load PharmCAT's allele-defining positions from pharmcat_positions.vcf.
    These are the ~1,226 positions that define known star alleles.
    Any PGx-region variant NOT in this set is a candidate novel variant.
    """
    global _PHARMCAT_POSITIONS
    _PHARMCAT_POSITIONS = {}

    if not vcf_path or not os.path.exists(vcf_path):
        logging.warning("  ⚠️  PharmCAT positions file not available — novelty checking disabled")
        return

    try:
        # Handle both plain and bgzipped VCF
        import gzip
        opener = gzip.open if vcf_path.endswith((".gz", ".bgz")) else open
        with opener(vcf_path, "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                cols = line.strip().split("\t")
                if len(cols) >= 3:
                    chrom = cols[0]
                    pos = int(cols[1])
                    rsid = cols[2]
                    _PHARMCAT_POSITIONS[(chrom, pos)] = rsid

        logging.info(f"  ✅ Loaded {len(_PHARMCAT_POSITIONS)} PharmCAT allele-defining positions")
    except Exception as e:
        logging.warning(f"  ⚠️  Failed to load PharmCAT positions: {e}")
        _PHARMCAT_POSITIONS = {}


def is_known_star_allele_position(chrom, pos):
    """Check if a position is a known star-allele defining variant."""
    if _PHARMCAT_POSITIONS is None:
        return None  # Can't determine
    return (chrom, pos) in _PHARMCAT_POSITIONS


def parse_varseq_export(tsv_path, output_dir, sample_id=None):
    """
    Parse a VarSeq TSV export and extract PGx-relevant variants with
    PGx-appropriate filtering (NOT ACMG classification).

    VarSeq exports typically contain columns like:
      Chr, Position, Ref, Alt, Gene, Transcript, Consequence,
      SIFT Score, SIFT Prediction, PolyPhen Score, PolyPhen Prediction,
      CADD Phred, gnomAD AF, ClinVar Significance,
      Classification (ACMG), ACMG Classification Criteria

    We USE: Consequence, SIFT, PolyPhen, CADD, gnomAD AF, Gene
    We IGNORE: ACMG Classification (too stringent for PGx)

    The function auto-detects column names from the header.
    """
    pgx_dir = os.path.join(output_dir, "pgx_variants")
    os.makedirs(pgx_dir, exist_ok=True)

    # Pharmacogene names to filter for (case-insensitive)
    pgx_genes = {g.upper() for g in PGX_GENE_COORDS.keys()}

    # Column name mappings — VarSeq uses various naming conventions
    COLUMN_ALIASES = {
        "chrom": ["chr", "chrom", "#chrom", "chromosome"],
        "pos": ["position", "pos", "start", "begin"],
        "ref": ["ref", "reference", "ref_allele"],
        "alt": ["alt", "alternate", "alt_allele", "allele"],
        "gene": ["gene", "gene_symbol", "gene symbol", "gene name"],
        "consequence": ["consequence", "effect", "variant effect",
                        "variant type", "coding consequence",
                        "sequence ontology"],
        "sift_pred": ["sift prediction", "sift_prediction", "sift pred",
                      "sift_pred", "sift"],
        "sift_score": ["sift score", "sift_score"],
        "polyphen_pred": ["polyphen prediction", "polyphen_prediction",
                          "polyphen pred", "polyphen-2 prediction",
                          "polyphen", "polyphen2"],
        "polyphen_score": ["polyphen score", "polyphen_score",
                           "polyphen-2 score"],
        "cadd": ["cadd phred", "cadd_phred", "cadd score", "cadd"],
        "gnomad_af": ["gnomad af", "gnomad_af", "gnomad allele frequency",
                      "gnomade af", "allele frequency", "af",
                      "max allele frequency"],
        "rsid": ["rsid", "rs id", "dbsnp", "id", "variant id"],
        "acmg": ["classification", "acmg classification",
                 "auto classification"],
        "acmg_criteria": ["acmg classification criteria",
                          "acmg criteria", "criteria"],
        "transcript": ["transcript", "refseq transcript",
                        "ensembl transcript"],
        "protein_change": ["protein change", "amino acid change",
                           "hgvs protein", "hgvsp"],
    }

    def find_column(header_lower, field):
        """Find the column index for a given field using aliases."""
        for alias in COLUMN_ALIASES.get(field, []):
            if alias in header_lower:
                return header_lower.index(alias)
        return None

    def get_val(row, idx):
        """Safely get a value from a row by index."""
        if idx is not None and idx < len(row):
            v = row[idx].strip()
            return v if v and v not in (".", "NA", "N/A", "-", "") else ""
        return ""

    # PGx-relevant consequence types (loss-of-function or function-altering)
    LOF_CONSEQUENCES = {
        "frameshift", "frameshift_variant", "stop_gained", "nonsense",
        "splice_donor", "splice_acceptor", "splice_donor_variant",
        "splice_acceptor_variant", "start_lost", "stop_lost",
        "transcript_ablation",
    }
    FUNCTIONAL_CONSEQUENCES = LOF_CONSEQUENCES | {
        "missense", "missense_variant", "inframe_insertion",
        "inframe_deletion", "inframe_indel", "protein_altering_variant",
        "coding_sequence_variant",
    }

    results = []

    try:
        with open(tsv_path, "r") as f:
            # Detect delimiter
            first_line = f.readline()
            delimiter = "\t" if "\t" in first_line else ","
            header = [h.strip().strip('"').lower() for h in first_line.split(delimiter)]

            # Map columns
            col = {field: find_column(header, field) for field in COLUMN_ALIASES}

            if col["gene"] is None:
                logging.warning(f"  ⚠️  Cannot find 'Gene' column in {tsv_path}")
                return None

            for line in f:
                row = [c.strip().strip('"') for c in line.split(delimiter)]

                gene = get_val(row, col["gene"]).upper()

                # Filter to pharmacogenes
                if not any(pg in gene for pg in pgx_genes):
                    continue

                chrom = get_val(row, col["chrom"])
                pos_str = get_val(row, col["pos"])
                pos = int(pos_str) if pos_str.isdigit() else 0
                ref = get_val(row, col["ref"])
                alt = get_val(row, col["alt"])
                consequence = get_val(row, col["consequence"]).lower()
                sift = get_val(row, col["sift_pred"]).lower()
                polyphen = get_val(row, col["polyphen_pred"]).lower()
                cadd = get_val(row, col["cadd"])
                gnomad = get_val(row, col["gnomad_af"])
                rsid = get_val(row, col["rsid"])
                acmg = get_val(row, col["acmg"])
                protein = get_val(row, col["protein_change"])

                # ── PGx-specific classification ──

                # 1. Is it a known star-allele defining position?
                known = is_known_star_allele_position(chrom, pos)
                if known is True:
                    novelty = "Known star-allele position"
                elif known is False:
                    novelty = "NOVEL — not in any star-allele definition"
                else:
                    novelty = "Unknown (PharmCAT positions not loaded)"

                # 2. Consequence-based category
                consequence_tokens = set(consequence.replace(",", " ").split())
                if consequence_tokens & LOF_CONSEQUENCES:
                    consequence_category = "Loss-of-Function"
                elif consequence_tokens & FUNCTIONAL_CONSEQUENCES:
                    consequence_category = "Function-Altering"
                elif "synonymous" in consequence:
                    consequence_category = "Synonymous"
                elif "intron" in consequence or "intronic" in consequence:
                    consequence_category = "Intronic"
                elif "utr" in consequence:
                    consequence_category = "UTR"
                elif "upstream" in consequence or "downstream" in consequence:
                    consequence_category = "Regulatory"
                else:
                    consequence_category = "Other"

                # 3. Functional prediction summary
                func_predictions = []
                if "damaging" in sift or "deleterious" in sift:
                    func_predictions.append("SIFT=Damaging")
                if "damaging" in polyphen or "probably" in polyphen:
                    func_predictions.append("PolyPhen=Damaging")
                elif "possibly" in polyphen:
                    func_predictions.append("PolyPhen=Possibly_Damaging")

                try:
                    cadd_val = float(cadd) if cadd else None
                except ValueError:
                    cadd_val = None
                if cadd_val and cadd_val >= 20:
                    func_predictions.append(f"CADD={cadd_val:.1f}")

                func_summary = "; ".join(func_predictions) if func_predictions else "No damaging predictions"

                # 4. PGx impact assessment (replaces ACMG classification)
                if consequence_category == "Loss-of-Function":
                    pgx_impact = "HIGH — predicted LOF, likely reduces/abolishes enzyme activity"
                elif consequence_category == "Function-Altering" and len(func_predictions) >= 2:
                    pgx_impact = "HIGH — missense with multiple damaging predictions"
                elif consequence_category == "Function-Altering" and len(func_predictions) == 1:
                    pgx_impact = "MODERATE — missense with one damaging prediction"
                elif consequence_category == "Function-Altering":
                    pgx_impact = "LOW — missense, no damaging predictions (likely tolerated)"
                elif consequence_category == "Synonymous":
                    pgx_impact = "MINIMAL — synonymous, unlikely to affect function"
                elif consequence_category == "Intronic" and cadd_val and cadd_val >= 15:
                    pgx_impact = "MODERATE — intronic but high conservation (possible splice effect)"
                else:
                    pgx_impact = "MINIMAL — non-coding or low-impact"

                # 5. Flag for consensus report integration
                flag = ""
                if novelty.startswith("NOVEL") and pgx_impact.startswith("HIGH"):
                    flag = "ATTENTION — novel LOF/damaging variant, star-allele callers may underestimate loss of function"
                elif novelty.startswith("NOVEL") and pgx_impact.startswith("MODERATE"):
                    flag = "REVIEW — novel variant with predicted functional impact"

                # 6. Population frequency as CONTEXT (not filter)
                try:
                    af_val = float(gnomad) if gnomad else None
                except ValueError:
                    af_val = None

                if af_val is not None:
                    if af_val >= 0.05:
                        freq_context = f"Common ({af_val:.3f}) — likely a known polymorphism"
                    elif af_val >= 0.01:
                        freq_context = f"Low frequency ({af_val:.4f})"
                    elif af_val > 0:
                        freq_context = f"Rare ({af_val:.6f})"
                    else:
                        freq_context = "Not observed in gnomAD"
                else:
                    freq_context = "Frequency not available"

                results.append({
                    "Sample": sample_id or "Unknown",
                    "Gene": gene,
                    "Chrom": chrom,
                    "Position": pos,
                    "rsID": rsid,
                    "Ref": ref,
                    "Alt": alt,
                    "Protein_Change": protein,
                    "Consequence": consequence,
                    "Consequence_Category": consequence_category,
                    "Functional_Predictions": func_summary,
                    "CADD": cadd or "",
                    "gnomAD_AF": gnomad or "",
                    "Frequency_Context": freq_context,
                    "Star_Allele_Status": novelty,
                    "PGx_Impact": pgx_impact,
                    "ACMG_Classification": acmg,  # kept for reference, NOT used for filtering
                    "PGx_Flag": flag,
                })

    except Exception as e:
        logging.error(f"  ❌ Failed to parse VarSeq export {tsv_path}: {e}")
        return None

    if not results:
        logging.info(f"  No PGx-region variants found in {tsv_path}")
        return None

    # Write output
    out_csv = os.path.join(pgx_dir, f"{sample_id or 'sample'}_pgx_annotation.csv")
    with open(out_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0].keys()))
        writer.writeheader()
        writer.writerows(results)

    # Summarize
    novel_high = [r for r in results if r["PGx_Flag"].startswith("ATTENTION")]
    novel_mod = [r for r in results if r["PGx_Flag"].startswith("REVIEW")]
    known = [r for r in results if r["Star_Allele_Status"].startswith("Known")]
    func_altering = [r for r in results
                     if r["Consequence_Category"] in ("Loss-of-Function", "Function-Altering")]

    logging.info(
        f"  ✅ {len(results)} PGx variants for {sample_id}: "
        f"{len(known)} known, {len(func_altering)} functional, "
        f"{len(novel_high)} novel-HIGH, {len(novel_mod)} novel-MODERATE"
    )

    if novel_high:
        for r in novel_high:
            logging.warning(
                f"    ⚠️  {r['Gene']} {r['Chrom']}:{r['Position']} {r['Ref']}>{r['Alt']} — "
                f"{r['PGx_Impact']}"
            )

    return out_csv


def annotate_rare_variants(vcf_path, output_dir, sample_id):
    """
    Fallback: extract PGx-region variants from VCF when VarSeq export
    is not available. This is the basic extraction — no functional
    predictions, just identifies which variants exist in PGx regions.
    """
    import subprocess

    rare_dir = os.path.join(output_dir, "pgx_variants")
    os.makedirs(rare_dir, exist_ok=True)

    regions = ",".join(
        f"{chrom}:{start}-{end}"
        for gene, (chrom, start, end) in sorted(PGX_GENE_COORDS.items())
    )

    pgx_vcf = os.path.join(rare_dir, f"{sample_id}_pgx_variants.vcf")
    cmd = f"bcftools view -r {regions} {vcf_path} > {pgx_vcf}"

    try:
        subprocess.run(cmd, shell=True, executable="/bin/bash",
                       capture_output=True, text=True, check=True)
    except Exception as e:
        logging.warning(f"  ⚠️  Failed to extract PGx variants for {sample_id}: {e}")
        return None

    variants = []
    try:
        with open(pgx_vcf) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                cols = line.strip().split("\t")
                if len(cols) < 8:
                    continue
                chrom, pos, vid, ref, alt = cols[0], int(cols[1]), cols[2], cols[3], cols[4]

                gene_hit = "Unknown"
                for gene, (g_chr, g_start, g_end) in PGX_GENE_COORDS.items():
                    if chrom == g_chr and g_start <= pos <= g_end:
                        gene_hit = gene
                        break

                known = is_known_star_allele_position(chrom, pos)
                novelty = "Known" if known else ("Novel" if known is False else "Unknown")

                variants.append({
                    "Sample": sample_id,
                    "Gene": gene_hit,
                    "Chrom": chrom,
                    "Position": pos,
                    "rsID": vid,
                    "Ref": ref,
                    "Alt": alt,
                    "Star_Allele_Status": novelty,
                })
    except Exception:
        pass

    if variants:
        csv_path = os.path.join(rare_dir, f"{sample_id}_pgx_variants.csv")
        with open(csv_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(variants[0].keys()))
            writer.writeheader()
            writer.writerows(variants)

        novel = [v for v in variants if v["Star_Allele_Status"] == "Novel"]
        logging.info(
            f"  ✅ {len(variants)} PGx-region variants for {sample_id} "
            f"({len(novel)} novel, not in star-allele definitions)"
        )
        return csv_path

    return None


# ╔══════════════════════════════════════════════════════════════╗
# ║                    STANDALONE MODE                           ║
# ╚══════════════════════════════════════════════════════════════╝

if __name__ == "__main__":
    import argparse
    logging.basicConfig(level=logging.INFO, format="%(message)s")

    parser = argparse.ArgumentParser(
        description="Generate WES Callability Report for Roche KAPA HyperExome"
    )
    parser.add_argument(
        "--output-dir", default=".",
        help="Directory to write the callability report",
    )
    args = parser.parse_args()

    print("╔══════════════════════════════════════════════════════════╗")
    print("║  WES Callability Report — Roche KAPA HyperExome          ║")
    print("╚══════════════════════════════════════════════════════════╝")
    print()

    report = generate_callability_report(args.output_dir)
    print(f"\nReport written to: {report}")

    # Print a human-readable summary
    print("\n── Summary ──\n")
    for gene in sorted(GENE_EVIDENCE.keys()):
        ev = GENE_EVIDENCE[gene]
        icon = {"HIGH": "🟢", "MODERATE": "🟡", "LOW": "🔴"}.get(ev["wes_confidence"], "⚪")
        lin = f"{ev['lin_concordance']}%" if ev["lin_concordance"] is not None else "N/A"
        n_callable = len(ev["callable_alleles"])
        n_uncallable = len(ev["uncallable_alleles"])
        print(
            f"  {icon} {gene:12s}  "
            f"Confidence: {ev['wes_confidence']:8s}  "
            f"Lin: {lin:5s}  "
            f"Callable: {n_callable:2d}  "
            f"Uncallable: {n_uncallable:2d}  "
            f"Best in benchmarks: {ev['benchmark_top_performers']}"
        )
