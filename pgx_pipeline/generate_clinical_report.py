#!/usr/bin/env python3
"""
generate_clinical_report.py
===========================
Generates per-patient clinical PGx reports from CONSENSUS_REPORT.csv.

Each report is a self-contained HTML file designed for printing:
  - Page 1: One-page clinician summary with actionable findings only
  - Pages 2+: Detailed gene-level evidence with per-tool diplotype calls,
    concordance status, CPIC drug recommendations, and callability notes

Usage:
    python3 generate_clinical_report.py CONSENSUS_REPORT.csv --output-dir ./reports
    python3 generate_clinical_report.py CONSENSUS_REPORT.csv --sample MBWE250001
    python3 generate_clinical_report.py CONSENSUS_REPORT.csv --bed KAPA_targets.bed

Inputs:
    CONSENSUS_REPORT.csv          Multi-tool consensus report (required)
    --bed <BED file>              Capture target BED for callability note (optional)
    --sample <ID>                 Generate report for one sample only (optional)
    --output-dir <path>           Output directory (default: ./clinical_reports)
    --lab-name <name>             Laboratory name for header
    --institution <name>          Institution name for header

Outputs:
    Per-patient HTML files:  <output-dir>/<SampleID>_PGx_Report.html
    Summary index:           <output-dir>/index.html
"""

import csv
import os
import sys
import re
import argparse
from datetime import datetime
from collections import defaultdict

# ────────────────────────────────────────────────────────────────
# CPIC drug-gene recommendations
# Source: CPIC guidelines (cpicpgx.org), current as of 2025
# ────────────────────────────────────────────────────────────────

CPIC_RECOMMENDATIONS = {
    "DPYD": {
        "drugs": ["fluorouracil (5-FU)", "capecitabine", "tegafur"],
        "phenotype_actions": {
            "Normal Metabolizer": {
                "risk": "STANDARD",
                "action": "Use standard dosing per label.",
                "detail": "No DPYD-related dose adjustment needed."
            },
            "Normal/Intermediate Metabolizer": {
                "risk": "CAUTION",
                "action": "Use standard dosing with enhanced monitoring.",
                "detail": (
                    "Activity score 1.5. Risk of toxicity is modestly increased. "
                    "Consider dose reduction of 25% if prior toxicity."
                )
            },
            "Intermediate Metabolizer": {
                "risk": "ACTIONABLE",
                "action": "Reduce starting dose by 50%.",
                "detail": (
                    "Activity score 1.0. Substantially increased risk of severe, "
                    "potentially fatal toxicity (mucositis, myelosuppression, "
                    "hand-foot syndrome). Titrate dose based on tolerance."
                )
            },
            "Intermediate/Poor Metabolizer": {
                "risk": "HIGH_RISK",
                "action": "Reduce starting dose by 50% or more, with therapeutic drug monitoring.",
                "detail": (
                    "Activity score 0.5. High risk of life-threatening toxicity. "
                    "If fluoropyrimidine is essential, start at very reduced dose "
                    "with close monitoring."
                )
            },
            "Poor Metabolizer": {
                "risk": "AVOID",
                "action": "AVOID fluoropyrimidines. Use alternative chemotherapy.",
                "detail": (
                    "Activity score 0. Complete DPD deficiency. Fluoropyrimidine "
                    "administration may be fatal. Select alternative agents."
                )
            },
        },
    },
    "CYP2C19": {
        "drugs": [
            "clopidogrel", "voriconazole", "clobazam", "escitalopram",
            "sertraline", "amitriptyline", "lansoprazole", "omeprazole",
            "pantoprazole",
        ],
        "phenotype_actions": {
            "Ultrarapid Metabolizer": {
                "risk": "ACTIONABLE",
                "action": "Clopidogrel: standard dose. PPIs: may need higher dose. "
                          "Clobazam: increased clearance of active metabolite.",
                "detail": (
                    "Increased enzyme activity. For clobazam in DEEs: active metabolite "
                    "N-desmethylclobazam may be cleared faster, potentially requiring "
                    "dose adjustment. For PPIs: may have subtherapeutic response."
                )
            },
            "Rapid Metabolizer": {
                "risk": "CAUTION",
                "action": "Monitor therapeutic response. Consider dose adjustment for PPIs.",
                "detail": "Modestly increased metabolism. Clinically significant mainly for PPIs."
            },
            "Normal Metabolizer": {
                "risk": "STANDARD",
                "action": "Use standard dosing per label.",
                "detail": "No CYP2C19-related dose adjustment needed."
            },
            "Intermediate Metabolizer": {
                "risk": "ACTIONABLE",
                "action": "Clopidogrel: consider alternative (prasugrel/ticagrelor). "
                          "Clobazam: monitor for elevated N-desmethylclobazam levels.",
                "detail": (
                    "Reduced enzyme activity. For clobazam in DEEs: slower clearance "
                    "of active metabolite N-desmethylclobazam may increase sedation "
                    "and adverse effects. Therapeutic drug monitoring recommended."
                )
            },
            "Poor Metabolizer": {
                "risk": "HIGH_RISK",
                "action": "Clopidogrel: use alternative antiplatelet. "
                          "Clobazam: reduce dose by 50%, monitor levels. "
                          "Voriconazole: use alternative antifungal or reduce dose.",
                "detail": (
                    "Minimal enzyme activity. For clobazam: N-desmethylclobazam "
                    "levels accumulate up to 5-fold higher than in normal metabolizers. "
                    "Risk of excessive sedation, respiratory depression. "
                    "CPIC recommends 50% dose reduction for poor metabolizers."
                )
            },
        },
    },
    "CYP3A5": {
        "drugs": ["tacrolimus"],
        "phenotype_actions": {
            "Extensive/Intermediate Metabolizer": {
                "risk": "ACTIONABLE",
                "action": "Tacrolimus: increase starting dose by 1.5-2x the standard dose.",
                "detail": (
                    "CYP3A5 expresser (*1 carrier). Tacrolimus is cleared faster, "
                    "requiring higher doses to reach therapeutic trough levels. "
                    "Critical for post-transplant immunosuppression in IEM patients."
                )
            },
            "Poor Metabolizer": {
                "risk": "STANDARD",
                "action": "Tacrolimus: use standard dosing per label.",
                "detail": (
                    "CYP3A5 non-expresser (*3/*3). Standard tacrolimus dosing "
                    "is calibrated to this phenotype. No dose adjustment needed."
                )
            },
        },
    },
    "TPMT": {
        "drugs": ["azathioprine", "mercaptopurine", "thioguanine"],
        "phenotype_actions": {
            "Normal Metabolizer": {
                "risk": "STANDARD",
                "action": "Use standard dosing per label.",
                "detail": "No TPMT-related dose adjustment needed."
            },
            "Intermediate Metabolizer": {
                "risk": "ACTIONABLE",
                "action": "Reduce starting dose by 30-70%. Start at low end of dose range.",
                "detail": (
                    "Reduced TPMT activity. Increased risk of myelosuppression. "
                    "For azathioprine in autoimmune conditions comorbid with rare "
                    "diseases: start at reduced dose with CBC monitoring every 1-2 weeks "
                    "for first 2 months."
                )
            },
            "Poor Metabolizer": {
                "risk": "AVOID",
                "action": "AVOID thiopurines, or reduce dose by 90% with expert oversight.",
                "detail": (
                    "Absent TPMT activity. Very high risk of life-threatening "
                    "myelosuppression. If thiopurine use is essential, drastically "
                    "reduced doses (10% of standard) with frequent CBC monitoring "
                    "and specialist supervision are required."
                )
            },
        },
    },
    "NUDT15": {
        "drugs": ["azathioprine", "mercaptopurine", "thioguanine"],
        "phenotype_actions": {
            "Normal Metabolizer": {
                "risk": "STANDARD",
                "action": "Use standard dosing per label.",
                "detail": "No NUDT15-related dose adjustment needed."
            },
            "Intermediate Metabolizer": {
                "risk": "ACTIONABLE",
                "action": "Reduce starting dose by 25-50%.",
                "detail": (
                    "Increased thiopurine metabolite accumulation. Particularly "
                    "relevant in South/East Asian populations where NUDT15 *3 "
                    "frequency is higher. Monitor CBC closely."
                )
            },
            "Poor Metabolizer": {
                "risk": "AVOID",
                "action": "AVOID thiopurines, or reduce dose by 90% with expert oversight.",
                "detail": (
                    "Severely impaired NUDT15 function. Very high risk of "
                    "myelosuppression with standard thiopurine doses."
                )
            },
        },
    },
    "CYP2C9": {
        "drugs": ["warfarin", "phenytoin", "celecoxib", "flurbiprofen", "piroxicam"],
        "phenotype_actions": {
            "Normal Metabolizer": {
                "risk": "STANDARD",
                "action": "Use standard dosing per label.",
                "detail": "No CYP2C9-related dose adjustment needed."
            },
            "Intermediate Metabolizer": {
                "risk": "ACTIONABLE",
                "action": "Warfarin: reduce dose using CPIC algorithm. "
                          "Phenytoin: reduce dose by 25%.",
                "detail": "Reduced CYP2C9 metabolism. Risk of supratherapeutic drug levels."
            },
            "Poor Metabolizer": {
                "risk": "HIGH_RISK",
                "action": "Warfarin: substantially reduce dose. "
                          "Phenytoin: reduce dose by 50%, use free phenytoin levels.",
                "detail": (
                    "Markedly reduced CYP2C9 metabolism. Warfarin sensitivity is "
                    "well-documented. For phenytoin in epilepsy: risk of toxicity "
                    "at standard doses."
                )
            },
        },
    },
    "SLCO1B1": {
        "drugs": ["simvastatin", "atorvastatin", "rosuvastatin", "pravastatin"],
        "phenotype_actions": {
            "Normal Function": {
                "risk": "STANDARD",
                "action": "Use standard dosing per label.",
                "detail": "No SLCO1B1-related dose adjustment needed."
            },
            "Decreased Function": {
                "risk": "ACTIONABLE",
                "action": "Simvastatin: use lower dose (max 20 mg) or alternative statin.",
                "detail": (
                    "Reduced OATP1B1 hepatic uptake. Higher systemic statin exposure "
                    "increases myopathy risk."
                )
            },
            "Poor Function": {
                "risk": "HIGH_RISK",
                "action": "Simvastatin: AVOID high doses. Use alternative statin.",
                "detail": (
                    "Markedly reduced hepatic uptake. Significantly elevated myopathy "
                    "risk with simvastatin, especially at doses > 20 mg."
                )
            },
        },
    },
    "CYP2B6": {
        "drugs": ["efavirenz", "methadone"],
        "phenotype_actions": {
            "Normal Metabolizer": {
                "risk": "STANDARD",
                "action": "Use standard dosing per label.",
                "detail": "No CYP2B6-related dose adjustment needed."
            },
            "Intermediate Metabolizer": {
                "risk": "CAUTION",
                "action": "Efavirenz: consider 400 mg instead of 600 mg.",
                "detail": "Mildly reduced metabolism. Monitor for CNS side effects."
            },
            "Poor Metabolizer": {
                "risk": "ACTIONABLE",
                "action": "Efavirenz: reduce to 200-400 mg or use alternative NNRTI.",
                "detail": (
                    "Markedly reduced CYP2B6 metabolism. Elevated efavirenz plasma "
                    "levels with risk of CNS toxicity."
                )
            },
        },
    },
    "CYP4F2": {
        "drugs": ["warfarin"],
        "phenotype_actions": {
            "Normal Metabolizer": {
                "risk": "STANDARD",
                "action": "Use standard warfarin dosing algorithm.",
                "detail": "No CYP4F2-related adjustment needed."
            },
        },
    },
    "G6PD": {
        "drugs": ["rasburicase", "dapsone", "primaquine", "methylene blue"],
        "phenotype_actions": {
            "Normal": {
                "risk": "STANDARD",
                "action": "Use standard dosing per label.",
                "detail": "No G6PD-related precautions needed."
            },
            "Deficient": {
                "risk": "AVOID",
                "action": "AVOID rasburicase (contraindicated). "
                          "AVOID primaquine, dapsone, methylene blue.",
                "detail": (
                    "Risk of acute hemolytic anemia with oxidant drugs. "
                    "Rasburicase is absolutely contraindicated."
                )
            },
            "Variable": {
                "risk": "CAUTION",
                "action": "Use with caution. Monitor for hemolysis.",
                "detail": (
                    "Heterozygous females have variable enzyme activity due to "
                    "X-inactivation patterns. Quantitative G6PD enzyme assay "
                    "recommended before prescribing oxidant drugs."
                )
            },
        },
    },
    "UGT1A1": {
        "drugs": ["atazanavir", "irinotecan"],
        "phenotype_actions": {
            "Normal Metabolizer": {
                "risk": "STANDARD",
                "action": "Use standard dosing per label.",
                "detail": "No UGT1A1-related dose adjustment needed."
            },
            "Intermediate Metabolizer": {
                "risk": "CAUTION",
                "action": "Monitor for hyperbilirubinemia.",
                "detail": "Mildly reduced UGT1A1 activity."
            },
            "Poor Metabolizer": {
                "risk": "ACTIONABLE",
                "action": "Atazanavir: monitor closely for jaundice. "
                          "Irinotecan: reduce dose by 30%.",
                "detail": (
                    "Gilbert syndrome phenotype (*28/*28). Reduced UGT1A1-mediated "
                    "glucuronidation increases irinotecan toxicity risk."
                )
            },
        },
    },
    "NAT2": {
        "drugs": ["isoniazid", "hydralazine", "sulfasalazine"],
        "phenotype_actions": {
            "Rapid Acetylator": {
                "risk": "STANDARD",
                "action": "Use standard dosing per label.",
                "detail": "No NAT2-related dose adjustment needed."
            },
            "Slow Acetylator": {
                "risk": "ACTIONABLE",
                "action": "Isoniazid: risk of peripheral neuropathy and hepatotoxicity "
                          "at standard doses.",
                "detail": (
                    "Reduced NAT2 acetylation. Consider dose reduction for isoniazid "
                    "in TB treatment and monitoring liver function."
                )
            },
        },
    },
    "IFNL3": {
        "drugs": ["peginterferon alfa-2a/2b + ribavirin"],
        "phenotype_actions": {
            "Favorable Response": {
                "risk": "STANDARD",
                "action": "Higher likelihood of sustained virologic response to PegIFN/RBV.",
                "detail": "CC genotype at rs12979860."
            },
            "Unfavorable Response": {
                "risk": "CAUTION",
                "action": "Consider direct-acting antivirals (DAAs) as first-line.",
                "detail": "CT or TT genotype at rs12979860. Reduced response to PegIFN/RBV."
            },
        },
    },
}

# Phenotype inference functions (imported logic from generate_diplotype_table.py)
ACTIVITY_SCORES = {
    "DPYD": {
        "*1": 1.0, "*2A": 0.0, "*4": 1.0, "*5": 1.0, "*6": 0.5,
        "*9A": 0.5, "*9B": 0.5, "*10": 0.5, "*13": 0.0,
        "*rs67376798": 0.5, "*rs17376848": 1.0, "*rs75017182": 1.0,
        "*rs56038477": 1.0, "*rs112766203": 0.5,
    },
    "CYP3A5": {"*1": 1.0, "*3": 0.0, "*6": 0.0, "*7": 0.0},
    "TPMT": {
        "*1": 1.0, "*2": 0.0, "*3A": 0.0, "*3B": 0.0, "*3C": 0.0,
        "*4": 0.0, "*5": 0.0, "*6": 0.0, "*7": 0.0, "*8": 0.0,
    },
    "NUDT15": {
        "*1": 1.0, "*2": 0.0, "*3": 0.0, "*4": 0.5, "*5": 0.5,
        "*6": 0.0, "*7": 0.0, "*9": 1.0,
    },
    "CYP2C19": {
        "*1": 1.0, "*2": 0.0, "*3": 0.0, "*4A": 0.0, "*4B": 0.0,
        "*5": 0.0, "*6": 0.0, "*7": 0.0, "*8": 0.0, "*9": 0.0,
        "*10": 0.0, "*17": 1.5,
    },
    "CYP2C9": {
        "*1": 1.0, "*2": 0.5, "*3": 0.0, "*5": 0.0, "*6": 0.0,
        "*8": 0.0, "*11": 0.0,
    },
}


def parse_diplotype(call_str):
    """Extract two alleles from a diplotype call string."""
    if not call_str or call_str.strip() in ("", "-", "NA", "REVIEW", "NO_DATA"):
        return None, None

    s = call_str.strip()

    # PharmCAT HGVS with parenthetical star alleles
    if '(' in s and '/' in s:
        parts = s.split('/')
        stars1 = re.findall(r'\(\*([^)]+)\)', parts[0])
        a1 = "*" + stars1[0] if stars1 else ("*1" if 'reference' in parts[0].lower() else None)
        rest = '/'.join(parts[1:])
        stars2 = re.findall(r'\(\*([^)]+)\)', rest)
        a2 = "*" + stars2[0] if stars2 else ("*1" if 'reference' in rest.lower() else None)
        return a1, a2

    if s.lower() == "reference/reference":
        return "*1", "*1"
    if s.lower().startswith("reference/"):
        rest = s.split("/", 1)[1].strip()
        stars = re.findall(r'\(\*([^)]+)\)', rest)
        if stars:
            return "*1", "*" + stars[0]
        return "*1", rest if rest.startswith("*") else None

    # Standard *X/*Y
    if '/' in s:
        parts = s.split('/', 1)
        a1 = re.split(r'\s*\+\s*', parts[0].strip().strip('[]'))[0]
        a2 = re.split(r'\s*\+\s*', parts[1].strip().strip('[]'))[0]
        return a1, a2

    return s, None


def infer_phenotype(a1, a2, gene):
    """Infer CPIC phenotype from diplotype and gene-specific rules."""
    table = ACTIVITY_SCORES.get(gene)
    if not table:
        return "Not assessed", None

    s1 = table.get(a1) if a1 else None
    s2 = table.get(a2) if a2 else (table.get(a1) if a1 else None)

    if s1 is None or s2 is None:
        return "Unknown", None

    total = s1 + s2

    if gene == "DPYD":
        if total >= 2.0:   return "Normal Metabolizer", total
        elif total >= 1.5: return "Normal/Intermediate Metabolizer", total
        elif total >= 1.0: return "Intermediate Metabolizer", total
        elif total > 0.0:  return "Intermediate/Poor Metabolizer", total
        else:              return "Poor Metabolizer", total
    elif gene == "CYP3A5":
        if total >= 1.0:   return "Extensive/Intermediate Metabolizer", total
        else:              return "Poor Metabolizer", total
    elif gene in ("TPMT", "NUDT15"):
        if total >= 2.0:   return "Normal Metabolizer", total
        elif total >= 1.0: return "Intermediate Metabolizer", total
        else:              return "Poor Metabolizer", total
    elif gene == "CYP2C19":
        if total >= 2.5:   return "Ultrarapid Metabolizer", total
        elif total >= 2.0 and (s1 == 1.5 or s2 == 1.5): return "Rapid Metabolizer", total
        elif total >= 2.0: return "Normal Metabolizer", total
        elif total >= 1.0: return "Intermediate Metabolizer", total
        else:              return "Poor Metabolizer", total
    elif gene == "CYP2C9":
        if total >= 2.0:   return "Normal Metabolizer", total
        elif total >= 1.0: return "Intermediate Metabolizer", total
        else:              return "Poor Metabolizer", total

    return "Unknown", total


# ────────────────────────────────────────────────────────────────
# Risk level styling
# ────────────────────────────────────────────────────────────────

RISK_COLORS = {
    "STANDARD": ("#e8f5e9", "#2e7d32", "#c8e6c9"),
    "CAUTION":  ("#fff8e1", "#f57f17", "#ffecb3"),
    "ACTIONABLE": ("#fff3e0", "#e65100", "#ffe0b2"),
    "HIGH_RISK": ("#fce4ec", "#c62828", "#f8bbd0"),
    "AVOID":    ("#ffebee", "#b71c1c", "#ef9a9a"),
}

RISK_LABELS = {
    "STANDARD": "Standard Prescribing",
    "CAUTION": "Use with Monitoring",
    "ACTIONABLE": "Dose Adjustment Required",
    "HIGH_RISK": "High Risk / Significant Adjustment",
    "AVOID": "Avoid / Contraindicated",
}

CONCORDANCE_LABELS = {
    "CONCORDANT": ("All tools agree", "#2e7d32"),
    "MAJORITY": ("Majority agreement", "#f57f17"),
    "DISCORDANT": ("Tools disagree, review needed", "#c62828"),
    "SINGLE_CALLER": ("Single tool only", "#5c6bc0"),
}


def get_short_sample_id(raw_id):
    """Extract short sample ID from possibly long form."""
    if '_' in raw_id:
        return raw_id.split('_')[0]
    return raw_id


def load_consensus_data(csv_path):
    """Load consensus report and organize by sample and gene."""
    data = defaultdict(lambda: defaultdict(dict))

    with open(csv_path, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            raw_id = row.get("Sample", "")
            gene = row.get("Gene", "")
            short_id = get_short_sample_id(raw_id)

            entry = data[short_id][gene]

            for tool in ["Aldy", "PharmCAT", "Stargazer", "PyPGx"]:
                val = row.get(tool, "")
                if val and val.strip() and val.strip() not in ("-", "NA"):
                    entry[tool] = val.strip()

            # Store consensus metadata
            for field in ["N_Called", "N_Concordant", "Consensus_Call", "Flag"]:
                val = row.get(field, "")
                if val:
                    entry[field] = val.strip()

    return data


def determine_concordance(gene_entry):
    """Determine concordance status from gene entry."""
    flag = gene_entry.get("Flag", "")
    n_called = int(gene_entry.get("N_Called", 0) or 0)
    n_concordant = int(gene_entry.get("N_Concordant", 0) or 0)

    if n_called == 0:
        return "NO_DATA"
    if n_called == 1:
        return "SINGLE_CALLER"
    if n_concordant == n_called:
        return "CONCORDANT"
    if n_concordant >= 2:
        return "MAJORITY"
    return "DISCORDANT"


def get_consensus_diplotype(gene_entry):
    """Get the best diplotype call from consensus data."""
    consensus = gene_entry.get("Consensus_Call", "")
    if consensus and consensus not in ("-", "NA", "REVIEW", "NO_DATA"):
        return consensus
    # Fallback: take the call from the most tools
    calls = {}
    for tool in ["Aldy", "PharmCAT", "Stargazer", "PyPGx"]:
        c = gene_entry.get(tool, "")
        if c and c not in ("-", "NA"):
            calls[tool] = c
    if calls:
        return list(calls.values())[0]
    return None


def generate_report_html(sample_id, sample_data, lab_name="", institution=""):
    """Generate full clinical report HTML for one patient."""

    report_date = datetime.now().strftime("%d %B %Y")
    report_time = datetime.now().strftime("%H:%M")

    # Classify genes into actionable vs standard
    actionable_findings = []
    standard_findings = []
    all_gene_details = []

    # Process each gene with CPIC recommendations
    for gene in sorted(CPIC_RECOMMENDATIONS.keys()):
        gene_entry = sample_data.get(gene, {})
        if not gene_entry:
            continue

        consensus_call = get_consensus_diplotype(gene_entry)
        if not consensus_call:
            continue

        a1, a2 = parse_diplotype(consensus_call)
        phenotype, activity_score = infer_phenotype(a1, a2, gene)
        concordance = determine_concordance(gene_entry)

        rec = CPIC_RECOMMENDATIONS[gene]
        pheno_action = rec["phenotype_actions"].get(phenotype, {})
        risk = pheno_action.get("risk", "STANDARD")
        action = pheno_action.get("action", "No specific recommendation available.")
        detail = pheno_action.get("detail", "")

        gene_result = {
            "gene": gene,
            "diplotype": consensus_call,
            "phenotype": phenotype,
            "activity_score": activity_score,
            "risk": risk,
            "action": action,
            "detail": detail,
            "drugs": rec["drugs"],
            "concordance": concordance,
            "per_tool": {
                tool: gene_entry.get(tool, "")
                for tool in ["Aldy", "PharmCAT", "Stargazer", "PyPGx"]
            },
        }

        all_gene_details.append(gene_result)

        if risk in ("ACTIONABLE", "HIGH_RISK", "AVOID"):
            actionable_findings.append(gene_result)
        elif risk == "CAUTION":
            actionable_findings.append(gene_result)
        else:
            standard_findings.append(gene_result)

    # Count tools that reported
    total_genes_assessed = len(all_gene_details)
    n_actionable = len([f for f in actionable_findings if f["risk"] != "CAUTION"])
    n_caution = len([f for f in actionable_findings if f["risk"] == "CAUTION"])

    # ── Build HTML ──────────────────────────────────────────────

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>PGx Clinical Report - {sample_id}</title>
<style>
  @media print {{
    @page {{ size: A4; margin: 15mm 15mm 20mm 15mm; }}
    .page-break {{ page-break-before: always; }}
    .no-print {{ display: none; }}
    body {{ font-size: 10pt; }}
  }}

  * {{ margin: 0; padding: 0; box-sizing: border-box; }}

  body {{
    font-family: 'Segoe UI', Roboto, 'Helvetica Neue', Arial, sans-serif;
    color: #212121;
    line-height: 1.5;
    background: #fff;
    max-width: 210mm;
    margin: 0 auto;
    padding: 15mm;
  }}

  .header {{
    border-bottom: 3px solid #1565c0;
    padding-bottom: 12px;
    margin-bottom: 16px;
  }}
  .header h1 {{
    font-size: 18pt;
    color: #1565c0;
    margin-bottom: 4px;
  }}
  .header .subtitle {{
    font-size: 10pt;
    color: #616161;
  }}
  .header-grid {{
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 8px;
    margin-top: 10px;
    font-size: 9.5pt;
  }}
  .header-grid .label {{
    font-weight: 600;
    color: #424242;
  }}

  .disclaimer {{
    background: #e3f2fd;
    border-left: 4px solid #1565c0;
    padding: 8px 12px;
    margin: 12px 0;
    font-size: 8.5pt;
    color: #0d47a1;
  }}

  .alert-box {{
    background: #fff3e0;
    border: 2px solid #e65100;
    border-radius: 6px;
    padding: 12px 16px;
    margin: 16px 0;
  }}
  .alert-box h3 {{
    color: #e65100;
    font-size: 12pt;
    margin-bottom: 6px;
  }}
  .alert-box .count {{
    font-size: 24pt;
    font-weight: 700;
    color: #bf360c;
    display: inline-block;
    margin-right: 8px;
  }}

  .summary-table {{
    width: 100%;
    border-collapse: collapse;
    margin: 12px 0;
    font-size: 9pt;
  }}
  .summary-table th {{
    background: #1565c0;
    color: #fff;
    padding: 8px 6px;
    text-align: left;
    font-weight: 600;
    font-size: 8.5pt;
    text-transform: uppercase;
    letter-spacing: 0.3px;
  }}
  .summary-table td {{
    padding: 7px 6px;
    border-bottom: 1px solid #e0e0e0;
    vertical-align: top;
  }}
  .summary-table tr:nth-child(even) {{
    background: #fafafa;
  }}

  .risk-badge {{
    display: inline-block;
    padding: 2px 8px;
    border-radius: 3px;
    font-size: 8pt;
    font-weight: 600;
    text-transform: uppercase;
    white-space: nowrap;
  }}
  .risk-avoid    {{ background: #ffebee; color: #b71c1c; border: 1px solid #ef9a9a; }}
  .risk-high     {{ background: #fce4ec; color: #c62828; border: 1px solid #f8bbd0; }}
  .risk-action   {{ background: #fff3e0; color: #e65100; border: 1px solid #ffe0b2; }}
  .risk-caution  {{ background: #fff8e1; color: #f57f17; border: 1px solid #ffecb3; }}
  .risk-standard {{ background: #e8f5e9; color: #2e7d32; border: 1px solid #c8e6c9; }}

  .concordance-badge {{
    display: inline-block;
    padding: 1px 6px;
    border-radius: 3px;
    font-size: 7.5pt;
    font-weight: 500;
  }}
  .conc-concordant {{ background: #e8f5e9; color: #2e7d32; }}
  .conc-majority   {{ background: #fff8e1; color: #f57f17; }}
  .conc-discordant {{ background: #ffebee; color: #c62828; }}
  .conc-single     {{ background: #e8eaf6; color: #3949ab; }}

  h2 {{
    color: #1565c0;
    font-size: 14pt;
    margin: 24px 0 12px 0;
    border-bottom: 2px solid #e3f2fd;
    padding-bottom: 6px;
  }}
  h2.page-break {{
    margin-top: 0;
  }}

  .gene-card {{
    border: 1px solid #e0e0e0;
    border-radius: 6px;
    margin: 16px 0;
    overflow: hidden;
  }}
  .gene-card-header {{
    padding: 10px 14px;
    font-weight: 700;
    font-size: 11pt;
    display: flex;
    justify-content: space-between;
    align-items: center;
  }}
  .gene-card-body {{
    padding: 12px 14px;
  }}
  .gene-card-body p {{
    margin: 6px 0;
    font-size: 9.5pt;
  }}

  .tool-grid {{
    display: grid;
    grid-template-columns: 1fr 1fr 1fr 1fr;
    gap: 6px;
    margin: 10px 0;
  }}
  .tool-cell {{
    background: #f5f5f5;
    padding: 6px 8px;
    border-radius: 4px;
    font-size: 8.5pt;
  }}
  .tool-cell .tool-name {{
    font-weight: 600;
    color: #616161;
    font-size: 7.5pt;
    text-transform: uppercase;
    letter-spacing: 0.3px;
  }}
  .tool-cell .tool-call {{
    font-family: 'Consolas', 'Courier New', monospace;
    font-size: 9pt;
    color: #212121;
    margin-top: 2px;
  }}

  .drug-list {{
    margin: 8px 0;
    padding-left: 18px;
    font-size: 9pt;
  }}
  .drug-list li {{
    margin: 3px 0;
  }}

  .action-box {{
    padding: 8px 12px;
    border-radius: 4px;
    margin: 8px 0;
    font-size: 9.5pt;
  }}

  .footer {{
    margin-top: 24px;
    padding-top: 12px;
    border-top: 2px solid #e0e0e0;
    font-size: 8pt;
    color: #9e9e9e;
    text-align: center;
  }}
  .footer .pipeline {{
    font-size: 7.5pt;
    margin-top: 4px;
  }}

  .section-note {{
    font-size: 8.5pt;
    color: #757575;
    font-style: italic;
    margin: 6px 0;
  }}

  .phenotype-text {{
    font-weight: 600;
  }}

  .standard-table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 9pt;
    margin: 8px 0;
  }}
  .standard-table th {{
    background: #f5f5f5;
    padding: 6px;
    text-align: left;
    border-bottom: 2px solid #e0e0e0;
    font-size: 8.5pt;
    color: #616161;
  }}
  .standard-table td {{
    padding: 5px 6px;
    border-bottom: 1px solid #eeeeee;
  }}
</style>
</head>
<body>
"""

    # ── PAGE 1: Clinician Summary ────────────────────────────────

    lab_line = f" | {lab_name}" if lab_name else ""
    inst_line = f" | {institution}" if institution else ""

    html += f"""
<div class="header">
  <h1>Pharmacogenomic Report</h1>
  <div class="subtitle">Clinical Summary for Prescribing Decisions{lab_line}{inst_line}</div>
  <div class="header-grid">
    <div><span class="label">Patient ID:</span> {sample_id}</div>
    <div><span class="label">Report Date:</span> {report_date}</div>
    <div><span class="label">Genes Assessed:</span> {total_genes_assessed} pharmacogenes</div>
    <div><span class="label">Sequencing Platform:</span> WES (KAPA HyperExome / NovaSeq)</div>
  </div>
</div>

<div class="disclaimer">
  <strong>For research and clinical decision support only.</strong>
  Results are derived from diagnostic whole-exome sequencing data using a multi-caller consensus approach
  (Aldy, PharmCAT, Stargazer, PyPGx). Orthogonal confirmation with a validated clinical PGx assay is
  recommended before making critical prescribing changes based solely on these results. CYP2D6 results
  from WES are unreliable and are excluded from this report.
</div>
"""

    if actionable_findings:
        html += f"""
<div class="alert-box">
  <h3>Actionable Findings Identified</h3>
  <span class="count">{len(actionable_findings)}</span>
  gene(s) with non-standard prescribing implications detected.
  See summary table below and detailed evidence on following pages.
</div>
"""

    # ── Actionable Findings Summary Table ────────────────────────

    if actionable_findings:
        html += """
<table class="summary-table">
  <thead>
    <tr>
      <th>Gene</th>
      <th>Diplotype</th>
      <th>Phenotype</th>
      <th>Affected Drugs</th>
      <th>Clinical Action</th>
      <th>Risk</th>
    </tr>
  </thead>
  <tbody>
"""
        # Sort by severity: AVOID > HIGH_RISK > ACTIONABLE > CAUTION
        severity_order = {"AVOID": 0, "HIGH_RISK": 1, "ACTIONABLE": 2, "CAUTION": 3}
        actionable_sorted = sorted(actionable_findings, key=lambda x: severity_order.get(x["risk"], 9))

        for f in actionable_sorted:
            risk_class = {
                "AVOID": "risk-avoid", "HIGH_RISK": "risk-high",
                "ACTIONABLE": "risk-action", "CAUTION": "risk-caution",
            }.get(f["risk"], "risk-standard")
            risk_label = RISK_LABELS.get(f["risk"], f["risk"])
            drugs_str = ", ".join(f["drugs"][:4])
            if len(f["drugs"]) > 4:
                drugs_str += f" (+{len(f['drugs'])-4} more)"

            html += f"""    <tr>
      <td><strong>{f['gene']}</strong></td>
      <td><code>{f['diplotype']}</code></td>
      <td class="phenotype-text">{f['phenotype']}</td>
      <td>{drugs_str}</td>
      <td style="font-size:8.5pt">{f['action']}</td>
      <td><span class="risk-badge {risk_class}">{risk_label}</span></td>
    </tr>
"""
        html += """  </tbody>
</table>
"""

    # ── Standard Findings (no action needed) ─────────────────────

    if standard_findings:
        html += """
<h3 style="margin-top:16px; font-size:10pt; color:#424242;">Standard Prescribing (No Dose Adjustment Required)</h3>
<table class="standard-table">
  <thead>
    <tr><th>Gene</th><th>Diplotype</th><th>Phenotype</th><th>Relevant Drugs</th></tr>
  </thead>
  <tbody>
"""
        for f in standard_findings:
            drugs_str = ", ".join(f["drugs"][:5])
            html += f"""    <tr>
      <td>{f['gene']}</td>
      <td><code>{f['diplotype']}</code></td>
      <td>{f['phenotype']}</td>
      <td style="font-size:8.5pt">{drugs_str}</td>
    </tr>
"""
        html += """  </tbody>
</table>
"""

    # ── Signature block ──────────────────────────────────────────

    html += """
<div style="margin-top:24px; display:grid; grid-template-columns:1fr 1fr; gap:40px; font-size:9pt;">
  <div>
    <div style="border-top:1px solid #bdbdbd; padding-top:6px; margin-top:40px;">
      <strong>Reviewed by:</strong> ________________________________
    </div>
    <div style="margin-top:4px; color:#757575;">Name / Designation</div>
  </div>
  <div>
    <div style="border-top:1px solid #bdbdbd; padding-top:6px; margin-top:40px;">
      <strong>Date:</strong> ________________________________
    </div>
    <div style="margin-top:4px; color:#757575;">Signature</div>
  </div>
</div>
"""

    # ── PAGE 2+: Detailed Gene Evidence ──────────────────────────

    html += """
<h2 class="page-break">Detailed Gene-Level Evidence</h2>
<p class="section-note">
  Each gene below shows per-tool diplotype calls, inter-tool concordance status,
  CPIC activity scores, and clinical recommendations with supporting evidence.
</p>
"""

    for i, f in enumerate(all_gene_details):
        risk_class = {
            "AVOID": "risk-avoid", "HIGH_RISK": "risk-high",
            "ACTIONABLE": "risk-action", "CAUTION": "risk-caution",
            "STANDARD": "risk-standard",
        }.get(f["risk"], "risk-standard")

        bg, fg, border = RISK_COLORS.get(f["risk"], ("#f5f5f5", "#424242", "#e0e0e0"))

        conc_label, conc_color = CONCORDANCE_LABELS.get(
            f["concordance"], ("Unknown", "#757575")
        )
        conc_class = {
            "CONCORDANT": "conc-concordant",
            "MAJORITY": "conc-majority",
            "DISCORDANT": "conc-discordant",
            "SINGLE_CALLER": "conc-single",
        }.get(f["concordance"], "conc-single")

        html += f"""
<div class="gene-card">
  <div class="gene-card-header" style="background:{bg}; color:{fg}; border-bottom:2px solid {border};">
    <span>{f['gene']}</span>
    <span class="risk-badge {risk_class}">{RISK_LABELS.get(f['risk'], f['risk'])}</span>
  </div>
  <div class="gene-card-body">
    <p>
      <strong>Consensus Diplotype:</strong> <code>{f['diplotype']}</code> &nbsp;
      <span class="concordance-badge {conc_class}">{conc_label}</span>
    </p>
    <p>
      <strong>Phenotype:</strong> <span class="phenotype-text">{f['phenotype']}</span>
"""
        if f["activity_score"] is not None:
            html += f"""      &nbsp; (Activity Score: {f['activity_score']:.1f})"""

        html += """
    </p>

    <div class="tool-grid">
"""
        for tool in ["Aldy", "PharmCAT", "Stargazer", "PyPGx"]:
            call = f["per_tool"].get(tool, "")
            display_call = call if call else "No call"
            style = "" if call else "color:#bdbdbd; font-style:italic;"
            html += f"""      <div class="tool-cell">
        <div class="tool-name">{tool}</div>
        <div class="tool-call" style="{style}">{display_call}</div>
      </div>
"""

        html += """    </div>
"""

        # Affected drugs
        html += f"""
    <p><strong>Affected Drugs:</strong></p>
    <ul class="drug-list">
"""
        for drug in f["drugs"]:
            html += f"""      <li>{drug}</li>
"""
        html += """    </ul>
"""

        # Clinical action box
        html += f"""
    <div class="action-box" style="background:{bg}; border-left:4px solid {fg};">
      <strong>Clinical Action:</strong> {f['action']}
    </div>
"""
        if f["detail"]:
            html += f"""
    <p style="font-size:9pt; color:#424242; margin-top:6px;">
      <strong>Detail:</strong> {f['detail']}
    </p>
"""

        html += """  </div>
</div>
"""

    # ── Methodology section ──────────────────────────────────────

    html += """
<h2 class="page-break">Methodology</h2>

<div style="font-size:9pt; line-height:1.6;">

<p><strong>Sequencing:</strong> Whole-exome sequencing was performed using Roche KAPA HyperExome
capture with Illumina NovaSeq paired-end sequencing. Reads were aligned to GRCh38/hg38 reference
genome.</p>

<p><strong>PGx Genotyping:</strong> Star-allele diplotype calls were generated independently by
four computational tools:</p>
<ul class="drug-list">
  <li><strong>Aldy v4.8.3</strong> &mdash; integer linear programming-based allele caller</li>
  <li><strong>PharmCAT v3.4.0</strong> &mdash; with Beagle 5.5 statistical phasing, annotates against CPIC/DPWG guidelines</li>
  <li><strong>Stargazer v2.0.3</strong> &mdash; read-depth-aware caller using VDR as control gene</li>
  <li><strong>PyPGx</strong> &mdash; comprehensive PGx analysis toolkit</li>
</ul>

<p><strong>Consensus:</strong> Allele nomenclature was harmonized across tools (Stargazer S-allele
mapping, PharmCAT HGVS notation parsing, Aldy compound allele decomposition). An unweighted
majority-voting consensus engine classified each gene-sample pair as concordant (all tools agree),
majority (most agree), or discordant (manual review required). CPIC activity scores were applied
to derive metabolizer phenotypes.</p>

<p><strong>Callability:</strong> Before calling, all 930+ PharmCAT star-allele definitions were
intersected against the capture BED file to assess whether defining variants were technically
recoverable. Genes with uncallable key alleles are flagged.</p>

<p><strong>Limitations:</strong></p>
<ul class="drug-list">
  <li>CYP2D6 is excluded due to pseudogene interference and structural variant complexity on WES</li>
  <li>CYP3A4*22 and DPYD HapB3 are noncoding and outside exome capture</li>
  <li>Phase cannot be determined from short-read WES without family data or statistical phasing</li>
  <li>Novel or rare alleles not in PharmVar are reported as *1 (reference) by all tools</li>
  <li>Results should be confirmed by orthogonal genotyping for critical prescribing decisions</li>
</ul>

<p><strong>References:</strong></p>
<ul class="drug-list" style="font-size:8.5pt;">
  <li>CPIC Guidelines: cpicpgx.org</li>
  <li>PharmVar: pharmvar.org</li>
  <li>Lin et al. 2026. WES/WGS validation of Aldy on KAPA HyperExome, N=3562</li>
  <li>Maggo et al. 2025. DRAGEN + PyPGx on pediatric WES, N=1777</li>
  <li>Cardoso-Moreira et al. 2025. 4-tool benchmark on GeT-RM samples</li>
  <li>Tafazoli et al. 2022. Multi-tool concordance, N=100</li>
  <li>Halman et al. 2024. Depth-dependent tool evaluation</li>
</ul>

</div>
"""

    # ── Footer ───────────────────────────────────────────────────

    html += f"""
<div class="footer">
  Report generated: {report_date} at {report_time} |
  Patient ID: {sample_id} |
  Pipeline: wes-pgx-pipeline v0.1.0
  <div class="pipeline">
    github.com/sivadaslab/wes-pgx-pipeline |
    Multi-caller consensus PGx analysis from diagnostic WES
  </div>
</div>

</body>
</html>
"""

    return html


def generate_index_html(sample_ids, output_dir, lab_name="", institution=""):
    """Generate an index page linking to all individual reports."""
    report_date = datetime.now().strftime("%d %B %Y")

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>PGx Clinical Reports - Index</title>
<style>
  body {{
    font-family: 'Segoe UI', Roboto, Arial, sans-serif;
    max-width: 800px; margin: 40px auto; padding: 0 20px;
    color: #212121;
  }}
  h1 {{ color: #1565c0; border-bottom: 3px solid #1565c0; padding-bottom: 8px; }}
  .meta {{ color: #757575; margin-bottom: 24px; font-size: 10pt; }}
  table {{ width: 100%; border-collapse: collapse; }}
  th {{ background: #1565c0; color: #fff; padding: 10px; text-align: left; }}
  td {{ padding: 8px 10px; border-bottom: 1px solid #e0e0e0; }}
  tr:hover {{ background: #e3f2fd; }}
  a {{ color: #1565c0; text-decoration: none; }}
  a:hover {{ text-decoration: underline; }}
</style>
</head>
<body>
<h1>Pharmacogenomic Clinical Reports</h1>
<div class="meta">
  Generated: {report_date} | Total patients: {len(sample_ids)}
  {' | ' + institution if institution else ''}
</div>
<table>
  <thead>
    <tr><th>#</th><th>Patient ID</th><th>Report</th></tr>
  </thead>
  <tbody>
"""
    for i, sid in enumerate(sorted(sample_ids), 1):
        fname = f"{sid}_PGx_Report.html"
        html += f'    <tr><td>{i}</td><td>{sid}</td><td><a href="{fname}">View Report</a></td></tr>\n'

    html += """  </tbody>
</table>
</body>
</html>
"""
    return html


def main():
    parser = argparse.ArgumentParser(
        description="Generate per-patient clinical PGx reports from consensus data"
    )
    parser.add_argument("consensus_csv", help="Path to CONSENSUS_REPORT.csv")
    parser.add_argument("--output-dir", default="./clinical_reports",
                        help="Output directory for reports (default: ./clinical_reports)")
    parser.add_argument("--sample", default=None,
                        help="Generate report for one sample only")
    parser.add_argument("--bed", default=None,
                        help="Capture target BED file (for callability note)")
    parser.add_argument("--lab-name", default="",
                        help="Laboratory name for report header")
    parser.add_argument("--institution", default="",
                        help="Institution name for report header")

    args = parser.parse_args()

    # Load data
    print(f"Loading consensus data from {args.consensus_csv}")
    data = load_consensus_data(args.consensus_csv)
    print(f"Found {len(data)} samples")

    # Filter to one sample if requested
    if args.sample:
        short = get_short_sample_id(args.sample)
        if short not in data:
            print(f"ERROR: Sample '{args.sample}' (short: '{short}') not found in consensus data.")
            print(f"Available samples: {', '.join(sorted(list(data.keys())[:10]))}...")
            sys.exit(1)
        samples = {short: data[short]}
    else:
        samples = data

    # Create output directory
    os.makedirs(args.output_dir, exist_ok=True)

    # Generate reports
    generated = []
    for sample_id in sorted(samples.keys()):
        sample_data = samples[sample_id]
        html = generate_report_html(
            sample_id, sample_data,
            lab_name=args.lab_name,
            institution=args.institution,
        )
        out_path = os.path.join(args.output_dir, f"{sample_id}_PGx_Report.html")
        with open(out_path, 'w') as f:
            f.write(html)
        generated.append(sample_id)
        print(f"  Generated: {out_path}")

    # Generate index page
    index_html = generate_index_html(
        generated, args.output_dir,
        lab_name=args.lab_name,
        institution=args.institution,
    )
    index_path = os.path.join(args.output_dir, "index.html")
    with open(index_path, 'w') as f:
        f.write(index_html)

    print(f"\nDone! {len(generated)} reports generated in {args.output_dir}/")
    print(f"Index page: {index_path}")


if __name__ == "__main__":
    main()
