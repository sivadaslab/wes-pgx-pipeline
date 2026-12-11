#!/bin/bash
# Example: run the full pipeline from pre-aligned BAMs + VCFs

# 1. Run all four callers and generate consensus
python3 pgx_pipeline/unified_pgx_pipeline.py \
    --input-mode bam+vcf \
    --bam-dir /path/to/bams \
    --vcf-dir /path/to/vcfs

# 2. Normalize allele names and merge sample IDs
python3 pgx_pipeline/normalize_consensus.py \
    /path/to/output/CONSENSUS_REPORT.csv \
    /path/to/output/CONSENSUS_REPORT_NORMALIZED.csv

# 3. Generate allele callability assessment
python3 pgx_pipeline/generate_callability.py \
    /path/to/KAPA_HyperExome_hg38_primary_targets.bed \
    /path/to/output

# 4. Generate diplotype summary table
python3 pgx_pipeline/generate_diplotype_table.py \
    /path/to/output/CONSENSUS_REPORT.csv \
    /path/to/output/PGx_Diplotype_Table.xlsx

# 5. Generate per-patient clinical reports (HTML, print-ready)
python3 pgx_pipeline/generate_clinical_report.py \
    /path/to/output/CONSENSUS_REPORT.csv \
    --output-dir /path/to/output/clinical_reports \
    --lab-name "Your Lab Name" \
    --institution "Your Institution"
