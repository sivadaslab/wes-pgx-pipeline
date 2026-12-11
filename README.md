# WES-PGx Pipeline

A modular Python framework for pharmacogenomic (PGx) analysis from diagnostic whole-exome sequencing (WES) data. The pipeline integrates four independent star-allele callers into a single consensus workflow with allele-level callability assessment and quality-gated clinical reporting.

## What it does

1. **Runs four star-allele callers** on the same aligned WES data: Aldy v4.8.3, PharmCAT v3.4.0 (with Beagle phasing), Stargazer v2.0.3, and PyPGx
2. **Harmonizes nomenclature** across tools (Stargazer S-alleles, PharmCAT HGVS bracket notation, Aldy compound alleles) into PharmVar standard names
3. **Assesses allele-level callability** by intersecting PharmCAT allele definitions against the capture target BED, with empirical depth verification
4. **Produces a consensus report** flagging each sample-gene combination as CONCORDANT, MAJORITY, DISCORDANT, or SINGLE_CALLER
5. **Infers CPIC phenotypes** from activity scores, distinguishing technically supported findings from those requiring validation

## Architecture

```
BAM + VCF + BED
      |
      v
  ┌───────────────────────────────────┐
  │  Callability assessment           │
  │  (BED overlap + depth at PGx loci)│
  └────────────┬──────────────────────┘
               |
  ┌────────────v──────────────────────┐
  │        Star-allele calling        │
  │  ┌─────┐ ┌────────┐ ┌─────────┐  │
  │  │Aldy │ │PharmCAT│ │Stargazer│  │
  │  │(BAM)│ │ (VCF)  │ │(BAM+VCF)│  │
  │  └──┬──┘ └───┬────┘ └────┬────┘  │
  │     │        │           │        │
  │  ┌──v────────v───────────v──┐     │
  │  │      PyPGx (BAM)         │     │
  │  └──────────┬───────────────┘     │
  └─────────────┼─────────────────────┘
                |
  ┌─────────────v─────────────────────┐
  │  Nomenclature harmonization       │
  │  (S-alleles, HGVS, compound)      │
  └─────────────┬─────────────────────┘
                |
  ┌─────────────v─────────────────────┐
  │  Consensus engine                 │
  │  (majority voting + CPIC scores)  │
  └─────────────┬─────────────────────┘
                |
                v
         CONSENSUS_REPORT.csv
         + phenotype table
         + callability report
         + per-patient clinical reports
```

## Requirements

### Software

| Tool | Version tested | Purpose |
|------|---------------|---------|
| Python | 3.10+ | Pipeline scripts |
| BWA | 0.7.17+ | Read alignment (if starting from FASTQ) |
| samtools | 1.17+ | BAM processing |
| bcftools | 1.17+ | VCF processing and variant calling |
| Java | 11+ | Beagle and PharmCAT JARs |
| Aldy | 4.8.3 | Star-allele calling from BAM |
| PyPGx | 0.23+ | Batch NGS genotyping |
| Beagle | 5.5 | Statistical phasing before PharmCAT |
| PharmCAT | 3.4.0 | CPIC/DPWG clinical annotations |
| Stargazer | 2.0.3 | SNV + copy number genotyping |

### Python packages

```bash
pip install openpyxl pysam pypgx
```

### Reference data

- `hg38.fa` with BWA and samtools indices
- 1000 Genomes phasing panel VCFs (chr1-22, for Beagle)
- WES capture target BED file (e.g., Roche KAPA HyperExome)
- PharmCAT positions VCF (`pharmcat_positions.vcf.bgz`)

## Quick start

### 1. Clone and configure

```bash
git clone https://github.com/sivadaslab/wes-pgx-pipeline.git
cd wes-pgx-pipeline
```

Edit the `CONFIG` dictionary at the top of `pgx_pipeline/unified_pgx_pipeline.py` to point to your reference files, tool paths, and input directories.

### 2. Run the pipeline

```bash
# From pre-aligned BAMs + VCFs (most common for diagnostic labs)
python3 pgx_pipeline/unified_pgx_pipeline.py \
    --input-mode bam+vcf \
    --bam-dir /path/to/bams \
    --vcf-dir /path/to/vcfs

# From raw FASTQ
python3 pgx_pipeline/unified_pgx_pipeline.py \
    --input-mode fastq

# Run only specific callers
python3 pgx_pipeline/unified_pgx_pipeline.py --only aldy pypgx

# Rebuild consensus from existing results
python3 pgx_pipeline/unified_pgx_pipeline.py --consensus-only
```

### 3. Normalize and analyze

```bash
# Harmonize allele names and merge split sample IDs
python3 pgx_pipeline/normalize_consensus.py CONSENSUS_REPORT.csv CONSENSUS_REPORT_NORMALIZED.csv

# Generate allele-level callability report
python3 pgx_pipeline/generate_callability.py /path/to/capture.bed ./output

# Generate diplotype summary table (Excel)
python3 pgx_pipeline/generate_diplotype_table.py CONSENSUS_REPORT.csv output_table.xlsx
```

## Pipeline modules

| Module | Purpose |
|--------|---------|
| `unified_pgx_pipeline.py` | Main pipeline: shared preprocessing, four caller invocations, consensus report generation |
| `pgx_gene_evidence.py` | Gene evidence dictionary with WES confidence tiers, callability data, and literature references for 15 CPIC pharmacogenes |
| `normalize_consensus.py` | Sample ID merging and allele nomenclature harmonization (Stargazer S-alleles, PharmCAT HGVS, Aldy compound notation) |
| `generate_callability.py` | Intersects PharmCAT allele definitions against capture BED to produce per-allele and per-gene callability reports |
| `generate_diplotype_table.py` | Generates a color-coded Excel summary with per-tool diplotype calls, CPIC phenotypes, and variant carrier flags |
| `regenerate_aldy_csv.py` | Utility to rebuild Aldy summary CSV from raw `.aldy` output files using column-based parsing |
| `fix_aldy_parser.py` | Patches the regex-based Aldy parser to prevent loss of compound alleles and second alleles |
| `extract_pypgx_table.py` | Extracts PyPGx diplotype calls into a flat table for downstream analysis |
| `generate_clinical_report.py` | Generates per-patient clinical PGx reports (HTML): 1-page clinician summary with actionable findings, followed by detailed gene-level evidence with per-tool calls, CPIC drug recommendations, and methodology |

## Consensus report format

The primary output `CONSENSUS_REPORT.csv` contains one row per sample-gene combination:

| Column | Description |
|--------|-------------|
| Sample | Patient sample ID |
| Gene | Pharmacogene |
| Aldy, PharmCAT, Stargazer, PyPGx | Star-allele call from each tool |
| N_Called | Number of tools that returned a result (0-4) |
| N_Concordant | Number agreeing with the consensus |
| Consensus_Call | Agreed allele, or `REVIEW` if discordant |
| Flag | CONCORDANT, MAJORITY, DISCORDANT, SINGLE_CALLER, or NO_DATA |

## Callability assessment

Not all star alleles are callable from WES. The pipeline evaluates each PharmCAT allele definition against the capture target BED and classifies alleles as:

- **Fully callable**: all defining variants fall within captured regions
- **Partially callable**: some defining variants captured, others outside capture
- **Uncallable**: key defining variants outside WES capture (e.g., deep intronic, promoter)

In our validation cohort using Roche KAPA HyperExome, 902 of 930 allele definitions (97.0%) across 15 pharmacogenes were fully callable. Seven definitions were uncallable, including clinically relevant variants for CYP3A4\*22 and DPYD HapB3.

## Nomenclature harmonization

Each caller uses its own naming conventions. The normalization module handles:

- **Stargazer S-alleles**: `*S3` to `*2A`, `*S6` to `*5`, `*S10` to `*9A`, etc.
- **PharmCAT HGVS bracket notation**: `c.1905+1G>A (*2A)/[c.85T>C (*9A) + c.1627A>G (*5)]` parsed to extract star alleles
- **Aldy compound alleles**: `*5+rs1801160+rs3918290` split into constituent alleles
- **G6PD**: Aldy `*B` mapped to `*1` for cross-tool comparison

## Clinical reports

Generate per-patient clinical PGx reports designed for prescribing clinicians:

```bash
# Generate reports for all patients
python3 pgx_pipeline/generate_clinical_report.py CONSENSUS_REPORT.csv \
    --output-dir ./clinical_reports \
    --lab-name "Division of Molecular Biology & Genetics" \
    --institution "St. John's Medical College Hospital"

# Generate for one patient
python3 pgx_pipeline/generate_clinical_report.py CONSENSUS_REPORT.csv \
    --sample SAMPLE001 --output-dir ./reports
```

Each HTML report includes:
- **Page 1: Clinician summary** with only actionable findings, color-coded by risk level (Avoid / High Risk / Dose Adjustment / Monitoring / Standard), affected drugs, and recommended clinical actions
- **Pages 2+: Detailed gene evidence** with per-tool diplotype calls, inter-tool concordance badges, CPIC activity scores, drug-specific dosing guidance, and supporting literature
- **Methodology section** describing the analytical pipeline, tools, and limitations
- Signature block for clinical sign-off

Reports are print-ready (A4 layout with page breaks) and can be saved as PDF from any browser.

## Resume and checkpoint

The pipeline saves progress to `pipeline_state.json` after each step. If interrupted (crash, Ctrl+C, power loss), re-running the same command resumes from the exact point of interruption. Delete `pipeline_state.json` to force a full re-run.

## Limitations

- **CYP2D6 structural variants** (deletions, duplications, hybrid alleles affecting 10-15% of patients) are invisible from short-read WES regardless of depth. SNV-based callability metrics overstate true CYP2D6 callability.
- **VKORC1 -1639G>A**: despite probe presence in the KAPA HyperExome kit, empirical coverage is near zero due to hybridization efficiency failure.
- **UGT1A1 TA repeats**: Stargazer and Aldy call `*28` from the repeat; PharmCAT calls `*80` from the tag SNP rs887829. Concordance is low (32.7%) due to this representation difference, not genuine disagreement.

## Development context

Developed and validated on a tertiary-care pediatric diagnostic WES cohort (Roche KAPA HyperExome, Illumina NovaSeq) at the Division of Molecular Biology & Genetics, St. John's Medical College Hospital, Bangalore.

## Citation

If you use this pipeline, please cite:

> Sivadas A. WES-PGx Pipeline: Multi-caller consensus pharmacogenomics from diagnostic whole-exome sequencing. GitHub repository, 2026. https://github.com/sivadaslab/wes-pgx-pipeline

## License

MIT License. See [LICENSE](LICENSE) for details.
