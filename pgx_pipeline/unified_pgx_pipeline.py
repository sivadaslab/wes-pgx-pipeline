#!/usr/bin/env python3
"""
╔══════════════════════════════════════════════════════════════════╗
║         UNIFIED PGx CONSENSUS PIPELINE                         ║
║                                                                  ║
║  Integrates: Aldy · Beagle+PharmCAT · Stargazer · PyPGx         ║
║                                                                  ║
║  FASTQ → Alignment → Variant Calling → 4 Pipelines → Consensus  ║
╚══════════════════════════════════════════════════════════════════╝

Shared preprocessing avoids redundant alignment/variant-calling.
Each pipeline runs independently — one failure does not block others.
A final consensus report flags concordance and discordance across tools.

Usage:
    # Start from raw FASTQ (default)
    python3 unified_pgx_pipeline.py

    # Start from pre-aligned BAMs (skip alignment, still call variants)
    python3 unified_pgx_pipeline.py --input-mode bam --bam-dir /path/to/bams

    # Start from BAM + VCF (skip alignment AND variant calling)
    python3 unified_pgx_pipeline.py --input-mode bam+vcf --bam-dir /path/to/bams --vcf-dir /path/to/vcfs

    # Pipeline selection
    python3 unified_pgx_pipeline.py --skip aldy              # skip Aldy
    python3 unified_pgx_pipeline.py --only stargazer pypgx   # run only these two
    python3 unified_pgx_pipeline.py --consensus-only         # just rebuild report
"""

import subprocess
import os
import sys
import time
import json
import glob
import csv
import logging
import argparse
import re
from datetime import datetime
from collections import defaultdict

# ── Import the gene evidence module (must be in the same directory) ──
try:
    from pgx_gene_evidence import (
        GENE_EVIDENCE,
        build_enhanced_consensus,
        generate_callability_report,
        verify_bed_overlap,
        compute_pgx_coverage,
        aggregate_coverage_qc,
        record_tool_versions,
        flag_reference_defaults,
        annotate_rare_variants,
        parse_varseq_export,
        load_pharmcat_positions,
    )
    EVIDENCE_MODULE_AVAILABLE = True
except ImportError:
    EVIDENCE_MODULE_AVAILABLE = False
    logging.warning(
        "pgx_gene_evidence.py not found — falling back to basic consensus. "
        "Place it in the same directory as this script for full functionality."
    )

# ╔══════════════════════════════════════════════════════════════╗
# ║                    CONFIGURATION                             ║
# ╚══════════════════════════════════════════════════════════════╝

CONFIG = {
    # ── Input Mode ──
    # "fastq"   → start from raw reads     (needs fastq_dir)
    # "bam"     → start from aligned BAMs   (needs bam_dir, skips alignment)
    # "bam+vcf" → start from BAM + VCF      (needs bam_dir + vcf_dir, skips alignment & variant calling)
    # Can also be set via --input-mode, --bam-dir, --vcf-dir on the command line.
    "input_mode": "bam+vcf",

    # ── Input Directories (set the ones matching your input_mode) ──
    "fastq_dir": None,
    "bam_dir": None,   # Override via --bam-dir on command line
    "vcf_dir": None,   # Override via --vcf-dir on command line

    # ── Reference Genome ──
    "ref_fasta": "/mnt/win_nfs/PGx/pgx_pipeline/reference/hg38.fa",

    # ── Shared Output ──
    "work_dir": "/mnt/win_nfs/PGx/pgx_pipeline/output",
    "threads": 128,
    "platform": "illumina",
    "assembly": "GRCh38",

    # ── Capture Regions (Roche KAPA HyperExome) ──
    "wes_bed": "/mnt/win_nfs/PGx/pgx_pipeline/reference/KAPA_HyperExome_hg38_primary_targets.bed",

    # ── Pipeline 1: Aldy ──
    "aldy_gene_list": "/mnt/win_nfs/PGx/pgx_pipeline/pgx_genes.txt",

    # ── Pipeline 2: Beagle + PharmCAT ──
    "beagle_jar": "/mnt/win_nfs/PGx/pgx_pipeline/tools/beagle.27Feb25.75f.jar",
    "pharmcat_jar": "/mnt/win_nfs/PGx/pgx_pipeline/tools/pharmcat-latest-all.jar",
    "pgx_bed": "/mnt/win_nfs/PGx/pgx_pipeline/tools/pharmcat_regions.bed",
    "ref_panel_dir": "/mnt/win_nfs/PGx/pgx_pipeline/1000G_ref",

    # ── Pipeline 3: Stargazer ──
    "stargazer_main": (
        "/mnt/win_nfs/PGx/pgx_pipeline/tools/stargazer/"
        "stargazer-grc38-2.0.3/stargazer/__main__.py"
    ),
    "stargazer_control_gene": "vdr",
    "stargazer_genes": [
        "abcb1","cacna1s","cftr","cyp1a1","cyp1a2","cyp1b1","cyp2a6",
        "cyp2a13","cyp2b6","cyp2c8","cyp2c9","cyp2c19","cyp2d6","cyp2e1",
        "cyp2f1","cyp2j2","cyp2r1","cyp2s1","cyp2w1","cyp3a4","cyp3a5",
        "cyp3a7","cyp3a43","cyp4a11","cyp4a22","cyp4b1","cyp4f2",
        "cyp17a1","cyp19a1","cyp26a1","dpyd","g6pd","gstm1","gstp1",
        "ifnl3","nat1","nat2","nudt15","por","ptgis","ryr1",
        "slc15a2","slc22a2","slco1b1","slco1b3","slco2b1","sult1a1",
        "tbxas1","tpmt","ugt1a1","ugt1a4","ugt2b7","ugt2b15",
        "ugt2b17","vkorc1","xpc","2c_cluster","abcg2",
    ],

    # ── Pipeline 4: PyPGx ──
    # (uses ref_fasta, assembly, wes_bed, threads from above)

    # ── PharmCAT Allele-Defining Positions (for novelty checking) ──
    "pharmcat_positions": "/mnt/win_nfs/PGx/pgx_pipeline/tools/pharmcat_positions.vcf.bgz",

    # ── Samples ──
    # Auto-detected from input dir. Override here if needed:
    "sample_overrides": None,  # Set to list of sample IDs or None for auto-detect
}


# ╔══════════════════════════════════════════════════════════════╗
# ║                    LOGGING SETUP                             ║
# ╚══════════════════════════════════════════════════════════════╝

def setup_logging(work_dir):
    """Configure dual logging: file + console"""
    os.makedirs(work_dir, exist_ok=True)
    log_file = os.path.join(
        work_dir, f"pipeline_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"
    )
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        handlers=[
            logging.FileHandler(log_file),
            logging.StreamHandler(sys.stdout),
        ],
    )
    logging.info(f"Log file: {log_file}")
    return log_file


# ╔══════════════════════════════════════════════════════════════╗
# ║                    STATE MANAGEMENT                          ║
# ╚══════════════════════════════════════════════════════════════╝

class PipelineState:
    """
    JSON-backed checkpoint system.
    Tracks completion of every stage so the pipeline can resume
    after interruption without repeating finished work.
    """

    def __init__(self, work_dir):
        self.path = os.path.join(work_dir, "pipeline_state.json")
        self.data = {}
        self._load()

    def _load(self):
        if os.path.exists(self.path):
            with open(self.path, "r") as f:
                self.data = json.load(f)
            logging.info(f"Loaded checkpoint: {self.path}")

    def save(self):
        with open(self.path, "w") as f:
            json.dump(self.data, f, indent=2)

    def is_done(self, stage, sample=None, gene=None):
        key = self._key(stage, sample, gene)
        return self.data.get(key, False)

    def mark_done(self, stage, sample=None, gene=None):
        key = self._key(stage, sample, gene)
        self.data[key] = True
        self.save()

    def _key(self, stage, sample=None, gene=None):
        parts = [stage]
        if sample:
            parts.append(sample)
        if gene:
            parts.append(gene)
        return "::".join(parts)


# ╔══════════════════════════════════════════════════════════════╗
# ║                    SHELL HELPERS                             ║
# ╚══════════════════════════════════════════════════════════════╝

def run_cmd(cmd, desc, allow_fail=False):
    """
    Run a shell command with logging.
    If allow_fail=True, log error but do NOT raise.
    """
    logging.info(f"  ▸ {desc}")
    logging.debug(f"  CMD: {cmd}")

    result = subprocess.run(
        cmd,
        shell=True,
        executable="/bin/bash",
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    if result.returncode != 0:
        msg = f"FAILED: {desc}\n  STDERR: {result.stderr.strip()}"
        if allow_fail:
            logging.warning(f"  ⚠️  {msg}")
            return False
        else:
            logging.error(f"  ❌ {msg}")
            raise RuntimeError(msg)

    return True


def file_ok(path, min_bytes=100):
    """Check file exists and meets minimum size"""
    return os.path.exists(path) and os.path.getsize(path) >= min_bytes


def bam_valid(bam_path):
    """Validate BAM with samtools quickcheck"""
    if not file_ok(bam_path, 1000):
        return False
    result = subprocess.run(
        ["samtools", "quickcheck", "-v", bam_path],
        capture_output=True, text=True,
    )
    return result.returncode == 0


# ╔══════════════════════════════════════════════════════════════╗
# ║                SHARED STEP 1: DETECT SAMPLES                 ║
# ╚══════════════════════════════════════════════════════════════╝

def detect_samples(cfg):
    """
    Find FASTQ pairs in the input directory.
    Returns list of dicts: [{sample_id, r1, r2}, ...]
    """
    logging.info("=" * 65)
    logging.info("SHARED STEP 1 — Sample Detection")
    logging.info("=" * 65)

    fastq_dir = cfg["fastq_dir"]
    if not os.path.isdir(fastq_dir):
        logging.error(f"FASTQ directory not found: {fastq_dir}")
        sys.exit(1)

    # Gather R1 files
    patterns = ["*_R1*.fastq.gz", "*_R1*.fq.gz", "*_1.fastq.gz", "*_1.fq.gz"]
    r1_files = []
    for pat in patterns:
        r1_files.extend(glob.glob(os.path.join(fastq_dir, pat)))
    r1_files = sorted(set(r1_files))

    samples = []
    for r1 in r1_files:
        # Try common R2 naming conventions
        r2 = None
        for old, new in [("_R1", "_R2"), ("_1.fastq", "_2.fastq"), ("_1.fq", "_2.fq")]:
            candidate = r1.replace(old, new)
            if os.path.exists(candidate):
                r2 = candidate
                break

        if r2 and file_ok(r1, 1000) and file_ok(r2, 1000):
            sid = os.path.basename(r1).split("_R1")[0].split("_1.fastq")[0].split("_1.fq")[0]
            samples.append({"sample_id": sid, "r1": r1, "r2": r2})

    # Apply override filter if set
    if cfg.get("sample_overrides"):
        allowed = set(cfg["sample_overrides"])
        samples = [s for s in samples if s["sample_id"] in allowed]

    if not samples:
        logging.error("No valid FASTQ pairs found!")
        sys.exit(1)

    for s in samples:
        logging.info(f"  ✓ {s['sample_id']}")
    logging.info(f"  Total: {len(samples)} samples detected")
    return samples


def detect_bams(cfg):
    """
    Find BAM files in bam_dir.
    Supports two layouts:
      Flat:   bam_dir/SAMPLE.sorted.bam
      Nested: bam_dir/SAMPLE/SAMPLE.sorted.bam  (or any .bam inside subdir)

    Returns dict: {sample_id: bam_path, ...}
    """
    logging.info("=" * 65)
    logging.info("SHARED STEP 1 — Sample Detection (BAM mode)")
    logging.info("=" * 65)

    bam_dir = cfg["bam_dir"]
    if not bam_dir or not os.path.isdir(bam_dir):
        logging.error(f"BAM directory not found: {bam_dir}")
        sys.exit(1)

    samples_bam = {}

    # Strategy 1: Flat directory — *.bam directly in bam_dir
    for bam_path in sorted(glob.glob(os.path.join(bam_dir, "*.bam"))):
        if bam_valid(bam_path):
            fname = os.path.basename(bam_path)
            # Strip common suffixes to get sample ID
            sid = fname.split('_')[0]
            #for suffix in [".sorted.markdup.bam", ".sorted.bam", ".markdup.bam", ".bam"]:
            #    if sid.endswith(suffix):
            #        sid = sid[: -len(suffix)]
            #        break
            samples_bam[sid] = bam_path

    # Strategy 2: Nested subdirectories — bam_dir/SAMPLE/*.bam
    if not samples_bam:
        for subdir in sorted(os.listdir(bam_dir)):
            subdir_path = os.path.join(bam_dir, subdir)
            if not os.path.isdir(subdir_path):
                continue
            for bam_path in sorted(glob.glob(os.path.join(subdir_path, "*.bam"))):
                if bam_valid(bam_path):
                    fname = os.path.basename(bam_path)
                    sid = fname.split('_')[0]
                    #for suffix in [".sorted.markdup.bam", ".sorted.bam", ".markdup.bam", ".bam"]:
                    #    if sid.endswith(suffix):
                    #        sid = sid[: -len(suffix)]
                    #        break
                    samples_bam[sid] = bam_path

    # Apply override filter
    if cfg.get("sample_overrides"):
        allowed = set(cfg["sample_overrides"])
        samples_bam = {k: v for k, v in samples_bam.items() if k in allowed}

    if not samples_bam:
        logging.error(f"No valid BAM files found in: {bam_dir}")
        sys.exit(1)

    for sid, path in sorted(samples_bam.items()):
        logging.info(f"  ✓ {sid}  →  {path}")
    logging.info(f"  Total: {len(samples_bam)} BAMs detected")
    return samples_bam


def detect_vcfs(cfg):
    """
    Find VCF files in vcf_dir.
    Supports flat and nested layouts, .vcf.gz and .vcf files.

    Returns dict: {sample_id: vcf_path, ...}
    """
    logging.info("=" * 65)
    logging.info("SHARED STEP — VCF Detection (pre-called mode)")
    logging.info("=" * 65)

    vcf_dir = cfg["vcf_dir"]
    if not vcf_dir or not os.path.isdir(vcf_dir):
        logging.error(f"VCF directory not found: {vcf_dir}")
        sys.exit(1)

    samples_vcf = {}

    # Flat: vcf_dir/*.vcf.gz or *.vcf
    for pattern in ["*.vcf.gz", "*.vcf"]:
        for vcf_path in sorted(glob.glob(os.path.join(vcf_dir, pattern))):
            if not file_ok(vcf_path, 100):
                continue
            fname = os.path.basename(vcf_path)
            sid = fname.split('_')[0]
            #for suffix in [".vcf.gz", ".vcf"]:
            #    if sid.endswith(suffix):
            #        sid = sid[: -len(suffix)]
            #        break
            samples_vcf[sid] = vcf_path

    # Nested: vcf_dir/SAMPLE/*.vcf.gz
    if not samples_vcf:
        for subdir in sorted(os.listdir(vcf_dir)):
            subdir_path = os.path.join(vcf_dir, subdir)
            if not os.path.isdir(subdir_path):
                continue
            for pattern in ["*.vcf.gz", "*.vcf"]:
                for vcf_path in sorted(glob.glob(os.path.join(subdir_path, pattern))):
                    if file_ok(vcf_path, 100):
                        fname = os.path.basename(vcf_path)
                        sid = fname.split('_')[0]
                        #for suffix in [".vcf.gz", ".vcf"]:
                        #    if sid.endswith(suffix):
                        #        sid = sid[: -len(suffix)]
                        #        break
                        samples_vcf[sid] = vcf_path

    # Apply override filter
    if cfg.get("sample_overrides"):
        allowed = set(cfg["sample_overrides"])
        samples_vcf = {k: v for k, v in samples_vcf.items() if k in allowed}

    if not samples_vcf:
        logging.error(f"No valid VCF files found in: {vcf_dir}")
        sys.exit(1)

    for sid, path in sorted(samples_vcf.items()):
        logging.info(f"  ✓ {sid}  →  {path}")
    logging.info(f"  Total: {len(samples_vcf)} VCFs detected")
    return samples_vcf


# ╔══════════════════════════════════════════════════════════════╗
# ║          SHARED STEP 2: REFERENCE PREPARATION                ║
# ╚══════════════════════════════════════════════════════════════╝

def prepare_reference(cfg, state):
    """
    Index reference genome for BWA + samtools.
    Also create PyPGx custom reference if pypgx is available.
    Returns paths: (standard_ref, pypgx_custom_ref_or_None)
    """
    logging.info("=" * 65)
    logging.info("SHARED STEP 2 — Reference Preparation")
    logging.info("=" * 65)

    ref = cfg["ref_fasta"]
    if not file_ok(ref, 1_000_000):
        logging.error(f"Reference genome not found: {ref}")
        sys.exit(1)

    # samtools faidx
    if not os.path.exists(ref + ".fai"):
        run_cmd(f"samtools faidx {ref}", "samtools faidx")

    # BWA index
    if not os.path.exists(ref + ".bwt"):
        run_cmd(f"bwa index {ref}", "BWA index (may take a while)")

    # Sequence dictionary for GATK / Beagle compatibility
    dict_file = ref.rsplit(".", 1)[0] + ".dict"
    if not os.path.exists(dict_file):
        run_cmd(
            f"samtools dict {ref} -o {dict_file}",
            "samtools dict",
            allow_fail=True,
        )

    # PyPGx custom reference (adds alt contigs for CYP2D6 etc.)
    pypgx_ref = os.path.join(cfg["work_dir"], "hg38_pypgx_custom.fa")
    if not file_ok(pypgx_ref, 1_000_000):
        ok = run_cmd(
            f"pypgx prepare-reference {ref} --output {pypgx_ref}",
            "PyPGx prepare-reference",
            allow_fail=True,
        )
        if ok and file_ok(pypgx_ref, 1_000_000):
            run_cmd(f"samtools faidx {pypgx_ref}", "Index PyPGx ref", allow_fail=True)
            run_cmd(f"bwa index {pypgx_ref}", "BWA index PyPGx ref", allow_fail=True)
        else:
            pypgx_ref = None
    else:
        logging.info("  ✓ PyPGx custom reference already exists")

    logging.info(f"  Standard ref: {ref}")
    logging.info(f"  PyPGx ref:    {pypgx_ref or 'SKIPPED'}")
    return ref, pypgx_ref


# ╔══════════════════════════════════════════════════════════════╗
# ║       SHARED STEP 3: ALIGNMENT (FASTQ → sorted BAM)         ║
# ╚══════════════════════════════════════════════════════════════╝

def align_sample(sample, ref, cfg, state):
    """
    FASTQ → BWA MEM → sort → markdup → index → validated BAM
    Returns path to final BAM or None on failure.
    """
    sid = sample["sample_id"]
    bam_dir = os.path.join(cfg["work_dir"], "bam", sid)
    os.makedirs(bam_dir, exist_ok=True)

    final_bam = os.path.join(bam_dir, f"{sid}.sorted.markdup.bam")
    final_bai = final_bam + ".bai"

    # Resume check
    if state.is_done("align", sid) and bam_valid(final_bam) and os.path.exists(final_bai):
        logging.info(f"  ⏭️  Alignment already done for {sid}")
        return final_bam

    threads = cfg["threads"]
    r1, r2 = sample["r1"], sample["r2"]

    # Intermediate paths
    sorted_bam = os.path.join(bam_dir, f"{sid}.sorted.bam")

    # BWA MEM → samtools sort (pipe, no SAM on disk)
    if not bam_valid(sorted_bam):
        rg = f"@RG\\tID:{sid}\\tSM:{sid}\\tPL:ILLUMINA\\tLB:{sid}"
        cmd = (
            f"bwa mem -t {threads} -K 10000000 "
            f"-R '{rg}' {ref} {r1} {r2} "
            f"| samtools sort -@ {threads} -o {sorted_bam}"
        )
        run_cmd(cmd, f"BWA MEM + sort — {sid}")

        if not bam_valid(sorted_bam):
            logging.error(f"  ❌ Alignment failed for {sid}")
            return None

    # Mark duplicates
    if not bam_valid(final_bam):
        metrics = os.path.join(bam_dir, f"{sid}.markdup_metrics.txt")
        run_cmd(
            f"samtools markdup -@ {threads} -s -f {metrics} {sorted_bam} {final_bam}",
            f"markdup — {sid}",
        )
        if bam_valid(final_bam):
            os.remove(sorted_bam)

    # Index
    if not os.path.exists(final_bai):
        run_cmd(f"samtools index -@ {threads} {final_bam}", f"index — {sid}")

    # Final validation
    if not bam_valid(final_bam):
        logging.error(f"  ❌ Final BAM invalid: {final_bam}")
        return None

    state.mark_done("align", sid)
    logging.info(f"  ✅ Alignment complete: {sid}")
    return final_bam


# ╔══════════════════════════════════════════════════════════════╗
# ║        SHARED STEP 4: VARIANT CALLING (BAM → VCF)           ║
# ╚══════════════════════════════════════════════════════════════╝

def call_variants(sid, bam, ref, cfg, state):
    """
    BAM → bcftools mpileup + call → compressed VCF
    Needed by Beagle+PharmCAT and Stargazer.
    Returns path to VCF.gz or None on failure.
    """
    vcf_dir = os.path.join(cfg["work_dir"], "vcf")
    os.makedirs(vcf_dir, exist_ok=True)

    vcf_gz = os.path.join(vcf_dir, f"{sid}.vcf.gz")

    if state.is_done("varcall", sid) and file_ok(vcf_gz, 1000):
        logging.info(f"  ⏭️  Variant calling already done for {sid}")
        return vcf_gz

    threads = cfg["threads"]
    bed_arg = f"-T {cfg['wes_bed']}" if cfg.get("wes_bed") and file_ok(cfg["wes_bed"]) else ""

    cmd = (
        f"bcftools mpileup -Ou -f {ref} {bed_arg} --threads {threads} {bam} "
        f"| bcftools call -mv -Oz --threads {threads} -o {vcf_gz}"
    )
    run_cmd(cmd, f"Variant calling — {sid}")

    # Index
    run_cmd(f"tabix -p vcf {vcf_gz}", f"tabix — {sid}")

    if not file_ok(vcf_gz, 500):
        logging.error(f"  ❌ VCF generation failed for {sid}")
        return None

    state.mark_done("varcall", sid)
    logging.info(f"  ✅ VCF ready: {sid}")
    return vcf_gz


# ╔══════════════════════════════════════════════════════════════╗
# ║              PIPELINE 1: ALDY                                ║
# ╚══════════════════════════════════════════════════════════════╝

def run_aldy(samples_bam, cfg, state):
    """
    For each sample × gene → aldy genotype → aldy profile
    Collects results into summary CSVs.
    """
    logging.info("=" * 65)
    logging.info("PIPELINE 1 — Aldy (genotype + phenotype from BAM)")
    logging.info("=" * 65)

    gene_list_file = cfg.get("aldy_gene_list")
    if not gene_list_file or not file_ok(gene_list_file, 5):
        logging.warning("  ⚠️  Gene list not found — skipping Aldy")
        return

    # Read gene list
    with open(gene_list_file) as f:
        genes = [line.strip() for line in f if line.strip()]

    if not genes:
        logging.warning("  ⚠️  Gene list is empty — skipping Aldy")
        return

    aldy_dir = os.path.join(cfg["work_dir"], "results", "aldy")
    os.makedirs(aldy_dir, exist_ok=True)
    platform = cfg["platform"]

    for sid, bam in samples_bam.items():
        sample_dir = os.path.join(aldy_dir, sid)
        os.makedirs(sample_dir, exist_ok=True)

        for gene in genes:
            if state.is_done("aldy", sid, gene):
                continue

            # Aldy v4.8: -o is a FILE PREFIX, not a directory
            result_file = os.path.join(sample_dir, f"{gene}.aldy")
            log_file = os.path.join(sample_dir, f"{gene}_aldy_log.txt")

            cmd = (
                f"aldy genotype -p {platform} -g {gene} {bam} "
                f"-o {result_file} "
                f"2>&1 | tee {log_file}"
            )
            ok = run_cmd(cmd, f"Aldy {sid} / {gene}", allow_fail=True)

            # Check if result file was created
            if ok and file_ok(result_file, 10):
                state.mark_done("aldy", sid, gene)
            else:
                logging.warning(f"  ⚠️  Aldy failed for {sid} / {gene}")

    # ── Build summary CSVs ──
    allele_csv = os.path.join(aldy_dir, "Aldy_allele_calls.csv")
    pheno_csv = os.path.join(aldy_dir, "Aldy_phenotypes.csv")

    with open(allele_csv, "w", newline="") as af, open(pheno_csv, "w", newline="") as pf:
        aw = csv.writer(af)
        pw = csv.writer(pf)
        aw.writerow(["Sample_ID", "Gene", "Allele_1", "Allele_2"])
        pw.writerow(["Sample_ID", "Gene", "Phenotype"])

        for sid in samples_bam:
            sample_dir = os.path.join(aldy_dir, sid)
            if not os.path.isdir(sample_dir):
                continue

            # Parse Aldy v4.8 output files (*.aldy)
            for result_file in sorted(glob.glob(os.path.join(sample_dir, "*.aldy"))):
                gene = os.path.basename(result_file).replace(".aldy", "")
                if not file_ok(result_file, 10):
                    continue

                with open(result_file) as rf:
                    content = rf.read()

                # Extract alleles from Aldy output
                match = re.search(
                    r"(\*[0-9A-Z]+[A-Za-z0-9.]*)\s*/\s*(\*[0-9A-Z]+[A-Za-z0-9.]*)",
                    content,
                )
                if match:
                    aw.writerow([sid, gene, match.group(1), match.group(2)])
                else:
                    single = re.search(r"(\*[0-9A-Z]+[A-Za-z0-9]*)", content)
                    if single:
                        aw.writerow([sid, gene, single.group(1), "-"])

            # Phenotypes from logs (Aldy v4.8 uses "CPIC functionality: xxx")
            for log_path in sorted(glob.glob(os.path.join(sample_dir, "*_aldy_log.txt"))):
                gene = os.path.basename(log_path).replace("_aldy_log.txt", "")
                with open(log_path) as lf:
                    for line in lf:
                        if "cpic functionality:" in line.lower():
                            pheno = line.split(":")[-1].strip()
                            if pheno:
                                pw.writerow([sid, gene, pheno])
                            break
                        elif "phenotype" in line.lower():
                            pheno = re.sub(r".*phenotype:\s*", "", line, flags=re.I).strip()
                            if pheno:
                                pw.writerow([sid, gene, pheno])
                            break

    logging.info(f"  ✅ Aldy summary: {allele_csv}")
    logging.info(f"  ✅ Aldy summary: {pheno_csv}")


# ╔══════════════════════════════════════════════════════════════╗
# ║         PIPELINE 2: BEAGLE + PHARMCAT                       ║
# ╚══════════════════════════════════════════════════════════════╝

def run_beagle_pharmcat(samples_vcf, cfg, state):
    """
    VCF → Beagle phasing (chr1-22) → merge → filter PGx → PharmCAT report
    """
    logging.info("=" * 65)
    logging.info("PIPELINE 2 — Beagle + PharmCAT (phasing + clinical report)")
    logging.info("=" * 65)

    beagle_jar = cfg.get("beagle_jar")
    pharmcat_jar = cfg.get("pharmcat_jar")
    pgx_bed = cfg.get("pgx_bed")
    ref_dir = cfg.get("ref_panel_dir")

    # Validate tools exist
    missing = []
    if not beagle_jar or not file_ok(beagle_jar, 1000):
        missing.append(f"Beagle JAR: {beagle_jar}")
    if not pharmcat_jar or not file_ok(pharmcat_jar, 1000):
        missing.append(f"PharmCAT JAR: {pharmcat_jar}")
    if not pgx_bed or not file_ok(pgx_bed, 100):
        missing.append(f"PGx BED: {pgx_bed}")
    if not ref_dir or not os.path.isdir(ref_dir):
        missing.append(f"1000G ref panel dir: {ref_dir}")

    if missing:
        for m in missing:
            logging.warning(f"  ⚠️  Missing: {m}")
        logging.warning("  ⚠️  Skipping Beagle+PharmCAT pipeline")
        return

    beagle_dir = os.path.join(cfg["work_dir"], "results", "beagle_pharmcat")
    os.makedirs(beagle_dir, exist_ok=True)

    for sid, vcf in samples_vcf.items():
        logging.info(f"  ── {sid} ──")

        sample_beagle = os.path.join(beagle_dir, "beagle", sid)
        sample_pharmcat = os.path.join(beagle_dir, "pharmcat", sid)
        os.makedirs(sample_beagle, exist_ok=True)
        os.makedirs(sample_pharmcat, exist_ok=True)

        if state.is_done("pharmcat", sid):
            logging.info(f"  ⏭️  PharmCAT already done for {sid}")
            continue

        # ── Phase each autosome ──
        all_phased = True
        for chrom in range(1, 23):
            phased_out = os.path.join(sample_beagle, f"{sid}.chr{chrom}.phased")
            phased_vcf = phased_out + ".vcf.gz"

            if file_ok(phased_vcf, 100):
                continue

            chr_ref = os.path.join(
                ref_dir,
                f"1kGP_high_coverage_Illumina.chr{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz",
            )
            if not file_ok(chr_ref, 1000):
                logging.warning(f"    ⚠️  Missing ref panel chr{chrom}")
                all_phased = False
                continue

            cmd = (
                f"java -Xmx16g -jar {beagle_jar} "
                f"gt={vcf} ref={chr_ref} chrom=chr{chrom} "
                f"out={phased_out} nthreads={cfg['threads']}"
            )
            ok = run_cmd(cmd, f"Beagle chr{chrom} — {sid}", allow_fail=True)
            if not ok:
                all_phased = False

        if not all_phased:
            logging.warning(f"  ⚠️  Incomplete phasing for {sid} — attempting partial merge")

        # ── Index phased outputs ──
        for f in glob.glob(os.path.join(sample_beagle, f"{sid}.chr*.phased.vcf.gz")):
            tbi = f + ".tbi"
            if not os.path.exists(tbi):
                run_cmd(f"tabix -p vcf {f}", f"tabix phased — {os.path.basename(f)}", allow_fail=True)

        # ── Merge all chromosomes ──
        merged = os.path.join(sample_beagle, f"{sid}_ALLCHR_AUTOSOMES.phased.vcf.gz")
        if not file_ok(merged, 100):
            chrom_files = " ".join(
                os.path.join(sample_beagle, f"{sid}.chr{c}.phased.vcf.gz")
                for c in range(1, 23)
                if file_ok(os.path.join(sample_beagle, f"{sid}.chr{c}.phased.vcf.gz"), 100)
            )
            if not chrom_files.strip():
                logging.error(f"  ❌ No phased files to merge for {sid}")
                continue

            run_cmd(
                f"bcftools concat -Oz {chrom_files} -o {merged}",
                f"bcftools concat — {sid}",
                allow_fail=True,
            )
            run_cmd(f"tabix -p vcf {merged}", f"tabix merged — {sid}", allow_fail=True)

        # ── Filter to PGx regions ──
        # NOTE: The original script had a bug here (missing space).  Fixed below.
        pgx_vcf = os.path.join(sample_beagle, f"{sid}.pgx.vcf.gz")
        if not file_ok(pgx_vcf, 100) and file_ok(merged, 100):
            run_cmd(
                f"bcftools view -R {pgx_bed} -Oz -o {pgx_vcf} {merged}",
                f"Filter PGx regions — {sid}",
                allow_fail=True,
            )

        # ── Run PharmCAT ──
        if file_ok(pgx_vcf, 100):
            cmd = (
                f"java -Xmx16g -jar {pharmcat_jar} "
                f"-vcf {pgx_vcf} "
                f"--matcher --phenotyper --reporter "
                f"--research-mode cyp2d6 "
                f"-o {sample_pharmcat} -v"
            )
            ok = run_cmd(cmd, f"PharmCAT — {sid}", allow_fail=True)
            if ok:
                state.mark_done("pharmcat", sid)
                logging.info(f"  ✅ PharmCAT complete: {sid}")
        else:
            logging.warning(f"  ⚠️  No PGx VCF for PharmCAT — {sid}")

    logging.info("  ✅ Beagle + PharmCAT pipeline finished")


# ╔══════════════════════════════════════════════════════════════╗
# ║              PIPELINE 3: STARGAZER                           ║
# ╚══════════════════════════════════════════════════════════════╝

def run_stargazer(samples_bam, samples_vcf, cfg, state):
    """
    BAM + VCF → GDF (depth normalization) → genotype + plots
    """
    logging.info("=" * 65)
    logging.info("PIPELINE 3 — Stargazer (depth + variant genotyping)")
    logging.info("=" * 65)

    sg_main = cfg.get("stargazer_main")
    if not sg_main or not file_ok(sg_main, 100):
        logging.warning(f"  ⚠️  Stargazer not found: {sg_main} — skipping")
        return

    genes = cfg.get("stargazer_genes", [])
    control = cfg.get("stargazer_control_gene", "vdr")
    assembly = "grc38"

    sg_dir = os.path.join(cfg["work_dir"], "results", "stargazer")
    gdf_dir = os.path.join(sg_dir, "gdf")

    for sid in samples_bam:
        bam = samples_bam[sid]
        vcf = samples_vcf.get(sid)

        if not vcf or not file_ok(vcf, 500):
            logging.warning(f"  ⚠️  No VCF for {sid} — skipping Stargazer")
            continue

        logging.info(f"  ── {sid} ({len(genes)} genes) ──")

        for gene in genes:
            if state.is_done("stargazer", sid, gene):
                continue

            gene_out = os.path.join(sg_dir, sid, gene)
            gene_gdf = os.path.join(gdf_dir, sid, gene)
            os.makedirs(gene_out, exist_ok=True)
            os.makedirs(gene_gdf, exist_ok=True)

            result_file = os.path.join(gene_out, "genotype-calls.tsv")
            if file_ok(result_file, 10):
                state.mark_done("stargazer", sid, gene)
                continue

            # GDF creation
            gdf_path = os.path.join(gene_gdf, f"{gene}.gdf")
            if not file_ok(gdf_path, 10):
                gdf_cmd = (
                    f"python3 {sg_main} -a {assembly} "
                    f"-G {gene}.gdf -c {control} -B {bam} "
                    f"-t {gene} -o {gene_gdf}"
                )
                run_cmd(gdf_cmd, f"GDF {sid}/{gene}", allow_fail=True)

            # Genotyping + plotting
            geno_cmd = (
                f"python3 {sg_main} -a {assembly} "
                f"-o {gene_out} -d ts -t {gene} "
                f"-i {vcf} -c {control} -g {gdf_path} -p"
            )
            run_cmd(geno_cmd, f"Stargazer {sid}/{gene}", allow_fail=True)

            if file_ok(result_file, 10):
                state.mark_done("stargazer", sid, gene)
            else:
                logging.warning(f"    ⚠️  No result: {sid}/{gene}")

    logging.info("  ✅ Stargazer pipeline finished")


# ╔══════════════════════════════════════════════════════════════╗
# ║              PIPELINE 4: PYPGX                               ║
# ╚══════════════════════════════════════════════════════════════╝

def run_pypgx(samples_bam, cfg, pypgx_ref, state, samples_vcf=None):
    """
    PyPGx full workflow for WES data:
      1. prepare-depth-of-coverage (all BAMs → depth.zip, for SV genes only)
      2. compute-control-statistics (VDR control gene → stats.zip)
      3. run-ngs-pipeline per gene per sample

    For genes WITHOUT structural variation (e.g., CYP3A5, CYP2C19):
      → VCF-only mode (no depth/control needed)

    For genes WITH structural variation (e.g., CYP2D6):
      → Full mode with depth + control + --platform Targeted
    """
    logging.info("=" * 65)
    logging.info("PIPELINE 4 — PyPGx (per-gene NGS pipeline)")
    logging.info("=" * 65)

    if not samples_vcf:
        logging.warning("  ⚠️  PyPGx requires VCF input — skipping")
        return

    pypgx_dir = os.path.join(cfg["work_dir"], "results", "pypgx")
    os.makedirs(pypgx_dir, exist_ok=True)

    assembly = cfg.get("assembly", "GRCh38")
    bed_file = cfg.get("wes_bed", "")

    # PyPGx-supported pharmacogenes
    pypgx_genes = [
        "CYP2C19", "CYP2C9", "CYP2D6", "CYP3A4", "CYP3A5",
        "CYP2B6", "CYP4F2", "DPYD", "SLCO1B1", "TPMT",
        "NUDT15", "UGT1A1", "G6PD", "NAT2", "CFTR",
        "VKORC1", "ABCG2", "CYP1A2", "CYP2A6", "CYP2E1",
    ]

    # ── Step 1: Prepare depth-of-coverage (once for all BAMs) ──
    # Only needed for genes with SV (PyPGx handles this internally)
    depth_zip = os.path.join(pypgx_dir, "depth-of-coverage.zip")
    control_zip = os.path.join(pypgx_dir, "control-statistics-VDR.zip")

    if not state.is_done("pypgx_depth") and samples_bam:
        logging.info("  ── Preparing depth-of-coverage for SV genes ──")

        # Create BAM list file
        bam_list = os.path.join(pypgx_dir, "bam_list.txt")
        with open(bam_list, "w") as f:
            for sid in sorted(samples_bam):
                f.write(samples_bam[sid] + "\n")

        bed_arg = f"--bed {bed_file}" if bed_file and file_ok(bed_file) else ""

        cmd = (
            f"pypgx prepare-depth-of-coverage "
            f"{depth_zip} "
            f"{bam_list} "
            f"--assembly {assembly} "
            f"{bed_arg}"
        )
        ok = run_cmd(cmd, "PyPGx prepare-depth-of-coverage", allow_fail=True)
        if ok and file_ok(depth_zip, 100):
            state.mark_done("pypgx_depth")
            logging.info(f"  ✅ Depth-of-coverage: {depth_zip}")
        else:
            logging.warning("  ⚠️  Depth-of-coverage failed — SV genes will use VCF-only mode")
            depth_zip = None

    elif file_ok(depth_zip, 100):
        logging.info("  ⏭️  Depth-of-coverage already prepared")
    else:
        depth_zip = None
   

    # ── Step 2: Compute control statistics (VDR as control gene) ──
    if depth_zip and not state.is_done("pypgx_control") and samples_bam:
        logging.info("  ── Computing control statistics (VDR) ──")

        bam_list = os.path.join(pypgx_dir, "bam_list.txt")
        bed_arg = f"--bed {bed_file}" if bed_file and file_ok(bed_file) else ""

        cmd = (
            f"pypgx compute-control-statistics "
            f"VDR "
            f"{control_zip} "
            f"{bam_list} "
            f"--assembly {assembly} "
            f"{bed_arg}"
        )
        ok = run_cmd(cmd, "PyPGx compute-control-statistics", allow_fail=True)
        if ok and file_ok(control_zip, 100):
            state.mark_done("pypgx_control")
            logging.info(f"  ✅ Control statistics: {control_zip}")
        else:
            logging.warning("  ⚠️  Control statistics failed — SV genes will use VCF-only mode")
            control_zip = None

    elif file_ok(control_zip, 100):
        logging.info("  ⏭️  Control statistics already computed")
    else:
        control_zip = None

    # ── Step 3: Run per-gene genotyping ──
    has_sv_support = depth_zip and control_zip and file_ok(depth_zip) and file_ok(control_zip)
    sample_pypgx = os.path.join(pypgx_dir, sid)
    os.makedirs(sample_pypgx, exist_ok=True)

    for sid, vcf in samples_vcf.items():
        logging.info(f"  ── {sid} ──")

        for gene in pypgx_genes:
            if state.is_done("pypgx", sid, gene):
                continue

            gene_out = os.path.join(pypgx_dir, sid, gene)

            # Build command — add depth/control for full SV support if available
            cmd = (
                f"pypgx run-ngs-pipeline "
                f"{gene} "
                f"{gene_out} "
                f"--variants {vcf} "
                f"--assembly {assembly} "
                f"--force"
            )

            if has_sv_support:
                cmd += (
                    f" --depth-of-coverage {depth_zip}"
                    f" --control-statistics {control_zip}"
                    f" --platform Targeted"
                )

            ok = run_cmd(cmd, f"PyPGx {sid} / {gene}", allow_fail=True)
            if ok:
                state.mark_done("pypgx", sid, gene)
            else:
                logging.warning(f"  ⚠️  PyPGx failed for {sid} / {gene}")

    logging.info(f"  ✅ PyPGx complete. Results: {pypgx_dir}")


# ╔══════════════════════════════════════════════════════════════╗
# ║           CONSENSUS REPORT ACROSS ALL 4 PIPELINES            ║
# ╚══════════════════════════════════════════════════════════════╝

def build_consensus(cfg):
    """
    Scan result directories of all 4 pipelines, collect star-allele calls,
    and produce a single CSV showing per-sample, per-gene concordance.

    Columns:
        Sample, Gene, Aldy, PharmCAT, Stargazer, PyPGx,
        N_Called, N_Concordant, Consensus_Call, Flag
    """
    logging.info("=" * 65)
    logging.info("CONSENSUS — Cross-pipeline concordance report")
    logging.info("=" * 65)

    results_dir = os.path.join(cfg["work_dir"], "results")
    # Structure: calls[sample][gene][pipeline] = "allele_string"
    calls = defaultdict(lambda: defaultdict(dict))

    # ── Collect from Aldy ──
    aldy_csv = os.path.join(results_dir, "aldy", "Aldy_allele_calls.csv")
    if file_ok(aldy_csv, 10):
        with open(aldy_csv) as f:
            reader = csv.DictReader(f)
            for row in reader:
                sid = row["Sample_ID"]
                gene = row["Gene"].upper()
                a1 = row.get("Allele_1", "")
                a2 = row.get("Allele_2", "")
                allele_str = f"{a1}/{a2}" if a2 and a2 != "-" else a1
                calls[sid][gene]["Aldy"] = allele_str

    # ── Collect from Stargazer ──
    sg_base = os.path.join(results_dir, "stargazer")
    if os.path.isdir(sg_base):
        for sample_dir in sorted(glob.glob(os.path.join(sg_base, "*"))):
            if not os.path.isdir(sample_dir):
                continue
            sid = os.path.basename(sample_dir)
            for gene_dir in glob.glob(os.path.join(sample_dir, "*")):
                if not os.path.isdir(gene_dir):
                    continue
                gene = os.path.basename(gene_dir).upper()
                tsv = os.path.join(gene_dir, "genotype-calls.tsv")
                if not file_ok(tsv, 10):
                    continue
                try:
                    with open(tsv) as f:
                        header = f.readline().strip().split("\t")
                        # Find column indices by name
                        h1_idx = header.index("hap1_main") if "hap1_main" in header else 2
                        h2_idx = header.index("hap2_main") if "hap2_main" in header else 3
                        for line in f:
                            cols = line.strip().split("\t")
                            if len(cols) > max(h1_idx, h2_idx):
                                hap1 = cols[h1_idx]
                                hap2 = cols[h2_idx]
                                diplotype = f"{hap1}/{hap2}"
                                calls[sid][gene]["Stargazer"] = diplotype
                            break
                except Exception:
                    pass

    # ── Collect from PharmCAT ──
    pc_base = os.path.join(results_dir, "beagle_pharmcat", "pharmcat")
    if os.path.isdir(pc_base):
        for sample_dir in [d for d in glob.glob(os.path.join(pc_base, "*")) if os.path.isdir(d)]:
            sid = os.path.basename(sample_dir)
            # PharmCAT JSON output
            for json_file in glob.glob(os.path.join(sample_dir, "*.match.json")):
                if not file_ok(json_file, 100):
                    continue
                try:
                    with open(json_file) as jf:
                        data = json.load(jf)
                    for gene_result in data.get("results", []):
                        gene = gene_result.get("gene", "").upper()
                        diplotypes = gene_result.get("diplotypes", [])
                        if diplotypes:
                            calls[sid][gene]["PharmCAT"] = diplotypes[0].get("name", "")
                except (json.JSONDecodeError, KeyError):
                    pass

    # ── Collect from PyPGx ──
    pypgx_dir = os.path.join(results_dir, "pypgx")
    if os.path.isdir(pypgx_dir):
        # PyPGx outputs results.zip or per-gene TSVs depending on version
        for tsv_file in glob.glob(os.path.join(pypgx_dir, "**", "*.tsv"), recursive=True):
            basename = os.path.basename(tsv_file)
            if "genotype" not in basename.lower() and "diplotype" not in basename.lower():
                continue
            try:
                with open(tsv_file) as f:
                    header = f.readline().strip().split("\t")
                    for line in f:
                        cols = line.strip().split("\t")
                        if len(cols) >= 2:
                            # Try to parse sample + gene + diplotype from typical PyPGx output
                            gene = basename.replace(".tsv", "").upper()
                            for i, col in enumerate(cols):
                                if "*" in col and "/" in col:
                                    sid_col = cols[0] if len(cols) > 1 else "UNKNOWN"
                                    calls[sid_col][gene]["PyPGx"] = col
                                    break
            except Exception:
                pass

    # ── Build consensus CSV ──
    pipelines = ["Aldy", "PharmCAT", "Stargazer", "PyPGx"]
    consensus_csv = os.path.join(cfg["work_dir"], "CONSENSUS_REPORT.csv")

    with open(consensus_csv, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "Sample", "Gene",
            "Aldy", "PharmCAT", "Stargazer", "PyPGx",
            "N_Called", "N_Concordant", "Consensus_Call", "Flag",
        ])

        for sid in sorted(calls):
            for gene in sorted(calls[sid]):
                row_calls = {p: calls[sid][gene].get(p, "") for p in pipelines}
                non_empty = [v for v in row_calls.values() if v]
                n_called = len(non_empty)

                # Normalize for comparison (remove spaces, lowercase)
                normalized = [re.sub(r"\s+", "", v).lower() for v in non_empty]
                unique = set(normalized)

                if len(unique) == 1 and n_called >= 2:
                    consensus = non_empty[0]
                    n_concordant = n_called
                    flag = "CONCORDANT"
                elif len(unique) == 0:
                    consensus = ""
                    n_concordant = 0
                    flag = "NO_DATA"
                elif n_called == 1:
                    consensus = non_empty[0]
                    n_concordant = 1
                    flag = "SINGLE_CALLER"
                else:
                    # Majority vote
                    from collections import Counter
                    counts = Counter(normalized)
                    majority_norm, majority_count = counts.most_common(1)[0]
                    if majority_count > 1:
                        # Find original-case version
                        for v in non_empty:
                            if re.sub(r"\s+", "", v).lower() == majority_norm:
                                consensus = v
                                break
                        n_concordant = majority_count
                        flag = "MAJORITY"
                    else:
                        consensus = "REVIEW"
                        n_concordant = 0
                        flag = "DISCORDANT"

                writer.writerow([
                    sid, gene,
                    row_calls["Aldy"], row_calls["PharmCAT"],
                    row_calls["Stargazer"], row_calls["PyPGx"],
                    n_called, n_concordant, consensus, flag,
                ])

    logging.info(f"  ✅ Consensus report: {consensus_csv}")

    # ── Print summary stats ──
    try:
        with open(consensus_csv) as f:
            reader = csv.DictReader(f)
            flags = defaultdict(int)
            for row in reader:
                flags[row["Flag"]] += 1
        logging.info("  ── Summary ──")
        for flag, count in sorted(flags.items()):
            logging.info(f"    {flag}: {count}")
    except Exception:
        pass


# ╔══════════════════════════════════════════════════════════════╗
# ║                    MAIN ORCHESTRATOR                         ║
# ╚══════════════════════════════════════════════════════════════╝

def _collect_all_calls(cfg):
    """
    Scan all four pipeline result directories and collect star-allele calls
    into a nested dict: {sample: {gene: {pipeline: call_string}}}

    This is used by the enhanced consensus builder from pgx_gene_evidence.
    """
    results_dir = os.path.join(cfg["work_dir"], "results")
    calls = defaultdict(lambda: defaultdict(dict))

    # ── Aldy ──
    aldy_csv = os.path.join(results_dir, "aldy", "Aldy_allele_calls.csv")
    if os.path.exists(aldy_csv):
        with open(aldy_csv) as f:
            reader = csv.DictReader(f)
            for row in reader:
                sid = row.get("Sample_ID", "")
                gene = row.get("Gene", "").upper()
                a1 = row.get("Allele_1", "")
                a2 = row.get("Allele_2", "")
                allele_str = f"{a1}/{a2}" if a2 and a2 != "-" else a1
                if sid and gene:
                    calls[sid][gene]["Aldy"] = allele_str

    # ── Stargazer ──
    sg_base = os.path.join(results_dir, "stargazer")
    if os.path.isdir(sg_base):
        for sample_dir in sorted(glob.glob(os.path.join(sg_base, "*"))):
            if not os.path.isdir(sample_dir):
                continue
            sid = os.path.basename(sample_dir)
            for gene_dir in glob.glob(os.path.join(sample_dir, "*")):
                if not os.path.isdir(gene_dir):
                    continue
                gene = os.path.basename(gene_dir).upper()
                tsv = os.path.join(gene_dir, "genotype-calls.tsv")
                if not os.path.exists(tsv):
                    continue
                try:
                    with open(tsv) as f:
                        header = f.readline().strip().split("\t")
                        h1_idx = header.index("hap1_main") if "hap1_main" in header else 2
                        h2_idx = header.index("hap2_main") if "hap2_main" in header else 3
                        for line in f:
                            cols = line.strip().split("\t")
                            if len(cols) > max(h1_idx, h2_idx):
                                calls[sid][gene]["Stargazer"] = f"{cols[h1_idx]}/{cols[h2_idx]}"
                            break
                            break
                except Exception:
                    pass

    # ── PharmCAT ──
    pc_base = os.path.join(results_dir, "beagle_pharmcat", "pharmcat")
    if os.path.isdir(pc_base):
        for sample_dir in [d for d in glob.glob(os.path.join(pc_base, "*")) if os.path.isdir(d)]:
            sid = os.path.basename(sample_dir)
            for json_file in glob.glob(os.path.join(sample_dir, "*.match.json")):
                try:
                    with open(json_file) as jf:
                        data = json.load(jf)
                    for gene_result in data.get("results", []):
                        gene = gene_result.get("gene", "").upper()
                        diplotypes = gene_result.get("diplotypes", [])
                        if diplotypes and gene:
                            calls[sid][gene]["PharmCAT"] = diplotypes[0].get("name", "")
                except (json.JSONDecodeError, KeyError):
                    pass

    # ── PyPGx ──
    pypgx_dir = os.path.join(results_dir, "pypgx")
    if os.path.isdir(pypgx_dir):
        for tsv_file in glob.glob(os.path.join(pypgx_dir, "**", "*.tsv"), recursive=True):
            basename = os.path.basename(tsv_file)
            if "genotype" not in basename.lower() and "diplotype" not in basename.lower():
                continue
            try:
                with open(tsv_file) as f:
                    f.readline()  # skip header
                    for line in f:
                        cols = line.strip().split("\t")
                        if len(cols) >= 2:
                            gene = basename.replace(".tsv", "").upper()
                            for col in cols:
                                if "*" in col and "/" in col:
                                    calls[cols[0]][gene]["PyPGx"] = col
                                    break
            except Exception:
                pass

    return dict(calls)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Unified PGx Consensus Pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Input modes (--input-mode):

  fastq   Start from raw FASTQ reads (default).
          Pipeline: FASTQ → align → BAM → call variants → VCF → 4 pipelines
          Requires: --fastq-dir (or set in CONFIG)

  bam     Start from pre-aligned BAM files. Skips alignment.
          Pipeline: BAM → call variants → VCF → 4 pipelines
          Requires: --bam-dir (or set in CONFIG)

  bam+vcf Start from BAM + VCF. Skips alignment AND variant calling.
          Pipeline: BAM + VCF → 4 pipelines directly
          Requires: --bam-dir AND --vcf-dir (or set in CONFIG)

Examples:
  python3 unified_pgx_pipeline.py                                      # FASTQ mode (default)
  python3 unified_pgx_pipeline.py --input-mode bam --bam-dir /data/bams
  python3 unified_pgx_pipeline.py --input-mode bam+vcf --bam-dir /data/bams --vcf-dir /data/vcfs
  python3 unified_pgx_pipeline.py --input-mode bam --bam-dir /data/bams --only aldy stargazer
  python3 unified_pgx_pipeline.py --consensus-only
""",
    )
    parser.add_argument(
        "--input-mode",
        choices=["fastq", "bam", "bam+vcf"],
        default=None,
        help="Entry point: 'fastq' (raw reads), 'bam' (aligned), or 'bam+vcf' (aligned + called)",
    )
    parser.add_argument(
        "--fastq-dir",
        default=None,
        help="Directory containing paired FASTQ files (overrides CONFIG)",
    )
    parser.add_argument(
        "--bam-dir",
        default=None,
        help="Directory containing pre-aligned BAM files (overrides CONFIG)",
    )
    parser.add_argument(
        "--vcf-dir",
        default=None,
        help="Directory containing pre-called VCF files (overrides CONFIG)",
    )
    parser.add_argument(
        "--skip", nargs="+", default=[],
        choices=["aldy", "beagle", "pharmcat", "stargazer", "pypgx"],
        help="Pipelines to skip",
    )
    parser.add_argument(
        "--only", nargs="+", default=[],
        choices=["aldy", "beagle", "pharmcat", "stargazer", "pypgx"],
        help="Run ONLY these pipelines (overrides --skip)",
    )
    parser.add_argument(
        "--resume", action="store_true",
        help="Resume from last checkpoint (default behavior, flag is informational)",
    )
    parser.add_argument(
        "--consensus-only", action="store_true",
        help="Skip all pipelines; just rebuild the consensus report from existing results",
    )
    return parser.parse_args()


def resolve_input_mode(args, cfg):
    """
    Determine the input mode from CLI args + CONFIG, with smart auto-detection.
    Returns updated cfg with the resolved input_mode.
    """
    # CLI overrides for directories
    if args.fastq_dir:
        cfg["fastq_dir"] = args.fastq_dir
    if args.bam_dir:
        cfg["bam_dir"] = args.bam_dir
    if args.vcf_dir:
        cfg["vcf_dir"] = args.vcf_dir

    # Explicit mode from CLI
    if args.input_mode:
        cfg["input_mode"] = args.input_mode
        return cfg

    # Auto-detect from which directories are set
    has_bam = cfg.get("bam_dir") and os.path.isdir(cfg["bam_dir"])
    has_vcf = cfg.get("vcf_dir") and os.path.isdir(cfg["vcf_dir"])
    has_fastq = cfg.get("fastq_dir") and os.path.isdir(cfg["fastq_dir"])

    if has_bam and has_vcf:
        cfg["input_mode"] = "bam+vcf"
        logging.info("  Auto-detected input mode: bam+vcf (found bam_dir + vcf_dir)")
    elif has_bam:
        cfg["input_mode"] = "bam"
        logging.info("  Auto-detected input mode: bam (found bam_dir)")
    elif has_fastq:
        cfg["input_mode"] = "fastq"
        logging.info("  Auto-detected input mode: fastq (found fastq_dir)")
    else:
        logging.error("No valid input directory found. Set fastq_dir, bam_dir, or vcf_dir.")
        sys.exit(1)

    return cfg


def main():
    args = parse_args()
    cfg = CONFIG
    start = time.time()

    setup_logging(cfg["work_dir"])

    logging.info("╔══════════════════════════════════════════════════════════╗")
    logging.info("║       UNIFIED PGx CONSENSUS PIPELINE                    ║")
    logging.info("║   Aldy · Beagle+PharmCAT · Stargazer · PyPGx           ║")
    logging.info("╚══════════════════════════════════════════════════════════╝")
    logging.info(f"Start:     {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    logging.info(f"Work dir:  {cfg['work_dir']}")

    state = PipelineState(cfg["work_dir"])

    # Determine which pipelines to run
    all_pipes = {"aldy", "beagle", "pharmcat", "stargazer", "pypgx"}
    if args.only:
        enabled = set(args.only)
        # "beagle" and "pharmcat" are coupled
        if "beagle" in enabled or "pharmcat" in enabled:
            enabled.update({"beagle", "pharmcat"})
    else:
        enabled = all_pipes - set(args.skip)

    logging.info(f"Pipelines: {', '.join(sorted(enabled))}")

    if args.consensus_only:
        build_consensus(cfg)
        return

    # Resolve input mode
    cfg = resolve_input_mode(args, cfg)
    mode = cfg["input_mode"]
    logging.info(f"Input mode: {mode}")

    try:
        samples_bam = {}   # sid → bam_path
        samples_vcf = {}   # sid → vcf_path
        ref = cfg["ref_fasta"]
        pypgx_ref = None

        # ════════════════════════════════════════════════════════
        #  MODE: fastq → align → call variants → pipelines
        # ════════════════════════════════════════════════════════
        if mode == "fastq":
            samples = detect_samples(cfg)
            ref, pypgx_ref = prepare_reference(cfg, state)

            logging.info("=" * 65)
            logging.info("SHARED STEP 3 — Alignment (FASTQ → BAM)")
            logging.info("=" * 65)

            for sample in samples:
                sid = sample["sample_id"]
                bam = align_sample(sample, ref, cfg, state)
                if bam:
                    samples_bam[sid] = bam
                else:
                    logging.error(f"  ❌ Skipping {sid} — alignment failed")

            if not samples_bam:
                logging.error("No samples aligned successfully — exiting")
                sys.exit(1)

            logging.info(f"  ✅ {len(samples_bam)}/{len(samples)} samples aligned")

            # Variant calling (if needed)
            need_vcf = bool(enabled & {"beagle", "pharmcat", "stargazer"})
            if need_vcf:
                logging.info("=" * 65)
                logging.info("SHARED STEP 4 — Variant Calling (BAM → VCF)")
                logging.info("=" * 65)

                for sid, bam in samples_bam.items():
                    vcf = call_variants(sid, bam, ref, cfg, state)
                    if vcf:
                        samples_vcf[sid] = vcf

                logging.info(f"  ✅ {len(samples_vcf)}/{len(samples_bam)} VCFs generated")

        # ════════════════════════════════════════════════════════
        #  MODE: bam → call variants → pipelines
        # ════════════════════════════════════════════════════════
        elif mode == "bam":
            samples_bam = detect_bams(cfg)

            # Still need reference for variant calling
            ref, pypgx_ref = prepare_reference(cfg, state)

            # Variant calling (if needed)
            need_vcf = bool(enabled & {"beagle", "pharmcat", "stargazer"})
            if need_vcf:
                logging.info("=" * 65)
                logging.info("SHARED STEP — Variant Calling (BAM → VCF)")
                logging.info("=" * 65)

                for sid, bam in samples_bam.items():
                    vcf = call_variants(sid, bam, ref, cfg, state)
                    if vcf:
                        samples_vcf[sid] = vcf

                logging.info(f"  ✅ {len(samples_vcf)}/{len(samples_bam)} VCFs generated")

        # ════════════════════════════════════════════════════════
        #  MODE: bam+vcf → pipelines directly
        # ════════════════════════════════════════════════════════
        elif mode == "bam+vcf":
            samples_bam = detect_bams(cfg)
            samples_vcf = detect_vcfs(cfg)

            # Warn about sample ID mismatches between BAM and VCF sets
            bam_ids = set(samples_bam.keys())
            vcf_ids = set(samples_vcf.keys())

            shared = bam_ids & vcf_ids
            bam_only = bam_ids - vcf_ids
            vcf_only = vcf_ids - bam_ids

            if shared:
                logging.info(f"  ✅ {len(shared)} samples have both BAM and VCF")
            if bam_only:
                logging.warning(
                    f"  ⚠️  {len(bam_only)} samples have BAM but no VCF: "
                    f"{', '.join(sorted(bam_only))}"
                )
                logging.warning(
                    "      These will run Aldy + PyPGx (BAM-only) "
                    "but NOT Beagle/PharmCAT/Stargazer (need VCF)"
                )
            if vcf_only:
                logging.warning(
                    f"  ⚠️  {len(vcf_only)} samples have VCF but no BAM: "
                    f"{', '.join(sorted(vcf_only))}"
                )

            # PyPGx may still need a prepared reference
            _, pypgx_ref = prepare_reference(cfg, state)

        # ════════════════════════════════════════════════════════
        #  RUN THE FOUR PIPELINES
        # ════════════════════════════════════════════════════════
        pipeline_errors = {}

        if "aldy" in enabled:
            try:
                run_aldy(samples_bam, cfg, state)
            except Exception as e:
                logging.error(f"❌ Aldy pipeline failed: {e}")
                pipeline_errors["Aldy"] = str(e)

        if "beagle" in enabled or "pharmcat" in enabled:
            try:
                run_beagle_pharmcat(samples_vcf, cfg, state)
            except Exception as e:
                logging.error(f"❌ Beagle+PharmCAT pipeline failed: {e}")
                pipeline_errors["Beagle+PharmCAT"] = str(e)

        if "stargazer" in enabled:
            try:
                run_stargazer(samples_bam, samples_vcf, cfg, state)
            except Exception as e:
                logging.error(f"❌ Stargazer pipeline failed: {e}")
                pipeline_errors["Stargazer"] = str(e)

        if "pypgx" in enabled:
            try:
                run_pypgx(samples_bam, cfg, pypgx_ref, state, samples_vcf=samples_vcf)
            except Exception as e:
                logging.error(f"❌ PyPGx pipeline failed: {e}")
                pipeline_errors["PyPGx"] = str(e)

        # ════════════════════════════════════════════════════════
        #  POST-PIPELINE ANALYSIS & REPORTING
        # ════════════════════════════════════════════════════════

        if EVIDENCE_MODULE_AVAILABLE:
            # ── Step A: Record tool versions ──
            logging.info("=" * 65)
            logging.info("POST-PIPELINE — Tool Version Recording")
            logging.info("=" * 65)
            record_tool_versions(cfg["work_dir"])

            # ── Step B: BED file overlap verification ──
            bed_file = cfg.get("wes_bed")
            if bed_file and os.path.exists(bed_file):
                verify_bed_overlap(bed_file, cfg["work_dir"])

            # ── Step C: Per-sample pharmacogene coverage QC ──
            logging.info("=" * 65)
            logging.info("POST-PIPELINE — Per-Sample Pharmacogene Coverage QC")
            logging.info("=" * 65)

            all_coverage = {}
            for sid, bam in samples_bam.items():
                try:
                    cov = compute_pgx_coverage(bam, sid, cfg["work_dir"])
                    all_coverage[sid] = cov
                    low_genes = [g for g, v in cov.items() if v["flag"] != "PASS"]
                    if low_genes:
                        logging.warning(f"  ⚠️  {sid}: low coverage in {', '.join(low_genes)}")
                except Exception as e:
                    logging.warning(f"  ⚠️  Coverage QC failed for {sid}: {e}")

            if all_coverage:
                aggregate_coverage_qc(all_coverage, cfg["work_dir"])

            # ── Step D: Rare variant annotation ──
            logging.info("=" * 65)
            logging.info("POST-PIPELINE — Rare Variant Annotation")
            logging.info("=" * 65)

            for sid, vcf in samples_vcf.items():
                try:
                    annotate_rare_variants(vcf, cfg["work_dir"], sid)
                except Exception as e:
                    logging.warning(f"  ⚠️  Rare variant annotation failed for {sid}: {e}")

            # ── Step E: Enhanced Consensus with phenotype concordance ──
            logging.info("=" * 65)
            logging.info("POST-PIPELINE — Enhanced Consensus Report")
            logging.info("=" * 65)

            # Collect calls from all pipelines (reuse existing build_consensus logic)
            calls = _collect_all_calls(cfg)

            # Flag reference-call defaults
            ref_flags = flag_reference_defaults(calls, all_coverage)
            if ref_flags:
                logging.info(f"  ⚠️  {len(ref_flags)} reference-call defaults flagged")
                for sid, gene, flag in ref_flags:
                    logging.info(f"    {sid} / {gene}: {flag}")

            # Build the enhanced consensus report
            build_enhanced_consensus(calls, cfg["work_dir"])

            # ── Step F: Generate callability report ──
            generate_callability_report(cfg["work_dir"])

        else:
            # Fallback: basic consensus without evidence module
            build_consensus(cfg)

        # ── Final Summary ──
        elapsed = (time.time() - start) / 60
        logging.info("╔══════════════════════════════════════════════════════════╗")
        logging.info("║                 PIPELINE COMPLETE                        ║")
        logging.info("╚══════════════════════════════════════════════════════════╝")
        logging.info(f"  Mode:    {mode}")
        logging.info(f"  Time:    {elapsed:.1f} minutes")
        logging.info(f"  Samples: {len(samples_bam)} BAMs, {len(samples_vcf)} VCFs")

        if pipeline_errors:
            logging.warning("  ── Pipelines with errors ──")
            for name, err in pipeline_errors.items():
                logging.warning(f"    {name}: {err}")
        else:
            logging.info("  All pipelines completed without errors")

        outputs = [
            ("Results", os.path.join(cfg["work_dir"], "results")),
            ("Consensus", os.path.join(cfg["work_dir"], "CONSENSUS_REPORT.csv")),
            ("Concordance Summary", os.path.join(cfg["work_dir"], "CONCORDANCE_SUMMARY.csv")),
            ("Callability", os.path.join(cfg["work_dir"], "WES_CALLABILITY_REPORT.csv")),
            ("Coverage QC", os.path.join(cfg["work_dir"], "coverage_qc", "COVERAGE_MATRIX.csv")),
            ("BED Overlap", os.path.join(cfg["work_dir"], "BED_OVERLAP_REPORT.csv")),
            ("Tool Versions", os.path.join(cfg["work_dir"], "TOOL_VERSIONS.txt")),
        ]
        for label, path in outputs:
            if os.path.exists(path):
                logging.info(f"  {label}: {path}")

    except KeyboardInterrupt:
        logging.warning("\n⚠️  Interrupted — state saved. Re-run to resume.")
        sys.exit(130)
    except Exception as e:
        logging.error(f"❌ Fatal error: {e}")
        logging.exception("Full traceback:")
        sys.exit(1)


if __name__ == "__main__":
    main()
