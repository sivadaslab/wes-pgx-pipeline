#!/usr/bin/env python3
"""
ALDY PARSER FIX — apply to unified_pgx_pipeline.py

Replaces the regex-based parser (which loses compound alleles and second alleles)
with a TSV column reader that captures the full diplotype from Aldy's data rows.

USAGE:
    python3 fix_aldy_parser.py unified_pgx_pipeline.py

This script patches in-place. Creates a .bak backup first.
"""

import re
import sys
import shutil

if len(sys.argv) < 2:
    print("Usage: python3 fix_aldy_parser.py <path_to_unified_pgx_pipeline.py>")
    sys.exit(1)

filepath = sys.argv[1]

# Read the file
with open(filepath) as f:
    content = f.read()

# Backup
shutil.copy(filepath, filepath + ".bak")
print(f"Backup saved to {filepath}.bak")

# ═══ FIX 1: The Aldy CSV writer (around line 662) ═══
# Replace the regex-based parser with a column reader

OLD_PARSER = '''            # Parse Aldy v4.8 output files (*.aldy)
            for result_file in sorted(glob.glob(os.path.join(sample_dir, "*.aldy"))):
                gene = os.path.basename(result_file).replace(".aldy", "")
                if not file_ok(result_file, 10):
                    continue

                with open(result_file) as rf:
                    content = rf.read()

                # Extract alleles from Aldy output
                match = re.search(
                    r"(\\*[0-9A-Z]+[A-Za-z0-9.]*)\\s*/\\s*(\\*[0-9A-Z]+[A-Za-z0-9.]*)",
                    content,
                )
                if match:
                    aw.writerow([sid, gene, match.group(1), match.group(2)])
                else:
                    single = re.search(r"(\\*[0-9A-Z]+[A-Za-z0-9]*)", content)
                    if single:
                        aw.writerow([sid, gene, single.group(1), "-"])'''

NEW_PARSER = '''            # Parse Aldy v4.8 output files (*.aldy)
            # Read from data rows (column 4 = Major = full diplotype)
            # NOT from regex on content, which loses compound alleles
            for result_file in sorted(glob.glob(os.path.join(sample_dir, "*.aldy"))):
                gene = os.path.basename(result_file).replace(".aldy", "")
                if not file_ok(result_file, 10):
                    continue

                diplotype = None
                with open(result_file) as rf:
                    for line in rf:
                        if line.startswith("#"):
                            continue
                        cols = line.strip().split("\\t")
                        # Column 4 (index 3) = Major = full diplotype
                        # e.g., *B+rs2230037/*B+rs2230037
                        # e.g., *5+rs1801160+rs3918290/*9A
                        if len(cols) >= 4 and "*" in cols[3]:
                            diplotype = cols[3].strip()
                            break

                if diplotype and "/" in diplotype:
                    parts = diplotype.split("/")
                    aw.writerow([sid, gene, parts[0].strip(), parts[1].strip()])
                elif diplotype:
                    aw.writerow([sid, gene, diplotype.strip(), "-"])'''

# Try to find and replace
if OLD_PARSER in content:
    content = content.replace(OLD_PARSER, NEW_PARSER)
    print("FIX 1: Replaced Aldy CSV writer parser ✅")
else:
    # Try a more flexible match
    pattern = r'(            # Parse Aldy v4\.8 output files.*?aw\.writerow\(\[sid, gene, single\.group\(1\), "-"\]\))'
    match = re.search(pattern, content, re.DOTALL)
    if match:
        content = content[:match.start()] + NEW_PARSER + content[match.end():]
        print("FIX 1: Replaced Aldy CSV writer parser (flexible match) ✅")
    else:
        print("FIX 1: Could not find Aldy CSV writer parser ❌")
        print("       Apply manually: replace the regex-based .aldy file parser")

# Write back
with open(filepath, "w") as f:
    f.write(content)

print(f"\nPatched: {filepath}")
print("\nNext steps:")
print("  1. Re-run the pipeline (or just the Aldy summary step) to regenerate Aldy_allele_calls.csv")
print("  2. Re-run normalize_consensus.py to rebuild CONSENSUS_REPORT_NORMALIZED.csv")
print("  3. Re-run PGx_All_Figures.R to update all figures")
