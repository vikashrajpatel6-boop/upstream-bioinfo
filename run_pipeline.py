#!/usr/bin/env python3
"""
FASTA Analysis Pipeline
=======================
ONE command runs the whole analysis, start to finish:

    python run_pipeline.py

The pipeline has four steps. Each step reads the file made by the step before it
and writes its own file, and ALL intermediate files are kept in the results folder:

    data/public_sequences.fasta
        |  Step 1  clean & validate
        v
    results/01_cleaned.fasta        (+ results/01_cleaning_log.txt)
        |  Step 2  length, GC %, base counts
        v
    results/02_composition.csv
        |  Step 3  GC % in sliding windows (reads 01_cleaned.fasta again)
        v
    results/03_gc_windows.csv
        |  Step 4  summary report (reads 01, 02 and 03)
        v
    results/04_summary.txt

Only the Python 3 standard library is used. No timestamps are written, so running
the pipeline twice gives byte-identical files (reproducible).
"""

# =============================================================================
# PARAMETERS  -- change settings HERE only. Nothing below is hard-coded.
# =============================================================================
INPUT_FASTA = "data/public_sequences.fasta"   # FASTA file to analyze
OUTPUT_DIR = "results"                        # all intermediate + final files go here

MIN_SEQ_LENGTH = 1          # Step 1: drop sequences shorter than this (bases)
AMBIGUOUS_TO_N = True       # Step 1: turn IUPAC codes (R, Y, K, ...) into N
FASTA_LINE_WIDTH = 60       # Step 1: characters per line in the cleaned FASTA

WINDOW_SIZE = 1000          # Step 3: sliding window length (bases)
WINDOW_STEP = 500           # Step 3: how far the window moves each time (bases)

GC_DECIMALS = 2             # rounding of GC percentages
# =============================================================================

import argparse
import csv
import hashlib
import os
import sys

# File names are built from the output folder, in one place.
CLEANED_FASTA = os.path.join(OUTPUT_DIR, "01_cleaned.fasta")
CLEANING_LOG = os.path.join(OUTPUT_DIR, "01_cleaning_log.txt")
COMPOSITION_CSV = os.path.join(OUTPUT_DIR, "02_composition.csv")
WINDOWS_CSV = os.path.join(OUTPUT_DIR, "03_gc_windows.csv")
SUMMARY_TXT = os.path.join(OUTPUT_DIR, "04_summary.txt")

VALID_BASES = set("ACGTN")
IUPAC_AMBIGUOUS = set("RYKMSWBDHV")   # valid DNA codes meaning "one of several bases"


class PipelineError(Exception):
    """A problem the user should be told about (bad file, bad parameter...)."""


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
def check_parameters():
    """Stop early with a clear message if a parameter makes no sense."""
    if MIN_SEQ_LENGTH < 0:
        raise PipelineError("MIN_SEQ_LENGTH must be 0 or more.")
    if FASTA_LINE_WIDTH < 1:
        raise PipelineError("FASTA_LINE_WIDTH must be at least 1.")
    if WINDOW_SIZE < 1 or WINDOW_STEP < 1:
        raise PipelineError("WINDOW_SIZE and WINDOW_STEP must be at least 1.")


def read_fasta(path):
    """Read a FASTA file -> list of (id, description, sequence). Raises PipelineError."""
    if not os.path.isfile(path):
        raise PipelineError(f"Input file not found: '{path}'")
    if os.path.getsize(path) == 0:
        raise PipelineError(f"Input file is empty: '{path}'")

    records, seq_id, desc, parts = [], None, "", []
    try:
        with open(path, "r", encoding="utf-8-sig") as handle:
            for number, raw in enumerate(handle, start=1):
                line = raw.strip()
                if not line or line.startswith(";"):
                    continue
                if line.startswith(">"):
                    if seq_id is not None:
                        records.append((seq_id, desc, "".join(parts)))
                    header = line[1:].strip()
                    if not header:
                        raise PipelineError(f"{path}, line {number}: header has no ID.")
                    pieces = header.split(None, 1)
                    seq_id, desc, parts = pieces[0], (pieces[1] if len(pieces) > 1 else ""), []
                else:
                    if seq_id is None:
                        raise PipelineError(
                            f"{path}, line {number}: sequence before any '>' header "
                            "(not a FASTA file).")
                    parts.append("".join(line.split()))
            if seq_id is not None:
                records.append((seq_id, desc, "".join(parts)))
    except UnicodeDecodeError:
        raise PipelineError(f"'{path}' is not a plain-text file.")
    except OSError as error:
        raise PipelineError(f"Could not read '{path}': {error}")

    if not records:
        raise PipelineError(f"No FASTA records found in '{path}'.")
    return records


def gc_percent(sequence):
    """GC % = (G + C) / length * 100  (0 for an empty sequence)."""
    if not sequence:
        return 0.0
    return (sequence.count("G") + sequence.count("C")) / len(sequence) * 100


def write_fasta(path, records, width):
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for seq_id, desc, seq in records:
            handle.write(f">{seq_id} {desc}".rstrip() + "\n")
            for i in range(0, len(seq), width):
                handle.write(seq[i:i + width] + "\n")


def write_csv(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def read_csv(path):
    if not os.path.isfile(path):
        raise PipelineError(f"Expected file from an earlier step is missing: '{path}'")
    with open(path, "r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def sha256_of(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(65536), b""):
            digest.update(block)
    return digest.hexdigest()


# -----------------------------------------------------------------------------
# Step 1: clean and validate
# -----------------------------------------------------------------------------
def step1_clean(input_path):
    """Upper-case, tidy and validate sequences -> 01_cleaned.fasta + 01_cleaning_log.txt."""
    records = read_fasta(input_path)
    cleaned, log = [], []
    log.append(f"Input file: {input_path}")
    log.append(f"Records read: {len(records)}")

    for seq_id, desc, seq in records:
        seq = seq.upper()
        changed = 0
        unknown = 0
        out = []
        for ch in seq:
            if ch in VALID_BASES:
                out.append(ch)
            elif ch in IUPAC_AMBIGUOUS and AMBIGUOUS_TO_N:
                out.append("N")
                changed += 1
            elif ch == "U":                      # RNA letter: treat as T
                out.append("T")
                changed += 1
            else:                                # anything else cannot be DNA: remove
                unknown += 1
        seq = "".join(out)

        if changed:
            log.append(f"{seq_id}: {changed} ambiguous/RNA character(s) converted to N/T.")
        if unknown:
            log.append(f"{seq_id}: {unknown} invalid character(s) removed.")
        if len(seq) < MIN_SEQ_LENGTH or len(seq) == 0:
            log.append(f"{seq_id}: DROPPED (length {len(seq)} < MIN_SEQ_LENGTH {MIN_SEQ_LENGTH}).")
            continue
        cleaned.append((seq_id, desc, seq))

    if not cleaned:
        raise PipelineError("No sequences left after cleaning (check MIN_SEQ_LENGTH).")

    log.append(f"Records kept: {len(cleaned)}")
    write_fasta(CLEANED_FASTA, cleaned, FASTA_LINE_WIDTH)
    with open(CLEANING_LOG, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(log) + "\n")
    return len(records), len(cleaned)


# -----------------------------------------------------------------------------
# Step 2: composition
# -----------------------------------------------------------------------------
def step2_composition():
    """Read 01_cleaned.fasta -> 02_composition.csv (length, GC %, A, T, G, C, N)."""
    rows = []
    for seq_id, _desc, seq in read_fasta(CLEANED_FASTA):
        rows.append([seq_id, len(seq), f"{gc_percent(seq):.{GC_DECIMALS}f}",
                     seq.count("A"), seq.count("T"), seq.count("G"),
                     seq.count("C"), seq.count("N")])
    write_csv(COMPOSITION_CSV,
              ["Sequence ID", "Length", "GC Content (%)", "A", "T", "G", "C", "N"], rows)
    return len(rows)


# -----------------------------------------------------------------------------
# Step 3: sliding-window GC
# -----------------------------------------------------------------------------
def step3_windows():
    """Read 01_cleaned.fasta -> 03_gc_windows.csv (GC % of each window)."""
    rows = []
    for seq_id, _desc, seq in read_fasta(CLEANED_FASTA):
        if len(seq) <= WINDOW_SIZE:               # short sequence: one window = whole thing
            starts = [0]
        else:
            starts = list(range(0, len(seq) - WINDOW_SIZE + 1, WINDOW_STEP))
        for start in starts:
            window = seq[start:start + WINDOW_SIZE]
            rows.append([seq_id, start + 1, start + len(window),   # 1-based, inclusive
                         f"{gc_percent(window):.{GC_DECIMALS}f}"])
    write_csv(WINDOWS_CSV, ["Sequence ID", "Start", "End", "GC Content (%)"], rows)
    return len(rows)


# -----------------------------------------------------------------------------
# Step 4: summary report
# -----------------------------------------------------------------------------
def step4_summary(input_path):
    """Read 01, 02 and 03 -> 04_summary.txt (human-readable report)."""
    composition = read_csv(COMPOSITION_CSV)
    windows = read_csv(WINDOWS_CSV)
    cleaned = {seq_id: seq for seq_id, _d, seq in read_fasta(CLEANED_FASTA)}

    lines = []
    lines.append("FASTA ANALYSIS PIPELINE - SUMMARY")
    lines.append("=" * 40)
    lines.append(f"Input file      : {input_path}")
    lines.append(f"Input SHA-256   : {sha256_of(input_path)}")
    lines.append(f"Sequences       : {len(composition)}")
    lines.append("")
    lines.append("Parameters used")
    lines.append(f"  MIN_SEQ_LENGTH  = {MIN_SEQ_LENGTH}")
    lines.append(f"  AMBIGUOUS_TO_N  = {AMBIGUOUS_TO_N}")
    lines.append(f"  WINDOW_SIZE     = {WINDOW_SIZE}")
    lines.append(f"  WINDOW_STEP     = {WINDOW_STEP}")
    lines.append("")

    for row in composition:
        seq_id = row["Sequence ID"]
        own = [w for w in windows if w["Sequence ID"] == seq_id]
        highest = max(own, key=lambda w: float(w["GC Content (%)"]))
        lowest = min(own, key=lambda w: float(w["GC Content (%)"]))
        n_positions = [i + 1 for i, ch in enumerate(cleaned[seq_id]) if ch == "N"]
        shown = ", ".join(map(str, n_positions[:10])) or "none"
        if len(n_positions) > 10:
            shown += f", ... ({len(n_positions)} in total)"

        lines.append(f"Sequence {seq_id}")
        lines.append(f"  Length                : {row['Length']} bp")
        lines.append(f"  Overall GC content    : {row['GC Content (%)']} %")
        lines.append(f"  Composition           : A={row['A']}  T={row['T']}  "
                     f"G={row['G']}  C={row['C']}  N={row['N']}")
        lines.append(f"  Windows analyzed      : {len(own)}")
        lines.append(f"  Highest-GC window     : {highest['Start']}-{highest['End']} "
                     f"({highest['GC Content (%)']} %)")
        lines.append(f"  Lowest-GC window      : {lowest['Start']}-{lowest['End']} "
                     f"({lowest['GC Content (%)']} %)")
        lines.append(f"  Positions of N (1-based): {shown}")
        lines.append("")

    with open(SUMMARY_TXT, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines))
    return "\n".join(lines)


# -----------------------------------------------------------------------------
# Run everything
# -----------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Run the FASTA analysis pipeline.")
    parser.add_argument("--input", default=INPUT_FASTA,
                        help=f"FASTA file to analyze (default: {INPUT_FASTA})")
    args = parser.parse_args()

    try:
        check_parameters()
        os.makedirs(OUTPUT_DIR, exist_ok=True)

        print(f"Input: {args.input}\nOutput folder: {OUTPUT_DIR}/\n")
        read_count, kept = step1_clean(args.input)
        print(f"[1/4] Clean & validate  : {read_count} read, {kept} kept   -> {CLEANED_FASTA}")
        count = step2_composition()
        print(f"[2/4] Composition       : {count} sequence(s)          -> {COMPOSITION_CSV}")
        count = step3_windows()
        print(f"[3/4] Sliding windows   : {count} window(s)            -> {WINDOWS_CSV}")
        report = step4_summary(args.input)
        print(f"[4/4] Summary report    :                              -> {SUMMARY_TXT}\n")
        print(report)
        print("Pipeline finished successfully.")
    except PipelineError as error:
        print(f"PIPELINE ERROR: {error}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
