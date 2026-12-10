# FASTA-Analysis-Pipeline

A small, reproducible **Bioinformatics analysis pipeline in Python 3**. One command runs four chained
steps on a DNA FASTA file, and every intermediate file is kept so each step can be inspected.

```
python run_pipeline.py
```

*Level 3 project – Integrated M.Tech (AI & Bioinformatics), VIT Bhopal.*

## What the pipeline does

```
data/public_sequences.fasta
   │  Step 1  clean & validate          (upper-case, fix/remove odd characters, drop short records)
   ▼
results/01_cleaned.fasta  +  results/01_cleaning_log.txt
   │  Step 2  composition               (length, GC %, A / T / G / C / N counts)
   ▼
results/02_composition.csv
   │  Step 3  sliding-window GC %       (reads 01_cleaned.fasta)
   ▼
results/03_gc_windows.csv
   │  Step 4  summary report            (reads 01, 02 and 03)
   ▼
results/04_summary.txt
```

Each step **reads the file written by the previous step** (not shared variables in memory), so the files in
`results/` really are the chain of intermediate results.

## How the brief is met

| Requirement | How |
|---|---|
| Steps chained with intermediate files kept | Five files in `results/`, numbered `01_`–`04_` in running order; nothing is deleted. |
| Parameters at the top, not scattered | The `PARAMETERS` block at the top of `run_pipeline.py` is the only place settings live (input file, output folder, window size/step, minimum length, ambiguity handling, rounding). |
| Reproducible from a clean checkout | Only the Python standard library is used, the input data is in the repo, no timestamps or random numbers are written, and the summary records the input file's SHA-256. Two runs give byte-identical files (checked by an automated test). |
| Runs from one command | `python run_pipeline.py` |

## Requirements

* Python 3.8 or newer (`python --version`). **No packages to install.**

## Run it (from a clean checkout)

```
git clone https://github.com/<your-username>/FASTA-Analysis-Pipeline.git
cd FASTA-Analysis-Pipeline
python run_pipeline.py
```

(Use `python3` if `python` is not found.) To analyze another FASTA file:

```
python run_pipeline.py --input path/to/other.fasta
```

To change settings (for example the window size), edit the block at the top of `run_pipeline.py` and run again.

Run the automated tests (end-to-end run in a fresh copy, reproducibility check, error handling):

```
python -m unittest discover -s tests -v
```

## Parameters (top of `run_pipeline.py`)

| Name | Default | Meaning |
|---|---|---|
| `INPUT_FASTA` | `data/public_sequences.fasta` | FASTA file to analyze |
| `OUTPUT_DIR` | `results` | Folder for all intermediate and final files |
| `MIN_SEQ_LENGTH` | `1` | Step 1 drops sequences shorter than this |
| `AMBIGUOUS_TO_N` | `True` | Step 1 turns IUPAC codes (R, Y, K …) into `N` |
| `FASTA_LINE_WIDTH` | `60` | Line length in the cleaned FASTA |
| `WINDOW_SIZE` | `1000` | Step 3 window length (bases) |
| `WINDOW_STEP` | `500` | Step 3 window shift (bases) |
| `GC_DECIMALS` | `2` | Rounding of GC percentages |

## Method notes and decisions

* **GC content (%) = (G + C) / length × 100**, where length includes `N` bases. (Some tools leave `N` out of the denominator; I kept the simple textbook formula.)
* **Step 1 decisions:** letters are upper-cased; `U` is read as `T`; IUPAC ambiguity codes become `N` (switchable); any other character is removed and logged; sequences shorter than `MIN_SEQ_LENGTH` are dropped and logged.
* **Windows:** positions are 1-based and inclusive. Only full windows are used, so a short tail at the end of a sequence is not scored separately. A sequence not longer than `WINDOW_SIZE` gets one window covering all of it.
* **Errors:** a missing, empty, binary or non-FASTA input, or an impossible parameter, stops the pipeline with a `PIPELINE ERROR:` message and exit code 1.

## Dataset

| Item | Value |
|---|---|
| Organism | *Homo sapiens* |
| Sequence | Mitochondrial DNA, revised Cambridge Reference Sequence (rCRS) |
| Accession | NC_012920.1 (NCBI RefSeq) |
| Size | 16,569 bp |

**Provenance note (please read):** the environment where this was developed could not connect to NCBI, so
`data/public_sequences.fasta` is **not a direct NCBI download**. It is the rCRS sequence from `hs37d5.MT.fa` inside the
public PyPI package `mitywgs` 2.0.1, which documents that contig as NC_012920.1. It was checked to be exactly
16,569 bp with a single `N` at position 3107 (the rCRS spacer). To use the original NCBI file instead, download it and
overwrite the data file, then re-run:

```
curl -o data/public_sequences.fasta "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_012920.1&rettype=fasta&retmode=text"
python run_pipeline.py
```

(Or in a browser: <https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1> → Send to → Complete Record → File → FASTA.)
The numbers should be the same; the sequence ID will change from `MT` to `NC_012920.1`.

`examples/demo_multi_sequence.fasta` holds three **synthetic** (made-up) short sequences, used only to test
multi-sequence input. It is not biological data. Try: `python run_pipeline.py --input examples/demo_multi_sequence.fasta`
(this overwrites `results/`; re-run the default command afterwards to restore the committed results).

## Actual output

Terminal output of `python run_pipeline.py` on the included dataset:

```
Input: data/public_sequences.fasta
Output folder: results/

[1/4] Clean & validate  : 1 read, 1 kept   -> results/01_cleaned.fasta
[2/4] Composition       : 1 sequence(s)          -> results/02_composition.csv
[3/4] Sliding windows   : 32 window(s)            -> results/03_gc_windows.csv
[4/4] Summary report    :                              -> results/04_summary.txt

FASTA ANALYSIS PIPELINE - SUMMARY
========================================
Input file      : data/public_sequences.fasta
Input SHA-256   : debda9a9117937c79bd2dec0a9554b0bf557d527296fe937a98a10cc8094ac45
Sequences       : 1

Parameters used
  MIN_SEQ_LENGTH  = 1
  AMBIGUOUS_TO_N  = True
  WINDOW_SIZE     = 1000
  WINDOW_STEP     = 500

Sequence MT
  Length                : 16569 bp
  Overall GC content    : 44.36 %
  Composition           : A=5124  T=4094  G=2169  C=5181  N=1
  Windows analyzed      : 32
  Highest-GC window     : 3001-4000 (47.70 %)
  Lowest-GC window      : 10001-11000 (39.30 %)
  Positions of N (1-based): 3107

Pipeline finished successfully.
```

`results/02_composition.csv`:

```
Sequence ID,Length,GC Content (%),A,T,G,C,N
MT,16569,44.36,5124,4094,2169,5181,1
```

The files in `results/` are committed on purpose, so a reviewer can see the output without running anything.

## Repository layout

```
FASTA-Analysis-Pipeline/
├── run_pipeline.py              # the pipeline (parameters at the top)
├── data/public_sequences.fasta  # input dataset
├── results/                     # intermediate + final files (01_ … 04_)
├── examples/demo_multi_sequence.fasta   # synthetic test data
├── tests/test_pipeline.py       # automated tests
├── requirements.txt             # no third-party dependencies
├── PROMPT.txt                   # development prompt / assignment brief
└── README.md
```

## Possible extensions

GC-skew windows, reverse complement, ORF finding, plots of the window GC values.
