# FASTA/FASTQ Bioinformatics Processor

This project implements a command-line tool for preprocessing DNA sequencing data. It provides several operations for manipulating FASTA and FASTQ files, with input validation and sequence-processing workflows designed to ensure reliable results.

## Overview

The script reads a FASTA or FASTQ file, validates the input/output formats, applies the operation selected by the user, writes the processed sequences to an output file, and prints a summary to the terminal.

The supported operations are:

- **Reverse complement (`rc`)** – generates the reverse complement of each sequence.
- **Hard trimming (`trim`)** – removes a user-defined number of bases from the left and/or right end of each sequence.
- **Adaptor removal (`adaptor-removal`)** – detects and removes a user-specified adaptor sequence when it occurs at the beginning of a read.

For FASTQ files, the corresponding quality strings are also transformed so that they remain aligned with the processed sequences.

## Workflow

![Overview of the processing workflow](01-overview-workflow.png)

## Features

- Supports `.fasta` and `.fastq` input files.
- Checks that input and output file extensions match.
- Provides three sequence-processing operations through command-line arguments.
- Preserves FASTA/FASTQ output structure.
- Updates FASTQ quality strings during reverse-complementing, trimming, and adaptor removal.
- Reports the number of reads and bases processed, nucleotide composition, and operation-specific statistics.
- Uses only Python standard-library modules (`sys` and `re`); no third-party packages are required.

## Requirements

- Python 3.x
- No external Python dependencies.

## Installation

Clone the repository:

```bash
git clone <YOUR_REPOSITORY_URL>
cd <YOUR_REPOSITORY_NAME>
```

Or download `bioprocessor.py` and place it in your working directory.

## Usage

The general command structure is:

```bash
python3 bioprocessor.py --input <input_file> --output <output_file> --operation <operation>
```

### Required arguments

| Argument | Description |
|---|---|
| `--input` | Input FASTA or FASTQ file |
| `--output` | Output file path; must have the same format extension as the input |
| `--operation` | Operation to perform: `rc`, `trim`, or `adaptor-removal` |

### Optional arguments

| Argument | Used with | Description |
|---|---|---|
| `--trim-left <int>` | `trim` | Number of bases to remove from the beginning of each read (default: `0`) |
| `--trim-right <int>` | `trim` | Number of bases to remove from the end of each read (default: `0`) |
| `--adaptor <sequence>` | `adaptor-removal` | Adaptor sequence to remove from the beginning of each read; accepted characters: `A`, `T`, `G`, `C`, `N` |

### Examples

**1. Reverse complement**

```bash
python3 bioprocessor.py --input reads.fastq --output reads_rc.fastq --operation rc
```

**2. Trim 25 bases from the left and 10 bases from the right**

```bash
python3 bioprocessor.py --input reads.fastq --output reads_trimmed.fastq --operation trim --trim-left 25 --trim-right 10
```

**3. Remove an adaptor sequence**

```bash
python3 bioprocessor.py --input reads.fastq --output reads_clean.fastq --operation adaptor-removal --adaptor ATGATGATTA
```

The examples use FASTQ files, but the same commands can be used with FASTA files by changing the input and output extensions to `.fasta`.

## Processing details

### 1. Reverse complement

The script uses a base-pairing dictionary (`A ↔ T`, `C ↔ G`, `N ↔ N`) to generate the reverse complement. For FASTQ records, the quality string is reversed as well.

![Reverse-complement processing pipeline](03-reverse-complement-pipeline.png)

### 2. Hard trimming

The `--trim-left` and `--trim-right` parameters define how many bases are removed from each end. The same positions are removed from the FASTQ quality string. The terminal summary reports base composition before and after trimming.

![Trimming processing pipeline](04-trimming-pipeline.png)

### 3. Adaptor removal

The script checks whether each read starts with the adaptor sequence provided through `--adaptor`. If a match is found, the adaptor is removed. For FASTQ files, the corresponding quality characters are removed too.

Adaptor sequences are converted to uppercase before processing and must contain only `A`, `T`, `G`, `C`, or `N`.

## Input validation and error handling

The script checks that:

- Both input and output files use `.fasta` or `.fastq` extensions.
- Input and output formats match.
- The output file can be opened for writing.
- A supported operation has been selected.
- An adaptor sequence contains only valid DNA characters.
- Trimming parameters are integers.

If a validation or runtime error is detected, the script prints an explanatory message and exits with a non-zero status.

![Input and output format validation](02-format-validation.png)

## Project structure

```text
.
├── bioprocessor.py
├── README.md
└── assets/
    ├── 01-overview-workflow.png
    ├── 02-format-validation.png
    ├── 03-reverse-complement-pipeline.png
    └── 04-trimming-pipeline.png
```
## Project context

This project was developed as an academic assignment for the *Programming in Bioinformatics* course at the Universitat Autònoma de Barcelona (UAB). The following diagrams provide a visual representation of the bioinformatics workflows, processing pipelines and validation procedures developed as part of this project.
