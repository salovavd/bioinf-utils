# bioinf-utils

A small collection of Python utilities for working with biological sequence data.

The package includes functions for:

1. Filtering FASTQ files by GC content, sequence length, and quality.
2. Converting multiline FASTA files into single-line format.
3. Extracting protein descriptions from BLAST output.

## Project structure

bioinf-utils/
├── README.md
├── bioinf_utils.py
└── helpers/
    ├── fastq.py
    └── bio_files.py

## Usage

Import the required functions from bioinf_utils.py:

from bioinf_utils import (
    filter_fastq,
    convert_multiline_fasta_to_oneline,
    parse_blast_output
)

## Requirements

Python 3.9+
Standard Python library