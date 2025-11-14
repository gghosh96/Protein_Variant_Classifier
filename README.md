Variant-to-PEFF Pipeline

This pipeline processes a FASTA file containing protein or fusion variants, classifies each variant against canonical protein and gene sequences, and generates a PEFF file with detailed annotations for alternative splicing, SAVs, frameshifts, and other complex events.


Features:

Handles single-gene and fusion variants.

Supports canonical mapping and exon-level classification.

Detects exon skipping, terminal/internal alternate starts/stops, frameshifts, intron retention, exclusive exons, and SAVs.

Automatically resolves overlapping annotations for PEFF export.

Generates PEFF files named after the input FASTA (*.fasta → *.peff).


Requirements:

Python 3.9+

Requires Long-Read Sequences to be aligned to closest gene/genes using our alignment and annotation pipeline using MMSeqs2

Modules:

os

re

time

Note: All core functionality is implemented in utils/peff_utils.py and related helper modules.


Usage
1. Run on a single FASTA

fasta_path = "data/my_variants.fasta"

Execute:

python peff_file_creation_main.py data/my_variants.fasta


The output PEFF file will be automatically written as:

data/my_variants.peff


2. Run on command-line (optional CLI version)

If using the CLI-enabled version:

python peff_file_creation_main.py data/my_variants.fasta


3. Multi-gene or fusion FASTAs

Supports multiple sequences in a single FASTA file.

Automatically groups sequences by gene or fusion (GENE1, GENE1|GENE2).

Each gene/fusion is classified individually; fusion thresholds are applied to detect valid fusion variants.


Output

PEFF file: Each variant is annotated in standard PEFF format.

Canonical variants: >VariantID canonical \PName=... \GName=... \Length=...

Complex variants: detailed VariantComplex and VariantSimple annotations.

SAVs always included; longest terminal alternate start/stop events preserved.

Overlapping exon-skipping events removed if redundant.

Folder Structure:

Protein_Variant_Classifier/
├─ peff_file_creation_main.py
│
├─ utils/
│  ├─ mapping_util.py
│  ├─ sequence_utils.py
│  └─ ucsc_utils.py
│
├─ classification/
│  ├─ classifier.py
│  └─ helper_utils.py
│
├─ peff_file/
│  ├─ peff_entry.py
│  ├─ pipeline.py
│  └─ helper_utils.py
│
└─ README.md

Notes

Input FASTA headers must include the gene name (or fusion) for proper mapping.

Fusion detection uses coverage thresholds (>30% for both proteins) — adjustable in run_pipeline_for_fasta.