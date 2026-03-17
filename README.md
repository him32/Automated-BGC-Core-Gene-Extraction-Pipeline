# antiSMASH-Core-Extractor

A Python-based utility to parse antiSMASH GenBank outputs and specifically extract **Core Biosynthetic Genes** and their protein translations.

## Overview
AntiSMASH generates comprehensive genomic data, but isolating the specific "engine" (the core biosynthetic gene) of a cluster for phylogenetic analysis can be tedious. This script:
- Scans recursive directories for `*region*.gbk` files.
- Identifies `proto_core` regions and their overlapping `CDS`.
- Filters for `biosynthetic` gene kinds.
- Outputs a master CSV and organized FASTA files (Nucleotide and Protein) grouped by BGC type.

## Installation
```bash
git clone [https://github.com/your-username/antiSMASH-Core-Extractor.git](https://github.com/your-username/antiSMASH-Core-Extractor.git)
cd antiSMASH-Core-Extractor
pip install -r requirements.txt
