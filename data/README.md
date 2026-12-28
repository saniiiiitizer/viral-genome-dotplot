# Input Data

Place the downloaded viral genome FASTA files in this directory before running `main.py` or the genome-based checks in `tests/sanity_checks.py`.

## Required Files

| Filename | Organism | NCBI Accession | Link |
| :--- | :--- | :--- | :--- |
| `NC_001422.1.fasta` | Enterobacteria phage phiX174 | `NC_001422.1` | [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/NC_001422.1) |
| `NC_045512.2.fasta` | Severe acute respiratory syndrome coronavirus 2 (SARS-CoV-2) | `NC_045512.2` | [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/NC_045512.2) |
| `NC_004718.3.fasta` | SARS coronavirus (SARS-CoV) | `NC_004718.3` | [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/NC_004718.3) |

## How to Download

1. Open each NCBI link above.
2. Click **Send to** (top-right) → **Complete Record** → **File**.
3. Set **Format** to **FASTA** and click **Create File**.
4. Rename each downloaded file to match the exact filename in the table above and place it in this `data/` folder.

## Expected Directory Layout

```text
data/
├── README.md
├── NC_001422.1.fasta
├── NC_045512.2.fasta
└── NC_004718.3.fasta
