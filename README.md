# viral-genome-dotplot

A lightweight, local-first Python toolkit for alignment-free viral genome comparison. Compares **phiX174** (`NC_001422.1`), **SARS-CoV-2** (`NC_045512.2`), and **SARS-CoV** (`NC_004718.3`) using exact *k*-mer dot plots, reverse-complement inversion detection, Chaos Game Representation (CGR), Jaccard similarity, and Mash distance.

## Key Findings

* **Window size (`k`) trade-off (`k=7` vs. `k=11` vs. `k=15`):**
  * `k=7` yields high sensitivity but heavy random background noise across ~30 kb coronavirus genomes.
  * `k=11` provides the clearest signal-to-noise ratio, revealing conserved syntenic diagonals between SARS-CoV-2 and SARS-CoV.
  * `k=15` strips away almost all noise, leaving only tightly conserved core regions.
* **Why Jaccard drops rapidly as `k` increases:** Because even a single nucleotide substitution disrupts *k* overlapping *k*-mers, exact *k*-mer overlap decays exponentially with `k`, making raw Jaccard similarity look deceptively low for divergent genomes.
* **Recovering true nucleotide identity with Mash distance:** Transforming Jaccard similarity via $d = -\frac{1}{k}\ln\!\left(\frac{2J}{1+J}\right)$ accounts for the exponential decay and recovers **~83.6–84.0% estimated nucleotide identity** between SARS-CoV-2 and SARS-CoV.

## How to Read the Dot Plots

* **Main diagonal (bottom-left to top-right, black):** Conserved, collinear sequence in the same orientation.
* **Off-diagonal lines (black):** Direct repeats or duplicated regions.
* **Anti-diagonals (top-left to bottom-right, red):** Reverse-complement matches indicating potential inversions or palindromic hairpins.

## Results Gallery

| SARS-CoV-2 vs. SARS-CoV (`k=11`) | Effect of Window Size `k` (`7, 11, 15`) |
| :---: | :---: |
| ![SARS-CoV-2 vs SARS-CoV](results/dotplots/sars2_vs_sars1_k11.png) | ![k comparison](results/dotplots/sars2_vs_sars1_k7_11_15.png) |

| Inversion Detection (`k=11`) | Chaos Game Representation (SARS-CoV-2) |
| :---: | :---: |
| ![Inversions](results/dotplots/sars2_vs_sars1_inversions_k11.png) | ![CGR](results/cgr/cgr_sars2.png) |

## Repository Structure

* `src/` — Modular core library (`io_utils.py`, `kmer.py`, `metrics.py`, `cgr.py`, `plotting.py`)
* `main.py` — Single CLI entry point for running the viral comparisons
* `tests/` — Unit tests (`test_core.py`), synthetic repeat/inversion & control checks (`sanity_checks.py`), and the 20×20 grid prototype (`prototype_tiny_grid.py`)
* `data/` — Place downloaded NCBI FASTA files here
* `results/` — Saved high-resolution dot plots (`dotplots/`) and CGR fractals (`cgr/`)
* `notebooks/` — Optional standalone/Colab notebook

## Installation & Usage

### Local (Recommended)
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# Place NC_001422.1.fasta, NC_045512.2.fasta, and NC_004718.3.fasta in data/
python main.py

# Run unit tests & sanity checks
python -m unittest discover -s tests
python -m tests.sanity_checks
