# Comparative Genomic Analysis of phiX174, SARS-CoV-2, and SARS-CoV Using Alignment-Free Methods

## 1. Introduction & Motivation

Traditional pairwise sequence alignment algorithms (such as Needleman–Wunsch or Smith–Waterman) scale quadratically ($O(nm)$) in time and memory, and they assume genomes are largely collinear. When comparing viral genomes—or scanning for structural rearrangements such as inversions and duplications—alignment-free *k*-mer methods provide a fast, transparent, and assumption-free alternative.

This project implements a modular, local-first Python toolkit to compare three reference viral genomes:
* **phiX174 (`NC_001422.1`)**: A small (~5.4 kb) circular ssDNA bacteriophage used as a self-comparison sanity check and an unrelated negative control.
* **SARS-CoV-2 (`NC_045512.2`)**: The ~29.9 kb positive-sense ssRNA betacoronavirus responsible for COVID-19.
* **SARS-CoV (`NC_004718.3`)**: The ~29.7 kb positive-sense ssRNA betacoronavirus responsible for the 2002–2004 SARS outbreak.

Using exact *k*-mer dot plots, reverse-complement inversion mapping, Chaos Game Representation (CGR), Jaccard similarity, and Mash distance, this analysis characterizes sequence conservation, structural orientation, compositional signatures, and evolutionary divergence without running a full base-by-base alignment.

---

## 2. Methods

### 2.1 Sequence Preprocessing & Edge-Case Handling
Input FASTA files are parsed into uppercase nucleotide strings (`src/io_utils.py`). To prevent spurious matches across sequencing gaps or low-complexity ambiguous runs, any *k*-mer containing characters outside the canonical DNA alphabet $\{A, C, G, T\}$ is excluded from *k*-mer indexing, Jaccard sets, and CGR plotting.

### 2.2 Exact *k*-mer Dot Plots (`src/kmer.py`, `src/plotting.py`)
Rather than computing an $O(nm)$ character-by-character matrix for ~30 kb genomes, `find_matches()` builds a hash-table index (`collections.defaultdict(list)`) mapping every valid *k*-mer in sequence $A$ to its 0-based start positions, then queries every valid *k*-mer from sequence $B$.
* **Time complexity:** $O(n + m + h)$, where $h$ is the number of matching coordinate pairs.
* **Visual interpretation:** Each exact match $(i, j)$ is plotted as a single pixel. Collinear homology appears as a bottom-left to top-right diagonal; off-diagonal lines represent direct repeats.

### 2.3 Reverse-Complement Inversion Detection (`src/kmer.py`)
To detect inverted repeats and structural inversions, the query sequence $B$ is transformed into its reverse complement $\overline{B}$ (`seq[::-1].translate(...)`). Any exact *k*-mer match starting at position $j$ in $\overline{B}$ is mapped back to its original coordinate frame in $B$ using:

$$y = |B| - k - j$$

Forward matches are plotted in **black**, and reverse-complement matches are overlaid in **red** (appearing as top-left to bottom-right anti-diagonals).

### 2.4 Chaos Game Representation (`src/cgr.py`)
CGR maps a one-dimensional DNA sequence into a unit square $[0, 1]^2$ with vertices assigned to nucleotides: $A=(0,0)$, $C=(0,1)$, $G=(1,1)$, and $T=(1,0)$. Starting from the center $(0.5, 0.5)$, each successive base moves the point halfway toward its corresponding corner:

$$(x_t, y_t) = \frac{1}{2}\left((x_{t-1}, y_{t-1}) + \text{corner}(b_t)\right)$$

Because each quadrant recursively subdivides by the preceding nucleotide, point density directly encodes oligonucleotide (dinucleotide, trinucleotide, and higher-order) usage—producing a genomic "fingerprint" unique to each organism.

### 2.5 Jaccard Similarity & Mash Distance (`src/metrics.py`)
Given the sets of unique valid *k*-mers $S_A$ and $S_B$ for two sequences, the **Jaccard similarity** measures exact *k*-mer overlap:

$$J(A, B) = \frac{|S_A \cap S_B|}{|S_A \cup S_B|}$$

Because even a single point mutation disrupts $k$ overlapping *k*-mers, $J$ drops exponentially as $k$ increases. The **Mash distance** corrects for this effect to estimate the per-base mutation rate $d$:

$$d = -\frac{1}{k} \ln\!\left(\frac{2J}{1 + J}\right), \qquad \text{Estimated Identity} \approx 1 - d$$

---

## 3. Results & Discussion

### 3.1 Verification & Controls (`tests/`)
* **20×20 Prototype Matrix:** Confirmed that vectorized NumPy dot-plot grids accurately capture a continuous main diagonal for self-comparison and cleanly break along mutated regions.
* **Synthetic Repeat + Inversion Test:** On a seeded 200 bp random sequence with an inserted 25 bp direct repeat (at position 100) and reverse-complement copy (at position 150), the detector cleanly highlighted the main diagonal (black), the off-diagonal direct repeat (black), and the anti-diagonal inversion (red).
* **Jaccard Controls ($k=11$):**
  * `phiX174 vs. phiX174` (self-check): **1.0000** (100% shared *k*-mers).
  * `SARS-CoV-2 vs. phiX174` (negative control): **~0.0000** (unrelated phage vs. coronavirus; confirms minimal random background overlap at $k=11$).

### 3.2 Effect of Window Size ($k = 7, 11, 15$)

Dot plots across three window sizes highlight the **sensitivity vs. specificity trade-off** on both a compact ~5.4 kb phage genome and ~30 kb betacoronavirus genomes:

| Comparison | `k = 7` | `k = 11` | `k = 15` |
| :--- | :---: | :---: | :---: |
| **phiX174 self-comparison** | 8,772 hits | 5,396 hits | 5,372 hits |
| **SARS-CoV-2 vs. SARS-CoV** | 101,661 hits | 5,404 hits | 2,885 hits |

* **`k = 7` (High sensitivity, heavy noise):** In SARS-CoV-2 vs. SARS-CoV, random background matches balloon to **101,661 hits** across the entire square ($4^7 = 16,384$ possible 7-mers vs. ~30 kb genomes), partially obscuring the main diagonal. Even in the smaller phiX174 self-comparison, `k = 7` introduces **3,376 extra off-diagonal hits** beyond the ~5.4 kb main diagonal.
* **`k = 11` (Optimal signal-to-noise):** Background noise virtually disappears ($4^{11} \approx 4.19 \times 10^6$ possible 11-mers). phiX174 collapses to **5,396 hits** along a razor-sharp diagonal, and SARS-CoV-2 vs. SARS-CoV resolves cleanly into **5,404 hits** forming a continuous collinear diagonal.
* **`k = 15` (High specificity, sparse diagonal):** Random noise is completely eliminated, reducing SARS-CoV-2 vs. SARS-CoV to **2,885 hits** concentrated in the most strongly conserved core segments (such as ORF1ab/replicase and structural boundaries).

### 3.3 Structural Orientation & Inversions (`k = 11`)

* **phiX174 self-comparison:** **5,396 forward matches (black)** form an unbroken main diagonal with only **10 reverse-complement matches (red)** scattered as isolated points—consistent with a compact single-stranded circular phage genome lacking large inverted repeats.
* **SARS-CoV-2 vs. SARS-CoV:** **5,404 forward matches (black)** trace a strong, collinear diagonal from $(0, 0)$ to $(29{,}903,\ 29{,}751)$, confirming preserved gene order (synteny) with **no large-scale inversions**. The **429 reverse-complement matches (red)** are uniformly dispersed single pixels rather than cohesive anti-diagonals, reflecting chance palindromic/reverse-complement 11-mers rather than true structural rearrangements.

### 3.4 Chaos Game Representation (CGR)

* **phiX174 (`NC_001422.1`):** Displays a comparatively uniform scatter across all four nucleotide corners (A, C, G, T) with modest point density due to its ~5.4 kb length.
* **SARS-CoV-2 (`NC_045512.2`) & SARS-CoV (`NC_004718.3`):** Both exhibit highly similar fractal striping and quadrant density—noticeably denser toward the **A/T-rich bottom half** and sparser across **G/C-rich bands**—visually capturing their shared betacoronavirus evolutionary lineage and nucleotide composition bias.

### 3.5 Quantitative Divergence: Jaccard vs. Mash Distance

Comparing **SARS-CoV-2 (`NC_045512.2`)** and **SARS-CoV (`NC_004718.3`)** across $k = 7, 11, 15$:

| $k$ | Jaccard Similarity | Shared / Union *k*-mers | Mash Distance ($d$) | Estimated Identity ($1 - d$) |
| :---: | :---: | :---: | :---: | :---: |
| **7** | 0.6932 (69.32%) | 8,978 / 12,952 | 0.0286 | 97.14% |
| **11** | 0.0903 (9.03%) | 4,886 / 54,131 | 0.1635 | 83.65% |
| **15** | 0.0474 (4.74%) | 2,694 / 56,892 | 0.1602 | 83.98% |

**Key Takeaways:**
* **Why `k = 7` overestimates identity (97.14%):** The entire 7-mer space has only $4^7 = 16,384$ possible words, while each coronavirus genome is ~30 kb long. Because both genomes saturate nearly the same subset of 7-mers by chance (`12,952` unique 7-mers in the union), Jaccard is artificially inflated to **0.6932**, causing Mash to severely underestimate divergence ($d = 0.0286$).
* **Why `k = 11` and `k = 15` converge (~83.65–83.98%):** Once $k$ is large enough to avoid random saturation ($4^{11} \approx 4.19 \times 10^6$), raw Jaccard drops sharply—from **0.0903** at `k = 11` down to **0.0474** at `k = 15`—because each single-nucleotide mismatch disrupts $k$ overlapping *k*-mers. Applying the Mash distance correction compensates for this exponential decay and stabilizes cleanly around **$d \approx 0.160\text{–}0.164$**, recovering **83.65% (`k = 11`) to 83.98% (`k = 15`) estimated nucleotide identity** between SARS-CoV-2 and SARS-CoV.
---

## 4. Limitations & Future Work

* **Exact *k*-mers only:** Single-nucleotide mismatches break matches of length $k$. Adding **spaced seeds** (e.g., `11101110111`) or **minimizer-based sketching** would improve sensitivity for more divergent viruses without sacrificing speed.
* **Full *k*-mer sets vs. MinHash:** This toolkit computes exact Jaccard similarity over full *k*-mer sets, which is fast for ~30 kb viruses. For megabase bacterial or eukaryotic genomes, replacing `get_kmers()` with a bounded **MinHash sketch** would keep memory usage constant.
* **Interactive visualization:** Extending the static Matplotlib plots to interactive HTML (e.g., Plotly) would allow zooming into specific ORFs and hovering over conserved diagonals or candidate inversion breakpoints.

---

## 5. Reproducibility

All figures and quantitative metrics are generated directly by running:

```bash
python main.py
python -m unittest discover -s tests
python -m tests.sanity_checks
python -m tests.prototype_tiny_grid
