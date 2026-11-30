# EBOV — figure analysis scripts

Methods for each figure panel: rRNA SHAPE quality, genome- and
transcriptome-wide structure, plus/minus correspondence, evolutionary
constraint, and targeted-disruption assays.

Clone **this directory**. Scripts live under `panels/` and `lib/`. They read
tables from `data/` (or `--data-dir`) and write to `outputs/`. **Input tables
are not shipped.** Place your own files using the names and columns in
`INPUTS.md`, then run the matching command.

## Installation

The wrapper is pure Python. The analysis scripts need R, a Python scientific
stack, and VARNA when drawing structure cartoons.

1. Clone this repository and enter it:

   ```bash
   git clone <this-repository>
   cd <this-repository>
   python3 -m pip install -r requirements.txt
   ```
2. Make `EBOV` executable (it already has a shebang):

   ```bash
   chmod +x EBOV
   ```
3. Verify the wrapper loads:

   ```bash
   ./EBOV --version
   ./EBOV list
   ```
4. Install the underlying analysis environments:

   - **R**: `ggplot2`, `readr`, `dplyr`, `cowplot`, `ggtext`, `gridExtra`,
     `ragg`, `svglite`, `extrafont`, `patchwork`, `ggnewscale`, `magick`,
     `png`, plus the helpers loaded by the panel scripts.
   - **Python**: `numpy`, `pandas`, `scikit-learn`, `matplotlib`, `scipy`,
     `Pillow`, `cairosvg` (SVG stitch rasters and structure-cartoon export).
   - **VARNA**: used when drawing RNA structure cartoons.

The `EBOV` wrapper uses only the Python standard library. `requirements.txt`
covers the Python panel scripts.

## Quick start

```bash
./EBOV list                 # commands listed by figure
# copy your tables into data/ as described in INPUTS.md
./EBOV FigS1a
./EBOV Fig2c
./EBOV Fig3a
./EBOV Fig4a
./EBOV Fig5a
./EBOV Fig6c

Rscript panels/plot_fig2a.R
python3 panels/plot_fig4a.py

./EBOV FigS1a --dry-run
./EBOV FigS1a --verbose
./EBOV Fig6c --data-dir /path/to/custom/tables
```

Each command writes `outputs/<recipe>/`. Required files are listed in
`INPUTS.md`.

## Figure S1

ROC curves compare in-vivo rRNA SHAPE `.out` profiles with standard human
18S/28S dot-bracket structures. Sites are kept by 2′-OH accessibility (18S:
accessibility is NULL or >3 and not positions 800–920; 28S: accessibility is
present and >3). High SHAPE is scored as unpaired.

Commands: `FigS1a` `FigS1b` `FigS1c` `FigS1d`.

## Figure 2

icSHAPE-pipe `.out` / `.gTab` profiles yield genome-wide reactivity tracks,
sequencing-depth profiles, and in-vivo versus in-vitro |ΔSHAPE|. Negative-
sense structures are placed onto positive-sense genomic coordinates.
Windowed RNAforester scores compare plus/minus folds at transcription-start
windows and at gene scale. A paired test contrasts SHAPE-constrained folds
with sequence-only folds on the same windows.

Commands: `Fig2a` `Fig2b` `Fig2c` `Fig2d` `Fig2e` `Fig2f`.

## Figure S2

Genome tracks for additional strands and conditions, and mRNA versus
complementary-RNA fractions estimated from gene-span depth and
cross-gene / intergenic reads.

Commands: `FigS2a` `FigS2b` `FigS2c`.

## Figure 3

A stem-colinearity scan and conserved-module table define intervals that
match on both strands. Three-DICE summaries compare SHAPE-constrained versus
sequence-only agreement. Structure cartoons are drawn from helix/arc tables
and VARNA-readable files.

Commands: `Fig3a`–`Fig3l`.

## Figure S3

The same-locus census across cell/condition combinations: overlap counts
from a four-condition match table, Dice scores, and genome-coverage
summaries.

Commands: `FigS3a`–`FigS3e`.

## Figure 4

SHAPE-constrained mRNA folds are stitched per transcript. Paired-fraction
and mean-SHAPE statistics are summarised by 5′ UTR, CDS, and 3′ UTR, with
paired tests across regions and between in-vivo and in-vitro folds.

Commands: `Fig4a` `Fig4b` `Fig4c`.

## Figure 5

Codon-level dN and dS are compared between structurally unpaired and paired
codons. A codon is labelled paired when at least two of its three nucleotide
positions are paired in the reference structure. Independently, SHAPE
reactivity and Gini coefficients are summarised across structural classes,
with an empirical matched-random test.

Commands: `Fig5a` `Fig5b` `Fig5c` `Fig5d` `Fig5e`.

## Figure S4

A display tree and tip metadata provide the isolate set and outbreak
labelling used when computing substitution rates and sequence diversity.

Commands: `FigS4a` `FigS4b` `FigS4c` `FigS4d`.

## Figure S5

Covariation-supported elements (≥3 pairs) are lifted onto related filovirus
genomes. Complementary-pair retention and window identity are scored per
element and compared with matched-random and low-structure controls.

Commands: `FigS5a` `FigS5b` `FigS5c` `FigS5d` `FigS5e` `FigS5f`.

## Figure 6

Antiviral activity is calculated from high-content GFP well counts. Percent
infection is relative to the `is_ref` samples. Stars are one-sided
equal-variance Student *t* tests versus the `is_star_ref` samples.
Dose–response panels fit replicate-level inhibition and viability. Structure
cartoons are exported from supplied drawings.

Commands: `Fig6b` `Fig6c` `Fig6d` `Fig6e`.

## Figure S6

MST curves and raw fluorescence are plotted from compound dose–response and
well tables.

Commands: `FigS6a` `FigS6b`.

## How the tool works

- Each recipe writes `outputs/<recipe>/`.
- `panels/` holds standalone scripts; `lib/` holds shared analysis code.
- `--data-dir` sets `EBOV_FIG_DATA_DIR` / `EBOV_FIG_OUTPUT_DIR` and rewrites
  root variables in a temporary copy of the script. Packaged files on disk
  are not modified.

```bash
./EBOV prepare-data FigS1a
./EBOV prepare-data FigS1a --symlink
./EBOV prepare-data FigS1a --overwrite
```

Optional environment variables: `EBOV_PACKAGE_ROOT`, `EBOV_FIG_DATA_DIR`,
`EBOV_FIG_OUTPUT_DIR`.

## Layout

```text
.
├── EBOV                  # executable CLI wrapper
├── README.md
├── INPUTS.md             # required files and column schemas
├── requirements.txt
├── panels/               # standalone panel scripts
├── lib/                  # shared analysis scripts
├── data/                 # your input tables (not shipped)
├── source/               # optional local originals for prepare-data
├── outputs/              # regenerated plots
└── ebov_figures/         # Python wrapper
```

## Dependencies

The `EBOV` wrapper needs Python 3.8+ and the standard library only.

- **R packages**: `ggplot2`, `readr`, `dplyr`, `cowplot`, `ggtext`,
  `gridExtra`, `ragg`, `svglite`, `extrafont`, `patchwork`, `ggnewscale`,
  `magick`, `png`, `ggtree`, `ape`, `rstatix`, `ggsignif`, `tidyr`,
  `VennDiagram`.
- **Python packages**: `numpy`, `pandas`, `scikit-learn`, `matplotlib`,
  `scipy`, `Pillow`, `cairosvg`.
- **VARNA**: RNA structure cartoons.

## Reproducibility

Running a recipe regenerates files under `outputs/`. PNG outputs are
byte-for-byte deterministic when the inputs are unchanged. PDF outputs may
differ between runs because of embedded creation timestamps; the visual
content is identical.
