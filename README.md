# DINAMIC QIIME2 amplicon pipeline

Author: Jeremy Tournayre

This repository contains the scripts used to process 16S/18S amplicon
sequencing data (QIIME2, DADA2, ANCOM-BC2, DESeq2, LEfSe, IndicSpecies).

## Requirements

- QIIME2 (amplicon distribution), installed via conda
- R with the following packages: `qiime2R`, `phyloseq`, `vegan`,
  `pairwiseAdonis`, `ape`, `DESeq2`, `indicspecies`, `lefser`, `permute`,
  `microbiome`, `cowplot`, `Cairo`, `ggplot2`, `gridExtra`, `data.table`,
  `dplyr`, `tidyr`, `purrr`, `stringr`, `doSNOW`, `doRNG`, `cluster`,
  `fossil`, `openxlsx`, plus the packages ANCOMBC imports (see below)
- ANCOMBC source, downloaded once (see below)
- FastQC and MultiQC, in conda environments named `fastqc-0.12.1` and
  `multiqc-1.27.1`
- Perl with `Text::CSV`
- `dos2unix`, `unzip`, `curl`

### ANCOMBC

The ANCOMBC version is a global setting, `ANCOMBC_VERSION` in `config.sh`
(default: 2.16.0, the latest Bioconductor release). The versions known to
the pipeline, with their download URLs, are listed in
`bin/ancombc_versions.tsv` (2.9.1 and 2.16.0). Download the source once per
version into `external/` (git-ignored, not redistributed here):

```bash
bash bin/get_ancombc.sh          # version set in config.sh
bash bin/get_ancombc.sh 2.9.1    # another listed version
```

`run_ancombc.R` stops with this command when the version is missing, and
checks that the folder contains the version requested. To use another
version for one launch without editing `config.sh`:

```bash
ANCOMBC_VERSION=2.9.1 perl launch.pl input.tsv
```

The source is read with `source()` rather than installed, because
ANCOMBC < 2.16 cannot be installed next to CVXR >= 1.9. The packages
ANCOMBC imports (`Imports` in its `DESCRIPTION`: `DescTools`, `lme4`,
`nloptr`, `quadprog`, ...) must be installed in R. Versions 2.9.1 and 2.16.0
gave the same ANCOM-BC2 estimates and q-values on the dataset tested, but
their default pseudo-count sensitivity analysis differs, so `passed_ss`
differs for some taxa.

### Provenance and rerunning differential abundance

Each run appends the pipeline commit, QIIME2 environment and ANCOMBC
version to `Data/<env>/<target>/PROVENANCE.txt`. Each differential
abundance results folder (`.../<prevalence filter>/`, e.g. `100,0.5/`)
also gets its own `PROVENANCE.txt` when `run_ancombc.R` finishes: pipeline
commit (and uncommitted changes), last commit of `run_ancombc.R`, versions
of R, ANCOMBC, DESeq2, lefser, indicspecies, permute, microbiome, phyloseq
and qiime2R, seed and arguments.

The pipeline does not rerun a step whose results exist. When it skips a
differential abundance folder that is already done, it compares that
folder's `PROVENANCE.txt` with the current configuration and writes a
`WARNING` in the log when they differ (e.g. another ANCOMBC version, or
`run_ancombc.R` changed since). To rerun it, move the folder away (e.g.
`mv 100,0.5 100,0.5_old`) and relaunch; nothing is overwritten
automatically.

All machine-specific paths (conda profile and environment name, R library
path, optional `LIBSTDCXX_LIB`, database location) are set once in
`config.sh`.

## Repository structure

```
config.sh               Central configuration (paths, QIIME2 environment, ANCOMBC version)
launch.pl               Orchestrator: reads input.tsv, runs qiime2.sh per target
launch_multiqsub.pl     Submits one launch.pl job per input row on an SGE cluster
qiime2.sh               Main per-target pipeline (import through diversity/DA)
bin/R/                  R helper scripts (rarefaction depth, diversity, DA, plots)
bin/perl/               Perl helper scripts (sample filtering, result merging)
bin/get_ancombc.sh      Downloads an ANCOMBC version into external/
bin/ancombc_versions.tsv  ANCOMBC versions known to the pipeline (URLs, tested)
db/                     Reference database formatting and classifier building
db/formatters/          One script per reference database (SILVA, PR2,
                        Greengenes2, anaerobic fungi LSU)
external/               Downloaded third-party code (git-ignored)
input_alterfi.tsv       Example: analyses of the article below
mapping_alterfi.tsv     Example: sample metadata of the article below
CITATION.cff            How to cite this repository
LICENSE                 GNU GPL v3
```

## Usage

### Running the main pipeline

1. Edit `config.sh` to match your environment (conda profile, QIIME2 conda
   environment name, R library path, `LIBSTDCXX_LIB`).
2. Prepare `input.tsv` (tab-separated, one row per analysis; example:
   `input_alterfi.tsv`). The columns after the last header are sample filters
   (`mapping.tsv` column, value). For each target, create a
   `Data/<qiime2_conda_env>/<target>/` folder containing:
   - `input/`: raw fastq.gz files, without subfolders, with Casava names
     (`<sample>_S1_L001_R1_001.fastq.gz`, `<sample>_S1_L001_R2_001.fastq.gz`);
   - `mapping.tsv`: sample metadata; the second line must be the QIIME2
     `#q2:types` row (example: `mapping_alterfi.tsv`);
   - `Filter/Features/<name>`: taxa to keep, for the `<name>` given in the
     `filtFeatures_val` column (e.g. a file `Bacteria_Silva` containing
     `d__Bacteria`).
3. Run, when each target has a single row:
   ```bash
   perl launch.pl input.tsv
   ```
   When a target has several rows (several analyses), `launch.pl` must be
   called with one row at a time. `launch_multiqsub.pl` does this on an SGE
   cluster, with one job per row:
   ```bash
   source config.sh && activate_qiime2
   perl launch_multiqsub.pl input.tsv
   ```
   Adapt the `#$` lines of `launch.pl` (queue, threads, memory) to the cluster.
   The rows of a target share the first steps (import, denoising, taxonomy):
   run one row per target first, then the others.

Targets are created under `Data/<qiime2_conda_env>/<target>/`. Each run
writes a `PROVENANCE.txt` file recording the exact pipeline git commit used,
for traceability.

### vsearch chimera thresholds (optional columns)

When `vsearch` is set to `vsearch`, `qiime vsearch uchime-denovo` runs after
DADA2. Its thresholds are read from the optional `input.tsv` columns
`vsearch_minh` and `vsearch_mindiv`; when absent or empty, the QIIME2 defaults
are used (0.28 / 0.8).

### Blocking factor and statistics (optional `block` column)

The optional `input.tsv` column `block` names a `mapping.tsv` column (e.g.
`Animal` for the donor animal) used as a covariate in the statistics. Empty
or absent: no block. It is ignored for an analysis whose comparison column
is the block itself, or when block and group are confounded.

With a block:

- QIIME2: `qiime diversity adonis --p-formula "<block>+<comparison>"`
  (free permutations), `adonis_<block>_<metric>.qzv`.
- vegan (`diversity_vegan_TSS/`): `permanova_block_*.tsv`
  (`adonis2(dist ~ block + group, by = "margin")`, free and within-block
  permutations), `pairwise_block_*.tsv` (> 2 groups), `alpha_lm_*.tsv`
  (`alpha ~ block + group`, marginal F tests).
- ANCOM-BC2 `fix_formula = "<block> + <group>"`, DESeq2
  `~ <block> + <group>`, IndicSpecies permutations within blocks. LEfSe has
  no block.

With or without a block:

- Aitchison distance (CLR, pseudocount 1, non-rarefied table) in QIIME2
  (`aitchison_distance_matrix.qza/.qzv`, PCoA) and vegan; dispersion tests
  (`permdisp_<metric>.qzv`; `betadisper_*.tsv` with `bias.adjust = TRUE`,
  small-sample correction, negligible for large groups).
- ANCOM-BC2 `struc_zero = TRUE` (no manual pseudocount); `neg_lb` is FALSE
  unless every group has > 30 samples. Structural zeros are listed in
  `ANCOM-BC_structural_zeros.tsv`.
- IndicSpecies and LEfSe on relative abundances; IndicSpecies `p.value.BH`.
- DESeq2 pairwise log fold changes are log2(group2 / group1).

### Additional numeric metadata (mapping_extra.tsv)

Some numeric metadata columns (e.g. physico-chemical measurements) are
sparse enough (many missing values) to make QIIME2's own metadata-driven
commands fail. These columns are kept in a separate file,
`Data/<qiime2_conda_env>/<target>/mapping_extra.tsv` (same format as `mapping.tsv`, indexed by
the same sample IDs), which is only read by `add_metadata_on_diversity_plot.R`
to project numeric variables onto ordination plots. `mapping.tsv` itself
stays limited to the columns QIIME2 needs.

### Building a reference database classifier

1. Create `db/Data/` (git-ignored), download the raw database there, and
   format it with the matching script in `db/formatters/` (see
   `db/formatters/README.md`; the input files are listed at the top of each
   script).
2. Prepare `db/input.tsv` (one row per primer set) and run:
   ```bash
   source config.sh && activate_qiime2    # from the repository root
   cd db
   perl launch_db.pl input.tsv
   ```

Classifiers are stored under
`db/Data/<Database>/<qiime2_conda_env>/<Primer>/classifier.qza`.

## Example: preserved rumen fluid article

This section gives the files and commands used for the article: Tournayre,
Popova et al., "Preserved strained rumen fluid supports in vitro fermentation
screening while partly retaining donor-specific microbial profiles: a pilot
study".

`input_alterfi.tsv` lists the analyses of this article (two targets:
`Alterfi_BactFerm`, 16S, and `Alterfi_EukFerment`, 18S).

- Raw sequences: <https://doi.org/10.57745/QOXZE0> (`BactFermMan*.tar` for
  `Alterfi_BactFerm`, `EukFermentMan*.tar` for `Alterfi_EukFerment`). Put the
  files of the samples listed in `mapping_alterfi.tsv` in the `input/` folder
  of each target and rename them: `24F_R1.fastq.gz` becomes
  `24F_S1_L001_R1_001.fastq.gz`.
- Sample metadata: copy `mapping_alterfi.tsv` to `mapping.tsv` in the folder of
  both targets (42 samples).
  - `Fermentation_run`: 1 for all samples (used by the sample filters of
    `input_alterfi.tsv`).
  - `Animal`: donor cow (V1, V2, V3 = C1, C2, C3 in the article).
  - `ConservationTime`: T0 = fresh, T1 = preserved for one month.
  - `FermentationTime`: 0 = before fermentation, 24 = after 24 h.
  - `Protectant`: DMSO or None; `NA` = fresh sample.
  - `TemperatureConservation`: -20, -80, N2 (liquid nitrogen, then -80°C);
    `NA` = fresh sample.
- `Filter/Features/`: `Bacteria_Silva` (`d__Bacteria`), `Archaea_Silva`
  (`d__Archaea`), `Eukaryota_Silva` (`d__Eukaryota`).
- Classifiers: SILVA 138.2 (decompressed files from
  <https://www.arb-silva.de/archive/release_138.2/Exports/>
  and its `taxonomy/` folder), `db/formatters/format_silva_138.2.sh`, then
  `db/input_alterfi.tsv` (see "Building a reference database classifier").
- Versions: QIIME2 2026.7, R 4.5.1, ANCOMBC 2.9.1, DESeq2 1.48.2, lefser
  1.18.0, indicspecies 1.8.0.

```bash
bash bin/get_ancombc.sh 2.9.1
source config.sh && activate_qiime2
export ANCOMBC_VERSION=2.9.1

# First row of each target: shared steps
awk -F'\t' '!seen[$1]++' input_alterfi.tsv > input_alterfi_first.tsv
perl launch_multiqsub.pl input_alterfi_first.tsv

# When these jobs are finished: first row of each domain
awk -F'\t' '!seen[$1 FS $24]++' input_alterfi.tsv > input_alterfi_domains.tsv
perl launch_multiqsub.pl input_alterfi_domains.tsv

# When these jobs are finished: all analyses
perl launch_multiqsub.pl input_alterfi.tsv
```

This covers the amplicon sequence analyses only. The microbial counts, the
fermentation parameters and the final tables and figures of the article are
not part of this repository.

## Notes

- The pipeline is resumable: each step is skipped if its output already
  exists. If you change an input parameter or file (e.g. a filter
  definition, `mapping.tsv`) or a tool version, move the corresponding
  output file(s) or folder away (or delete them) before rerunning so they
  are regenerated (see "Provenance and rerunning differential abundance"
  above).
- Random seeds are fixed (`set.seed(42)`) in R scripts using random
  numbers, for reproducibility: PERMANOVA, IndicSpecies (seed reset right
  before each `multipatt()` call) and LEfSe (right before each `lefser()`
  call, which jitters tied values).

## Contributors

- Jeremy Tournayre: author of the pipeline.
- Paul Dou: original author of `bin/R/goodcoverage_report.R` (Good's coverage
  report), adapted by Jeremy Tournayre.

## License

Copyright (C) 2026 INRAE, Jeremy Tournayre

This program is free software: you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by the Free
Software Foundation, either version 3 of the License, or (at your option)
any later version (SPDX: `GPL-3.0-or-later`).

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for
more details. You should have received a copy of the GNU General Public
License along with this program (file `LICENSE`); if not, see
<https://www.gnu.org/licenses/>.

Third-party tools used by the pipeline (QIIME2, R packages such as
ANCOMBC, which is downloaded separately and not redistributed here) keep
their own licenses.