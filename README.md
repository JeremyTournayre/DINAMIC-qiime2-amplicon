# Holoruminant QIIME2 amplicon pipeline — supplementary scripts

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
- Perl with `Text::CSV`
- `dos2unix`, `unzip`, `curl`

### ANCOMBC

The ANCOMBC version is a global setting, `ANCOMBC_VERSION` in `config.sh`
(default: 2.16.0, the latest Bioconductor release). The versions known to
the pipeline, with their download URLs, are listed in
`bin/ancombc_versions.tsv` (2.9.1: the version of the Alterfi article;
2.16.0). Download the source once per version into `external/`
(git-ignored, not redistributed here):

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
ANCOMBC < 2.16 cannot be installed next to CVXR >= 1.9 (it imports
`CVXR::solve`, used only by the trend test, which this pipeline does not
run; do not enable it with 2.9.1). The packages ANCOMBC imports (`Imports`
in its `DESCRIPTION`: `DescTools`, `lme4`, `nloptr`, `quadprog`, ...) must
be installed in R. Between 2.9.1 and 2.16.0, the ANCOM-BC2 estimates and
q-values are the same on the Alterfi data, but the pseudo-count
sensitivity analysis changed upstream (`conservative = TRUE` by default),
so `passed_ss` differs for some taxa. Up to tag `Alterfi_2026_11_16`, a
patched copy of ANCOMBC 2.9.1 was shipped in `bin/tools/` (same results as
2.9.1 read by the current script).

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
automatically. Folders produced before 2026-12 have no `PROVENANCE.txt`
(the log says so).

All machine-specific paths (conda environment name, R library path,
database location) are set once in `config.sh`.

## Repository structure

```
config.sh               Central configuration (paths, QIIME2 environment, ANCOMBC version)
launch.pl               Orchestrator: reads input.tsv, runs qiime2.sh per target
launch_multiqsub.pl     Submits one launch.pl job per target on an SGE cluster
qiime2.sh               Main per-target pipeline (import through diversity/DA)
bin/R/                  R helper scripts (rarefaction depth, diversity, DA, plots)
bin/perl/               Perl helper scripts (sample filtering, result merging)
bin/get_ancombc.sh      Downloads an ANCOMBC version into external/
bin/ancombc_versions.tsv  ANCOMBC versions known to the pipeline (URLs, tested)
db/                     Reference database formatting and classifier building
db/formatters/          One script per reference database (SILVA, PR2,
                        Greengenes2, anaerobic fungi LSU)
external/               Downloaded third-party code (git-ignored)
LICENSE                 GNU GPL v3
```

## Usage

### Running the main pipeline

1. Edit `config.sh` to match your environment (QIIME2 conda environment
   name, R library path).
2. Prepare `input.tsv` (tab-separated, one row per analysis) and, for each
   target, a `Data/<target>/` folder containing `input/` (raw fastq.gz) and
   `mapping.tsv` (sample metadata, QIIME2-compatible types).
3. Run:
   ```bash
   perl launch.pl input.tsv
   ```
   or, to submit one job per row on a cluster:
   ```bash
   source config.sh && activate_qiime2
   perl launch_multiqsub.pl input.tsv
   ```

Targets are created under `Data/<qiime2_conda_env>/<target>/`. Each run
writes a `PROVENANCE.txt` file recording the exact pipeline git commit used,
for traceability.

### vsearch chimera thresholds (optional columns)

When `vsearch` is set to `vsearch`, `qiime vsearch uchime-denovo` runs after
DADA2. Its thresholds are read from the optional `input.tsv` columns
`vsearch_minh` and `vsearch_mindiv`; when absent or empty, the QIIME2 defaults
are used (0.28 / 0.8). Runs before 2026-11-13 used 0.05 / 0.2 hard-coded
(values from a fungal LSU study, too strict for bacterial 16S: 20-45 % of
DADA2 reads removed); set these values to reproduce older results.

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

Always (since 2026-11):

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
`Data/<target>/mapping_extra.tsv` (same format as `mapping.tsv`, indexed by
the same sample IDs), which is only read by `add_metadata_on_diversity_plot.R`
to project numeric variables onto ordination plots. `mapping.tsv` itself
stays limited to the columns QIIME2 needs.

### Building a reference database classifier

1. Download and format the raw database with the matching script in
   `db/formatters/` (see `db/formatters/README.md`).
2. Prepare `db/input.tsv` (one row per primer set) and run:
   ```bash
   source config.sh && activate_qiime2    # from the repository root
   cd db
   perl launch_db.pl input.tsv
   ```

Classifiers are stored under
`db/Data/<Database>/<qiime2_conda_env>/<Primer>/classifier.qza`.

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