#!/usr/bin/env bash
# db/formatters/format_silva_144.sh
# Formats the SILVA 144 SSURef NR99 release into QIIME2 artifacts.
# Run this script once per QIIME2 environment before building a SILVA
# classifier under that environment (artifact formats can differ between
# QIIME2 releases, so ref-otus.qza/ref-taxonomy.qza must be rebuilt for
# each QIIME2 version you use).
#
# Author: Jeremy Tournayre
#
# Run from db/Data/ with the QIIME2 environment already active:
#   cd db/Data
#   source ../../config.sh && activate_qiime2
#   bash ../formatters/format_silva_144.sh
#
# Expected input files in SILVA_144_SSURef_NR99_tax_silva/:
#   tax_slv_ssu_144.txt              - taxonomy ranks
#   taxmap_slv_ssu_ref_nr_144.txt    - taxid map
#   tax_slv_ssu_144.tre              - taxonomy tree
#   SILVA_144_SSURef_NR99_tax_silva_trunc.fasta - reference sequences (RNA)
#
# Downloaded (.gz, md5 checked) from
#   https://www.arb-silva.de/fileadmin/silva_databases/release_144/Exports/
# Release 144 only provides the "_trunc" FASTA.
#
# Taxonomy notes (144 vs 138.2): the prokaryotic taxonomy was re-annotated
# (LPSN first, then GTDB), a "kingdom" rank was added, and some clades carry
# the suffix "--other". The default ranks of parse-silva-taxonomy (domain,
# phylum, class, order, family, genus) leave the kingdom out, so ranks stay
# aligned with the 138.2 artifacts.
#
# Output: ref-otus.qza and ref-taxonomy.qza under a QIIME2-version-specific
# subdirectory, so re-running this formatter under a different QIIME2
# environment does not overwrite a previous version's artifacts:
#   SILVA_144_SSURef_NR99_tax_silva/<QIIME2_ENV>/ref-otus.qza
#   SILVA_144_SSURef_NR99_tax_silva/<QIIME2_ENV>/ref-taxonomy.qza
{

# CONDA_ENV_QIIME2 must already be set (config.sh sourced + activate_qiime2
# called by the person running this script — see usage note above).
if [[ -z "$CONDA_ENV_QIIME2" ]]; then
    echo "ERROR: CONDA_ENV_QIIME2 is not set. Run 'source ../../config.sh && activate_qiime2' first."
    exit 1
fi

set -eo pipefail   # stop at the first failing step

export TMPDIR="tmp"
mkdir -p "$TMPDIR"

RAW="SILVA_144_SSURef_NR99_tax_silva"
DB="$RAW/$CONDA_ENV_QIIME2"
mkdir -p "$DB"

# --- Record provenance for this formatted database --------------------------
# Documents which QIIME2 environment produced ref-otus.qza / ref-taxonomy.qza
# under this directory — the directory name alone (the QIIME2 env) is fragile
# if the folder is ever moved, renamed, or copied elsewhere; this file makes
# the origin explicit and durable.
PROVENANCE_FILE="$DB/PROVENANCE.txt"
{
    echo "Database formatting started: $(date -Iseconds)"
    echo "Database:     $RAW"
    echo "QIIME2 env:   $CONDA_ENV_QIIME2"
    echo "Formatter:    $(basename "${BASH_SOURCE[0]}")"
    if [[ -n "$PIPELINE_DIR" ]] && git -C "$PIPELINE_DIR" rev-parse --is-inside-work-tree &>/dev/null; then
        echo "Git commit:  $(git -C "$PIPELINE_DIR" rev-parse HEAD)"
        echo "Git tag:     $(git -C "$PIPELINE_DIR" describe --tags --always)"
        if [[ -n "$(git -C "$PIPELINE_DIR" status --porcelain)" ]]; then
            echo "WARNING: working directory has uncommitted changes at run time!"
            git -C "$PIPELINE_DIR" status --porcelain
        fi
    else
        echo "WARNING: pipeline directory is not a git repository (no provenance available)."
    fi
    echo "---"
} >> "$PROVENANCE_FILE"

# Two records of the 144 taxmap have an empty organism name (MZ209196,
# MZ215963), which makes parse-silva-taxonomy stop ("'float' object has no
# attribute 'strip'"). Import a copy where empty names are "unidentified";
# the downloaded file and the domain-to-genus taxonomy are unchanged.
TAXMAP="$DB/taxmap_slv_ssu_ref_nr_144.clean.txt"
awk -F'\t' -v OFS='\t' '
    NR > 1 && $5 ~ /^[ ]*$/ { $5 = "unidentified"; n++; print "empty organism name -> unidentified: " $1 > "/dev/stderr" }
    { print }
    END { print n + 0 " organism name(s) filled" > "/dev/stderr" }
' "$RAW/taxmap_slv_ssu_ref_nr_144.txt" > "$TAXMAP"

echo "RUNNING: qiime import SILVATaxonomy"
qiime tools import \
    --type 'FeatureData[SILVATaxonomy]' \
    --input-path  $RAW/tax_slv_ssu_144.txt \
    --output-path $DB/taxranks_tax_slv_ssu_144.qza
echo "DONE: qiime import SILVATaxonomy"

echo "RUNNING: qiime import SILVATaxidMap"
qiime tools import \
    --type 'FeatureData[SILVATaxidMap]' \
    --input-path  $TAXMAP \
    --output-path $DB/taxmap_slv_ssu_ref_nr_144.qza
echo "DONE: qiime import SILVATaxidMap"

echo "RUNNING: qiime import Phylogeny"
qiime tools import \
    --type 'Phylogeny[Rooted]' \
    --input-path  $RAW/tax_slv_ssu_144.tre \
    --output-path $DB/taxtree_tax_slv_ssu_144.qza
echo "DONE: qiime import Phylogeny"

echo "RUNNING: qiime import RNASequence"
qiime tools import \
    --type 'FeatureData[RNASequence]' \
    --input-path  $RAW/SILVA_144_SSURef_NR99_tax_silva_trunc.fasta \
    --output-path $DB/SILVA_144_SSURef_NR99_tax_silva.qza
echo "DONE: qiime import RNASequence"

echo "RUNNING: qiime rescript reverse-transcribe"
qiime rescript reverse-transcribe \
    --i-rna-sequences $DB/SILVA_144_SSURef_NR99_tax_silva.qza \
    --o-dna-sequences $DB/ref-otus.qza
echo "DONE: qiime rescript reverse-transcribe"

echo "RUNNING: qiime rescript parse-silva-taxonomy"
qiime rescript parse-silva-taxonomy \
    --i-taxonomy-tree   $DB/taxtree_tax_slv_ssu_144.qza \
    --i-taxonomy-map    $DB/taxmap_slv_ssu_ref_nr_144.qza \
    --i-taxonomy-ranks  $DB/taxranks_tax_slv_ssu_144.qza \
    --p-include-species-labels \
    --o-taxonomy        $DB/ref-taxonomy.qza
echo "DONE: qiime rescript parse-silva-taxonomy"

echo "Outputs: $DB/ref-otus.qza and $DB/ref-taxonomy.qza"
}
