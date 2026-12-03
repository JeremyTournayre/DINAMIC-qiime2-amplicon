#!/usr/bin/env bash
# get_ancombc.sh - download one ANCOMBC source version listed in
# bin/ancombc_versions.tsv into external/ANCOMBC-<version> (git-ignored),
# where run_ancombc.R reads it. Run once per version.
#
# Author: Jeremy Tournayre
#
# Usage: bash bin/get_ancombc.sh [version]
#        (default: ANCOMBC_VERSION from config.sh)
set -euo pipefail

# shellcheck disable=SC1091
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/config.sh"

VERSION="${1:-$ANCOMBC_VERSION}"
TABLE="$PIPELINE_DIR/bin/ancombc_versions.tsv"
DEST="$PIPELINE_DIR/external/ANCOMBC-$VERSION"

URLS=$(awk -F'\t' -v v="$VERSION" '!/^#/ && $1 == v { print $3 }' "$TABLE")
if [[ -z "$URLS" ]]; then
    echo "ERROR: ANCOMBC $VERSION is not listed in $TABLE." >&2
    echo "Listed versions: $(awk -F'\t' '!/^#/ && $1 != "version" { printf "%s ", $1 }' "$TABLE")" >&2
    exit 1
fi
if [[ -e "$DEST" ]]; then
    echo "ANCOMBC $VERSION already present: $DEST"
    exit 0
fi

mkdir -p "$PIPELINE_DIR/external"
TMP=$(mktemp -d "$PIPELINE_DIR/external/.download_ANCOMBC-$VERSION.XXXXXX")
trap 'rm -rf "$TMP"' EXIT

ok=""
for url in $URLS; do
    echo "Downloading $url"
    if curl -fsSL "$url" -o "$TMP/source.tar.gz"; then ok=1; break; fi
    echo "  failed, trying the next URL" >&2
done
[[ -n "$ok" ]] || { echo "ERROR: no URL worked for ANCOMBC $VERSION (see $TABLE)." >&2; exit 1; }

mkdir "$TMP/x"
tar xzf "$TMP/source.tar.gz" -C "$TMP/x"
TOP=$(find "$TMP/x" -mindepth 1 -maxdepth 1 -type d)
if [[ $(echo "$TOP" | wc -l) -ne 1 || ! -f "$TOP/DESCRIPTION" ]]; then
    echo "ERROR: unexpected archive content (expected one folder with a DESCRIPTION file)." >&2
    exit 1
fi
GOT=$(awk -F': *' '$1 == "Version" { print $2 }' "$TOP/DESCRIPTION")
if [[ "$GOT" != "$VERSION" ]]; then
    echo "ERROR: the archive contains ANCOMBC $GOT, not $VERSION." >&2
    exit 1
fi
mv "$TOP" "$DEST"
echo "ANCOMBC $VERSION ready: $DEST"
