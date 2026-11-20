#!/usr/bin/env bash
# BioGRID yeast protein-protein interactions -> data/biogrid/biogrid_yeast.tab3.tsv
# (the ppi_* columns: load_biogrid(), R/ref_biogrid.R).
#
# PINNED TO RELEASE 5.0.257. The 2025_jan version of this script pulled
# BIOGRID-ORGANISM-LATEST.tab3.zip, so re-running it after the next monthly release
# would have silently changed the annotation. The release the paper used was identified
# on 2026-11-19 from the download date (2026-05-05; 5.0.257 was posted 2026-05-01 and
# 5.0.258 on 2026-06-01) and then CONFIRMED: the yeast file extracted from the 5.0.257
# archive is byte-identical to the shipped copy (sha256 below, 869,230 rows, 493,681,458
# bytes).
#
# Usage: bash 01_download.sh [outfile]
set -euo pipefail

RELEASE="5.0.257"
SHA256="c2ec69900fbcc6ac26dbb85b68e10130b4cf0e9ef382302fef74e6d523501e38"
URL="https://downloads.thebiogrid.org/Download/BioGRID/Release-Archive/BIOGRID-${RELEASE}/BIOGRID-ORGANISM-${RELEASE}.tab3.zip"

TSV="${1:-data/biogrid/biogrid_yeast.tab3.tsv}"
mkdir -p "$(dirname "$TSV")"
ZIP="$(mktemp -t biogrid.XXXXXX.zip)"
trap 'rm -f "$ZIP"' EXIT

echo "Downloading BioGRID ${RELEASE} (about 184 MB)..."
curl -L --fail -o "$ZIP" "$URL"

echo "Extracting the S. cerevisiae S288c file..."
unzip -p "$ZIP" 'BIOGRID-ORGANISM-Saccharomyces_cerevisiae_S288c-*.tab3.txt' > "$TSV"

GOT=$(sha256sum "$TSV" | cut -d' ' -f1)
if [ "$GOT" != "$SHA256" ]; then
  echo "ERROR: checksum mismatch for $TSV" >&2
  echo "  expected $SHA256" >&2
  echo "  got      $GOT" >&2
  exit 1
fi
echo "Wrote $TSV ($(wc -l < "$TSV") rows), sha256 verified against release ${RELEASE}."
