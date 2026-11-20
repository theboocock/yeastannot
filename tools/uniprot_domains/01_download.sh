#!/usr/bin/env bash
# UniProt domain/region annotation for the yeast reference proteome ->
# data/interpro/yeast_uniprot_domains.tsv (has_strict_domain_hit: load_interpro(),
# R/feat_interpro.R; also read directly by ms_final5/freeze/10).
#
# THE RELEASE THE PAPER USED IS 2026_01 (28-Jan-2026), from the download date
# 2026-04-06: 2026_01 was current from 28-Jan-2026 until 2026_02 on 10-Jun-2026
# (stated dates, ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-*/
# relnotes.txt). Identified 2026-11-19.
#
# IT CANNOT BE PINNED BY URL, unlike BioGRID. The REST stream endpoint only ever serves
# the CURRENT release; UniProt's archived releases are full flat files, not this field
# selection. So a re-run gets today's release, and this script does two things about it:
# it records the release it actually received (the X-UniProt-Release header) beside the
# output, and it checks the result against the paper's copy, warning -- not failing -- if
# the release has moved on. The deposited file is the authoritative record.
#
# The shipped copy: 6,068 entries (6,069 lines), 1,827,376 bytes, sha256 below.
#
# Usage: bash 01_download.sh [outfile]
set -euo pipefail

SHA256="dd25bbc9cabd1631ed58b99fc506b8b8ccd9b238b729e2e8df87c7ecba0f83db"
PAPER_RELEASE="2026_01"
PROTEOME="UP000002311"   # S. cerevisiae S288c reference proteome
FIELDS="accession,id,protein_name,gene_primary,gene_orf,length,ft_domain,ft_region,ft_repeat,xref_interpro,xref_pfam"

OUTFILE="${1:-data/interpro/yeast_uniprot_domains.tsv}"
mkdir -p "$(dirname "$OUTFILE")"
HDR="$(mktemp -t uniprot.XXXXXX.hdr)"
trap 'rm -f "$HDR"' EXIT

curl -L --fail -D "$HDR" \
  "https://rest.uniprot.org/uniprotkb/stream?format=tsv&compressed=false&query=proteome:${PROTEOME}&fields=${FIELDS}" \
  -o "$OUTFILE"

REL=$(awk 'BEGIN{IGNORECASE=1} /^x-uniprot-release:/ {print $2}' "$HDR" | tr -d '\r')
RELDATE=$(awk 'BEGIN{IGNORECASE=1} /^x-uniprot-release-date:/ {print $2}' "$HDR" | tr -d '\r')
printf 'uniprot_release\t%s\nuniprot_release_date\t%s\ndownloaded\t%s\nproteome\t%s\nsha256\t%s\n' \
  "${REL:-unknown}" "${RELDATE:-unknown}" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$PROTEOME" \
  "$(sha256sum "$OUTFILE" | cut -d' ' -f1)" > "${OUTFILE%.tsv}.release.tsv"

echo "Saved $OUTFILE ($(wc -l < "$OUTFILE") lines) from UniProt release ${REL:-unknown} (${RELDATE:-unknown})"
echo "Provenance written to ${OUTFILE%.tsv}.release.tsv"

if [ "$(sha256sum "$OUTFILE" | cut -d' ' -f1)" != "$SHA256" ]; then
  echo "NOTE: this differs from the paper's copy (release ${PAPER_RELEASE})." >&2
  echo "      Expected when UniProt has released since; the deposited file is the record." >&2
fi
