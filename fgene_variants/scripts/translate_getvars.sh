#!/usr/bin/env bash
set -euo pipefail

#FASTA="../results/mafft/rsvb_EPI_ISL_2577459/rsvb_align.fasta"
#ID="hRSV/B/Canada/H0910-006-B/2009|EPI_ISL_2577459|2009-12-09"
#OUT="../results/mafft/rsvb_EPI_ISL_2577459/rsvb_vars.txt"

#FASTA="../results/mafft/rsva_JN257682.1/rsva_align.fasta"
#ID="JN257682.1"
#OUT="../results/mafft/rsva_JN257682.1/rsva_vars.txt"

#FASTA="../results/mafft/netherlands_ref/rsva_align2013ref.fasta"
#ID="KX858757.1"
#OUT="../results/rsva_KX_vars.txt"

FASTA="../results/mafft/netherlands_ref/rsvb_align2013ref.fasta"
ID="KX858756.1"
OUT="../results/rsvb_KX_vars.txt"

TMP_PEP="$(mktemp)"
trap 'rm -f "$TMP_PEP"' EXIT

# Translate nucleotide alignment to peptides
seqkit translate "$FASTA" > "$TMP_PEP"

# Call variants using the peptide FASTA
python call_vars_pep2.py "$TMP_PEP" "$ID" "$OUT"
