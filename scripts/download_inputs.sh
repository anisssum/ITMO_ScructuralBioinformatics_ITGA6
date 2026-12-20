#!/usr/bin/env bash
# Fetch the public inputs that are not stored in the repository.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data
for entry in 7CEB 7CEC; do
    [ -f "data/$entry.cif" ] || curl -fsSL -o "data/$entry.cif" \
        "https://files.rcsb.org/download/$entry.cif"
done
[ -f data/P23229.fasta ] || curl -fsSL -o data/P23229.fasta \
    "https://rest.uniprot.org/uniprotkb/P23229.fasta"
[ -f data/AF-P23229-F1-aa-substitutions.csv ] || curl -fsSL -o \
    data/AF-P23229-F1-aa-substitutions.csv \
    "https://alphafold.ebi.ac.uk/files/AF-P23229-F1-aa-substitutions.csv"
echo "inputs ready in data/"
