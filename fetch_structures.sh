#!/usr/bin/env bash
# Download the PDB entries used in the paper into ./.cache (the folder the scripts read from).
set -e
mkdir -p .cache
for id in 8G9V 8G89 8G93 8G84 9V0B 6BOY 6BN7 5T35; do
  curl -sSL -o ".cache/${id}.cif" "https://files.rcsb.org/download/${id}.cif"
done
echo "done"
