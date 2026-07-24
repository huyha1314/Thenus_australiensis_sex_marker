#!/usr/bin/env bash

# Exit immediately if a command exits with a non-zero status
set -e

# Run the Figure S1 script with standardized arguments
pixi run --manifest-path ../../pixi.toml -e phylo Rscript FigS1.R \
  --stats "8.submit_scaffolds.fsa.statistics" \
  --misa "8.submit_scaffolds.fsa.misa" \
  --out "FigS1_Final"
