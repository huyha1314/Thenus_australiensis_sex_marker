#!/bin/bash
pixi run --manifest-path ../../pixi.toml -e phylo Rscript FigS2.R \
  --tree merged_mock_boot.treefile \
  --ann Crustacea.tsv \
  --out FigS2_Final
