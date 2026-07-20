#!/usr/bin/env bash
set -e
# Generate the annotation panel
pixi run --manifest-path ../../pixi.toml -e phylo Rscript Fig2_combine.R --input master_annotation_summary.tsv --out Fig2_C
# Stitch with GenomeScope profiles
pixi run --manifest-path ../../pixi.toml -e phylo Rscript Fig2_stitch.R
