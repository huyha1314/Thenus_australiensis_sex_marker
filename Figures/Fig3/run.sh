#!/usr/bin/env bash
set -e
# Generate the genomic architecture plots
pixi run --manifest-path ../../pixi.toml -e phylo Rscript Fig3.R --wgsinput 7345028_wgs_depth.txt --dartinput 7345028_dartseq_depth.txt --out Fig3_AB
mogrify -trim Fig3_AB.png || true
# Stitch with the gel image
pixi run --manifest-path ../../pixi.toml -e phylo Rscript Fig3_stitch.R
