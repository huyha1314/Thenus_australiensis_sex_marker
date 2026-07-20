#!/usr/bin/env bash
set -e
# Generate the genomic architecture plots
pixi run --manifest-path ../../pixi.toml -e phylo Rscript Fig4.R --wgsinput 7345028_wgs_depth.txt --dartinput 7345028_dartseq_depth.txt --out Fig4_AB
mogrify -trim Fig4_AB.png
# Stitch with the gel image
pixi run --manifest-path ../../pixi.toml -e phylo Rscript Fig4_stitch.R
