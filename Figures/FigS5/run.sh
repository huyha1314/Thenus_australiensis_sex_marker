#!/usr/bin/env bash
set -e
pixi run --manifest-path ../../pixi.toml -e phylo Rscript FigS5.R --input align.txt --output FigS5_Transposon_Degradation_CENPE
