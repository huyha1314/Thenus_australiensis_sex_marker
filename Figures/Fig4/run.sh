#!/usr/bin/env bash
set -e
pixi run --manifest-path ../../pixi.toml -e phylo Rscript Fig4.R --out Fig4_Expression_Divergence
