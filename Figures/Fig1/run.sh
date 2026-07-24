#!/usr/bin/env bash
set -e

pixi run --manifest-path ../../pixi.toml -e phylo Rscript combine_Fig1.R --out Fig1_Combined
