#!/usr/bin/env bash
set -e
pixi run --manifest-path ../../pixi.toml -e phylo Rscript Fig5.R --out Fig5_Population_Validation
