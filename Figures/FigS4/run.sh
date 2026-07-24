#!/usr/bin/env bash
set -e

pixi run --manifest-path ../../pixi.toml -e phylo Rscript plot_S4.R --out Figure_S4_Masterpiece
