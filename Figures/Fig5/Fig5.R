#!/usr/bin/env Rscript

library(png)
library(grid)
library(ggplot2)
library(patchwork)
library(optparse)

option_list <- list(
  make_option(c("-o", "--out"), type="character", default="Fig5_Population_Validation", 
              help="Prefix for output files [default= %default]", metavar="character")
)
opt_parser <- OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

# Read original composite image
img_raw <- readPNG("Fig5_Population_Validation.png")

# Crop top 150 rows to remove outer top margin (outer A and B tags)
img_cropped <- img_raw[150:dim(img_raw)[1], , ]
f5_grob <- rasterGrob(img_cropped, interpolate = TRUE)

p5 <- ggplot() + annotation_custom(f5_grob) + theme_void()

ggsave("Fig5.png", p5, width = 16, height = 7, dpi = 600, bg = "white")
ggsave("Fig5.pdf", p5, width = 16, height = 7, device = cairo_pdf)

cat("Successfully generated Figure 5 outputs: Fig5.png and Fig5.pdf\n")
