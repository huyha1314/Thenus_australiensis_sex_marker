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

read_img <- function(path) {
    img <- readPNG(path)
    rasterGrob(img, interpolate = TRUE)
}

# Read Fig5 gel/population validation image
f5_img <- read_img("Fig5_Population_Validation.png")
p5 <- ggplot() + annotation_custom(f5_img) + theme_void() + 
      labs(tag = "A") + 
      theme(plot.tag = element_text(family = "Arial", size = 12, face = "plain"))

png_out <- paste0(opt$out, ".png")
pdf_out <- paste0(opt$out, ".pdf")

ggsave(png_out, p5, width = 12, height = 5, dpi = 1000, bg = "white")
ggsave(pdf_out, p5, width = 12, height = 5, device = cairo_pdf, bg = "white")

# Also save standard Fig5.png and Fig5.pdf
ggsave("Fig5.png", p5, width = 12, height = 5, dpi = 1000, bg = "white")
ggsave("Fig5.pdf", p5, width = 12, height = 5, device = cairo_pdf, bg = "white")

cat("Successfully generated Figure 5 outputs:", png_out, "and", pdf_out, "\n")
