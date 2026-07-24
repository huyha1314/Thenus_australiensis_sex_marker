library(png)
library(grid)
library(ggplot2)
library(patchwork)

read_img <- function(path) {
    img <- readPNG(path)
    rasterGrob(img, interpolate = TRUE)
}

f4 <- read_img("Fig3_AB.png")
f6 <- read_img("Fig3C.png")

p_f4 <- ggplot() + annotation_custom(f4) + theme_void()
p_f6 <- ggplot() + annotation_custom(f6) + theme_void() +
    labs(tag = "C") +
    theme(plot.tag = element_text(family = "Arial", size = 12, face = "plain"))

final_fig2 <- p_f4 / p_f6 + 
    plot_layout(heights = c(2.6, 1))

ggsave("Fig3_Combined.png", final_fig2, width = 14, height = 16.5, dpi = 1000, bg = "white")
ggsave("Fig3_Combined.pdf", final_fig2, width = 14, height = 16.5, device = cairo_pdf, bg = "white")

# Also save standard Fig3.png and Fig3.pdf
ggsave("Fig3.png", final_fig2, width = 14, height = 16.5, dpi = 1000, bg = "white")
ggsave("Fig3.pdf", final_fig2, width = 14, height = 16.5, device = cairo_pdf, bg = "white")
