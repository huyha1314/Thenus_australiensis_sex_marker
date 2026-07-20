library(png)
library(grid)
library(ggplot2)
library(patchwork)

read_img <- function(path) {
    img <- readPNG(path)
    rasterGrob(img, interpolate = TRUE)
}

f4 <- read_img("Fig4_AB.png")
f6 <- read_img("Fig4C.png")

p_f4 <- ggplot() + annotation_custom(f4) + theme_void()
p_f6 <- ggplot() + annotation_custom(f6) + theme_void() +
    labs(title = "C. Polymerase Chain Reaction Verification") +
    theme(plot.title = element_text(size = 22, face = "bold", hjust = 0, margin = margin(b = 10)))

final_fig2 <- p_f4 / p_f6 + 
    plot_layout(heights = c(2.6, 1))

ggsave("Fig4_Combined.png", final_fig2, width = 14, height = 16.5, dpi = 300, bg = "white")
ggsave("Fig4_Combined.pdf", final_fig2, width = 14, height = 16.5, bg = "white")
