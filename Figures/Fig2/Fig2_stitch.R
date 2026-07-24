library(png)
library(grid)
library(ggplot2)
library(patchwork)

read_img <- function(path) {
    img <- readPNG(path)
    rasterGrob(img, interpolate = TRUE)
}

f1_f <- read_img("F2_F.png")
f1_m <- read_img("F2_M.png")
f2 <- read_img("Fig2_C.png")

p1 <- ggplot() + annotation_custom(f1_f) + theme_void() + labs(tag = "A") + theme(plot.tag = element_text(family = "Arial", size = 12, face = "plain"))
p2 <- ggplot() + annotation_custom(f1_m) + theme_void() + labs(tag = "B") + theme(plot.tag = element_text(family = "Arial", size = 12, face = "plain"))
p3 <- ggplot() + annotation_custom(f2) + theme_void()

final_fig1 <- (p1 | p2) / p3 + 
    plot_layout(heights = c(1, 2.0))

ggsave("Fig2_Combined.png", final_fig1, width = 12, height = 18, dpi = 600, bg = "white")
ggsave("Fig2_Combined.pdf", final_fig1, width = 12, height = 18, device = cairo_pdf, bg = "white")

# Also save standard Fig2.png and Fig2.pdf
ggsave("Fig2.png", final_fig1, width = 12, height = 18, dpi = 600, bg = "white")
ggsave("Fig2.pdf", final_fig1, width = 12, height = 18, device = cairo_pdf, bg = "white")
