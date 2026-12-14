#!/usr/bin/env Rscript
library(ggplot2)
library(dplyr)
library(patchwork)
library(scales)

# 1. Load data
data <- read.csv("lobster_y_chromosome_candidates_separated.csv")
data_scaff <- data %>% filter(chrom == "scaffold_2453") %>% arrange(start)

scaffold_length_kb <- 122.615
reg_a_start <- 58813 / 1000
reg_a_end   <- 61548 / 1000
reg_b_start <- 104720 / 1000
reg_b_end   <- 106467 / 1000

# Color palette (Colorblind safe: Blue for Male, Vermillion for Female)
col_male_wgs    <- "#0072B2"
col_female_wgs  <- "#D55E00"
col_male_dart   <- "#56B4E9"
col_female_dart <- "#E69F00"

# PANEL A: WGS Depth (pseudo-log scale prevents peak slicing and clarifies 1:1 male/female overlap)
p1 <- ggplot(data_scaff, aes(x = start / 1000)) +
  annotate("rect", xmin = reg_a_start, xmax = reg_a_end, ymin = 0, ymax = Inf, fill = "grey75", alpha = 0.5) +
  annotate("rect", xmin = reg_b_start, xmax = reg_b_end, ymin = 0, ymax = Inf, fill = "grey75", alpha = 0.5) +
  geom_line(aes(y = wgs_m_median, color = "Male (WGS)"), linewidth = 1.15) +
  geom_line(aes(y = wgs_f_median, color = "Female (WGS)"), linewidth = 1.15, alpha = 0.85, linetype = "dashed") +
  annotate("text", x = (reg_a_start + reg_a_end)/2, y = 260, label = "Region A\n(Tc1)", size = 4.1, fontface = "bold", color = "#222222") +
  annotate("text", x = (reg_b_start + reg_b_end)/2, y = 260, label = "Region B\n(LINE/Jerky)", size = 4.1, fontface = "bold", color = "#222222") +
  scale_color_manual(values = c("Male (WGS)" = col_male_wgs, "Female (WGS)" = col_female_wgs)) +
  scale_y_continuous(trans = pseudo_log_trans(base = 10, sigma = 1), breaks = c(0, 2, 10, 50, 200, 500)) +
  coord_cartesian(xlim = c(0, scaffold_length_kb)) +
  scale_x_continuous(breaks = seq(0, 120, 20), expand = c(0, 0)) +
  labs(tag = "A",
       title = "WGS Depth Profile across Scaffold_2453 (Homomorphic PAR Backbone; 1:1 Male/Female Overlay)",
       y = "Median Depth (WGS, log1p scale)",
       color = "") +
  theme_classic(base_family = "Arial") +
  theme(plot.tag = element_text(size = 14, face = "plain"),
        plot.title = element_text(size = 13.5, face = "bold", color = "#111111"),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 11.5, face = "bold"),
        axis.text = element_text(size = 11, color = "black"),
        legend.position = c(0.14, 0.85),
        legend.background = element_rect(fill = alpha("white", 0.9), color = "grey80"),
        legend.text = element_text(size = 11))

# PANEL B: DArT-seq Depth (Reduced-Representation Tags)
p2 <- ggplot(data_scaff, aes(x = start / 1000)) +
  annotate("rect", xmin = reg_a_start, xmax = reg_a_end, ymin = 0, ymax = Inf, fill = "grey75", alpha = 0.5) +
  annotate("rect", xmin = reg_b_start, xmax = reg_b_end, ymin = 0, ymax = Inf, fill = "grey75", alpha = 0.5) +
  geom_line(aes(y = dart_m_median, color = "Male (DArT-seq)"), linewidth = 1.15) +
  geom_line(aes(y = dart_f_median, color = "Female (DArT-seq)"), linewidth = 1.15, alpha = 0.85, linetype = "dashed") +
  scale_color_manual(values = c("Male (DArT-seq)" = col_male_dart, "Female (DArT-seq)" = col_female_dart)) +
  scale_y_continuous(trans = pseudo_log_trans(base = 10, sigma = 1), breaks = c(0, 2, 10, 50, 200, 500)) +
  coord_cartesian(xlim = c(0, scaffold_length_kb)) +
  scale_x_continuous(breaks = seq(0, 120, 20), expand = c(0, 0)) +
  labs(tag = "B",
       title = "DArT-seq Depth Profile across Scaffold_2453 (Reduced-Representation Tags)",
       x = "Genomic Position on Scaffold_2453 (kb)",
       y = "Median Depth (DArT-seq, log1p scale)",
       color = "") +
  theme_classic(base_family = "Arial") +
  theme(plot.tag = element_text(size = 14, face = "plain"),
        plot.title = element_text(size = 13.5, face = "bold", color = "#111111"),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 11.5, face = "bold"),
        axis.text = element_text(size = 11, color = "black"),
        legend.position = c(0.14, 0.85),
        legend.background = element_rect(fill = alpha("white", 0.9), color = "grey80"),
        legend.text = element_text(size = 11))

combined_plot <- p1 / p2

ggsave("FigS4_Presentation.png", plot = combined_plot, width = 12, height = 7, dpi = 600, bg = "white")
ggsave("FigS4_Presentation.pdf", plot = combined_plot, width = 12, height = 7, bg = "white")
ggsave("FigS4.png", plot = combined_plot, width = 12, height = 7, dpi = 600, bg = "white")
ggsave("FigS4.pdf", plot = combined_plot, width = 12, height = 7, bg = "white")

file.copy("FigS4.png", "../MLST/FigS4.png", overwrite = TRUE)
file.copy("FigS4.pdf", "../MLST/FigS4.pdf", overwrite = TRUE)

cat("Successfully generated updated FigS4 (2 Panels: WGS + DArT-seq, pseudo-log scale)!\n")
