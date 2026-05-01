library(ggplot2)
library(dplyr)
library(readr)

SIZE_LEVELS <- c("Tiny", "Small", "Intermediate", "Large", "Bulky")

SIZE_COLORS <- c(
  "Tiny"         = "#fdbe85",
  "Small"        = "#fd8d3c",
  "Intermediate" = "#e6550d",
  "Large"        = "#a63603",
  "Bulky"        = "#7f2704"
)

measurement_data <- read_tsv("measurements/angles.tsv") %>%
  mutate(
    size_class = factor(size_class, levels = SIZE_LEVELS),
    angle = ((angle + 180) %% 360) - 180
  )

base_theme <- theme_minimal(base_size = 14) +
  theme(
    panel.background = element_rect(fill = "#bdbdbd", color = NA),
    plot.background  = element_rect(fill = "#bdbdbd", color = NA),
    panel.grid.major.x = element_line(color = "#dddddd", linetype = "dotted"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    legend.position   = c(0.2, 0.8),
    legend.background = element_rect(fill = "white", color = "black"),
    plot.title = element_text(hjust = 0.5)
  )

dihedral_plot <- ggplot(measurement_data, aes(x = angle, color = size_class)) +
  geom_density(size = 1.2, adjust = 1.2) +
  scale_color_manual(values = SIZE_COLORS) +
  scale_x_continuous(limits = c(-180, 180), breaks = seq(-180, 180, by = 50)) +
  labs(
    title = paste0("Tripeptide (XRX) in Helix (n = ", nrow(measurement_data), ")"),
    x = "Angle between adjacent C-alpha → Centroid vectors [°]",
    y = "Norm. Freq. [A.U.]",
    color = NULL
  ) +
  base_theme

ggsave("measurements/angle_plot.png", plot = dihedral_plot, width = 10, height = 6, dpi = 300)
print(dihedral_plot)
