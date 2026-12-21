# Create a pema hex sticker illustrating shrinkage in meta-regression.
# The values below are schematic and are used only to draw the illustration.

library(ggplot2)
library(hexSticker)

blue <- "#035BAE"
rose <- "#B83575"
coral <- "#F3395C"
purple <- "#67187D"
slate <- "#3B4755"
paper <- "#FFF9F0"

effects <- data.frame(
  estimate = c(-0.82, 0.58, 1.02, -0.48),
  lower = c(-1.38, 0.08, 0.48, -1.04),
  upper = c(-0.26, 1.08, 1.56, 0.08),
  shrunk = c(-0.25, 0.18, 0.31, -0.15),
  stringsAsFactors = FALSE
)
effects$y <- rev(seq_len(nrow(effects)))

p <- ggplot(effects) +
  # Zero is the reference; each colored point is aligned with its open point.
  geom_vline(xintercept = 0, color = blue, linewidth = 0.9) +
  geom_segment(
    aes(x = lower, xend = upper, y = y, yend = y),
    color = slate,
    linewidth = 1.5,
    lineend = "round"
  ) +
  geom_point(
    aes(x = estimate, y = y),
    shape = 21,
    size = 4,
    stroke = 1.2,
    fill = paper,
    color = rose
  ) +
  geom_point(
    aes(x = shrunk, y = y),
    shape = 21,
    size = 3.2,
    stroke = 0.7,
    fill = coral,
    color = coral
  ) +
  coord_cartesian(
    xlim = c(-1.65, 1.65),
    ylim = c(0.35, 4.65),
    expand = FALSE,
    clip = "off"
  ) +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.margin = margin(0, 0, 0, 0)
  )

hexSticker::sticker(
  subplot = p,
  package = "pema",
  s_x = 1,
  s_y = 1.12,
  s_width = 1.72,
  s_height = 1.18,
  p_x = 1,
  p_y = 0.36,
  p_size = 27,
  p_color = slate,
  p_family = "sans",
  p_fontface = "bold",
  h_fill = paper,
  h_color = purple,
  h_size = 2,
  filename = "pema_hex.png",
  dpi = 600
)
