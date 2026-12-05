# Shared look for the stage-02 calibration figure (sourced by calibration_plot.R).
# Defines theme_winter(), save_winter(), and the objects calibration_plot.R uses:
# common_theme, pal_cols, col_mean.

theme_winter <- function(base_size = 11, base_family = "sans") {
  theme_bw(base_size = base_size, base_family = base_family) %+replace%
    theme(
      # Titles
      plot.title      = element_text(size = base_size + 2, face = "bold",   hjust = 0.5, margin = margin(b = 8)),
      plot.subtitle   = element_text(size = base_size,     face = "italic", hjust = 0.5, margin = margin(b = 6)),
      plot.caption    = element_text(size = base_size - 2, hjust = 1,       color = "grey40"),

      # Axes
      axis.title      = element_text(size = base_size + 1, face = "bold"),
      axis.title.x    = element_text(margin = margin(t = 6)),
      axis.title.y    = element_text(margin = margin(r = 6), angle = 90),
      axis.text       = element_text(size = base_size),
      axis.ticks      = element_line(color = "grey50", linewidth = 0.4),

      # Legend
      legend.title    = element_text(size = base_size,     face = "bold"),
      legend.text     = element_text(size = base_size - 1),
      legend.key.size = unit(0.9, "lines"),
      legend.position = "right",
      legend.background = element_blank(),
      legend.key      = element_blank(),

      # Panel / grid
      panel.grid.major = element_line(color = "grey88", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      panel.border     = element_rect(color = "grey40", fill = NA, linewidth = 0.6),

      # Facets
      strip.background = element_rect(fill = "grey92", color = "grey40", linewidth = 0.5),
      strip.text       = element_text(size = base_size, face = "bold"),

      # Spacing
      plot.margin = margin(10, 10, 10, 10)
    )
}

save_winter <- function(plot, filename, width = 8, height = 6,
                        dpi = 300, units = "in",
                        dir = "./",
                        device = "png") {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  full_path <- file.path(dir, paste0(filename, ".", device))
  ggsave(filename = full_path, plot = plot, width = width, height = height,
         units = units, dpi = dpi, device = device, bg = "white")
  message("Saved: ", full_path)
  invisible(full_path)
}

common_theme <- theme_winter()
pal_cols <- scico::scico(7, palette = "tokyo")  # same palette as the 2D posterior densities
col_mean <- pal_cols[5]                         # olive green: calibrated means + histogram
