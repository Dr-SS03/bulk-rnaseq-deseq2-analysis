# =============================================================================
# utils/plot_themes.R
# Shared ggplot2 themes and colour palettes for all analysis scripts.
# Source this file at the top of each plotting script.
# =============================================================================

library(ggplot2)
library(RColorBrewer)

# ─────────────────────────────────────────────
# Colour palettes
# ─────────────────────────────────────────────

# Treatment colours (consistent across all plots)
TREATMENT_COLS <- c(
  "untreated"     = "#4e9af1",   # Blue
  "dexamethasone" = "#e05c3a"    # Red-orange
)

# Cell-line colours
CELL_LINE_COLS <- setNames(
  RColorBrewer::brewer.pal(4, "Set2"),
  c("N61311", "N052611", "N080611", "N061011")
)

# DE direction colours
DE_COLS <- c(
  "up"                    = "#e05c3a",
  "down"                  = "#2a9d8f",
  "significant_small_lfc" = "#f4a261",
  "not_significant"       = "grey70",
  "excluded"              = "grey90"
)

# ─────────────────────────────────────────────
# Custom ggplot2 theme
# ─────────────────────────────────────────────
theme_rnaseq <- function(base_size = 12, base_family = "sans") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      # Panel
      panel.grid.major   = element_line(colour = "grey92", linewidth = 0.4),
      panel.grid.minor   = element_blank(),
      panel.border       = element_rect(colour = "grey20", fill = NA,
                                        linewidth = 0.6),

      # Axes
      axis.title         = element_text(size = base_size * 0.9, colour = "grey20"),
      axis.text          = element_text(size = base_size * 0.8, colour = "grey30"),
      axis.ticks         = element_line(colour = "grey40", linewidth = 0.4),
      axis.line          = element_blank(),   # border covers this

      # Legend
      legend.title       = element_text(size = base_size * 0.85, face = "bold"),
      legend.text        = element_text(size = base_size * 0.8),
      legend.key.size    = unit(0.9, "lines"),
      legend.background  = element_blank(),
      legend.position    = "right",

      # Title & subtitle
      plot.title         = element_text(size = base_size * 1.1, face = "bold",
                                        hjust = 0, margin = margin(b = 4)),
      plot.subtitle      = element_text(size = base_size * 0.9, colour = "grey50",
                                        hjust = 0, margin = margin(b = 8)),
      plot.caption       = element_text(size = base_size * 0.75, colour = "grey60",
                                        hjust = 1),
      plot.margin        = margin(10, 15, 10, 10),

      # Strip (for facets)
      strip.background   = element_rect(fill = "grey95", colour = "grey80"),
      strip.text         = element_text(size = base_size * 0.85, face = "bold")
    )
}
