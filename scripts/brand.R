# Plot colours and theme, read from _brand.yml so figures match the site.
# Needs ggplot2 loaded.

brand <- local({
  palette <- yaml::read_yaml("_brand.yml")$color$palette
  list(
    ink     = palette[["dark-grey"]],
    muted   = palette[["date-grey"]],
    grid    = palette[["grey"]],
    fill    = palette[["sandstone"]],
    accent  = palette[["link-blue"]],
    surface = palette[["white-smoke"]],
    white   = palette[["white"]]
  )
})

theme_brand <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = brand$grid, linewidth = 0.3),
      plot.title       = element_text(color = brand$ink, face = "bold", size = base_size + 1),
      plot.subtitle    = element_text(color = brand$muted, size = base_size - 1),
      plot.caption     = element_text(color = brand$muted, size = base_size - 3, hjust = 0),
      axis.title       = element_text(color = brand$ink),
      axis.text        = element_text(color = brand$ink),
      strip.text       = element_text(color = brand$ink, face = "bold"),
      legend.position  = "bottom"
    )
}
