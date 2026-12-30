library(ggplot2)
library(dplyr)
library(stringr)
library(grid)

# ============================================================
# Fig. S1: five phenotype comparisons under drought treatment
# S7221 = Tolerant; YN836 = Sensitive; n = 4 per group
# ============================================================

command_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", command_args, value = TRUE)

if (length(file_arg) == 1) {
  script_path <- normalizePath(
    sub("^--file=", "", file_arg),
    winslash = "/",
    mustWork = TRUE
  )
  script_dir <- dirname(script_path)
} else {
  script_dir <- getwd()
}

setwd(script_dir)

source_data_script_dir <- local({
  paths <- unlist(lapply(rev(sys.frames()), function(frame) frame$ofile),
                  use.names = FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
  paths <- paths[file.exists(paths)]
  directory <- if (length(paths)) dirname(paths[1L]) else getwd()
  normalizePath(directory, winslash = "/", mustWork = TRUE)
})

source_data_read <- function(book, sheet, range) {
  directory <- Sys.getenv("SOURCE_DATA_DIR", unset = dirname(source_data_script_dir))
  workbook <- file.path(directory, book)
  if (!file.exists(workbook)) stop("Original workbook not found: ", workbook)
  if (!requireNamespace("readxl", quietly = TRUE)) {
    # Use the existing local R library when it is outside the default search path.
    local_library <- file.path(Sys.getenv("USERPROFILE"), "Documents", "Codex",
                               "2026-10-09", "new-chat", "library")
    if (dir.exists(local_library)) {
      original_paths <- .libPaths()
      on.exit(.libPaths(original_paths), add = TRUE)
      .libPaths(c(local_library, original_paths))
    }
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("The readxl R package is required. Install it with install.packages('readxl').")
    }
  }
  # A temporary copy allows the ZIP reader to handle Windows paths containing non-ASCII characters.
  local_copy <- tempfile(fileext = ".xlsx")
  on.exit(unlink(local_copy), add = TRUE)
  if (!file.copy(workbook, local_copy)) stop("Cannot read workbook: ", workbook)
  cells <- readxl::read_excel(local_copy, sheet = sheet, range = range,
                               col_names = FALSE, col_types = "text", .name_repair = "minimal")
  as.data.frame(cells, check.names = FALSE)
}

source_data_num <- function(cells, column) {
  value <- suppressWarnings(as.numeric(cells[[column]]))
  if (any(!is.finite(value))) stop("Expected a numeric observation in source column ", column)
  value
}

five_traits <- c(
  "Root length (cm/seedling)",
  "Shoot fresh weight (g/seedling)",
  "Root fresh weight (g/seedling)",
  "Shoot dry weight (g/seedling)",
  "Root dry weight (g/seedling)"
)

input_used <- "Source_Data_Supply_Fig.xlsx / Suppl.Fig.1"
cells <- source_data_read("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.1", "A1:G2009")
raw_data <- cells[-1L, , drop = FALSE]
names(raw_data) <- as.character(unlist(cells[1L, ], use.names = FALSE))

required_columns <- c("Name", five_traits)
if (!all(required_columns %in% names(raw_data))) {
  stop("The input column names do not match the supplied workbook.")
}

raw_data <- raw_data[, required_columns, drop = FALSE]

# Only the four drought-treatment replicates from each cultivar are used.
plot_data <- raw_data %>%
  filter(str_detect(Name, "^(S7221|YN836)-D[1-4]$")) %>%
  mutate(
    Cultivar = str_extract(Name, "^[^-]+"),
    Group = case_when(
      Cultivar == "S7221" ~ "Tolerant",
      Cultivar == "YN836" ~ "Sensitive",
      TRUE ~ NA_character_
    ),
    Group = factor(Group, levels = c("Tolerant", "Sensitive"))
  ) %>%
  arrange(Group, Name)

for (trait in five_traits) {
  column <- match(trait, names(plot_data))
  plot_data[[trait]] <- source_data_num(plot_data, column)
}

expected_samples <- c(
  "S7221-D1", "S7221-D2", "S7221-D3", "S7221-D4",
  "YN836-D1", "YN836-D2", "YN836-D3", "YN836-D4"
)

stopifnot(
  nrow(plot_data) == 8,
  setequal(plot_data$Name, expected_samples),
  all(table(plot_data$Group) == 4),
  !anyNA(plot_data[, five_traits])
)

# ============================================================
# One-way ANOVA followed by a two-sided Fisher's LSD comparison
# using the pooled residual mean square from the ANOVA.
# ============================================================
fisher_lsd_two_groups <- function(data, response) {
  analysis_data <- data.frame(
    Group = data$Group,
    Value = data[[response]]
  )

  fit <- aov(Value ~ Group, data = analysis_data)
  anova_table <- summary(fit)[[1]]
  mse <- anova_table["Residuals", "Mean Sq"]
  residual_df <- anova_table["Residuals", "Df"]

  means <- analysis_data %>%
    group_by(Group) %>%
    summarise(n = n(), mean = mean(Value), .groups = "drop")

  difference <- means$mean[1] - means$mean[2]
  standard_error <- sqrt(mse * (1 / means$n[1] + 1 / means$n[2]))
  t_value <- difference / standard_error
  p_value <- 2 * pt(abs(t_value), df = residual_df, lower.tail = FALSE)

  if (p_value < 0.05) {
    letters <- if (means$mean[1] >= means$mean[2]) {
      c("a", "b")
    } else {
      c("b", "a")
    }
  } else {
    letters <- c("a", "a")
  }

  list(
    anova_p = anova_table["Group", "Pr(>F)"],
    lsd_p = p_value,
    letters = data.frame(
      Group = factor(
        c("Tolerant", "Sensitive"),
        levels = c("Tolerant", "Sensitive")
      ),
      Letter = letters
    )
  )
}

tests <- lapply(five_traits, function(trait) {
  fisher_lsd_two_groups(plot_data, trait)
})
names(tests) <- five_traits

statistics <- data.frame(
  Trait = five_traits,
  ANOVA_P = vapply(tests, function(x) x$anova_p, numeric(1)),
  Fisher_LSD_two_sided_P = vapply(tests, function(x) x$lsd_p, numeric(1))
)

# ============================================================
# Figure settings
# ============================================================
group_colors <- c(
  "Tolerant" = "#C7A4C2",
  "Sensitive" = "#93C1D2"
)

root_dry_range <- range(plot_data[["Root dry weight (g/seedling)"]])
root_dry_span <- max(diff(root_dry_range), 0.001)
root_dry_limits <- root_dry_range + root_dry_span * c(-0.15, 0.35)

panel_settings <- list(
  list(
    trait = "Root length (cm/seedling)",
    y_title = "Root length (cm/seedlings)",
    label = "b",
    limits = c(12, 21),
    breaks = seq(12, 20, by = 2),
    offset = 0.65
  ),
  list(
    trait = "Shoot fresh weight (g/seedling)",
    y_title = "Shoot fresh weight (g/seedlings)",
    label = "c",
    limits = c(0.50, 1.08),
    breaks = seq(0.5, 1.0, by = 0.1),
    offset = 0.045
  ),
  list(
    trait = "Root fresh weight (g/seedling)",
    y_title = "Root fresh weight (g/seedlings)",
    label = "d",
    limits = c(0.20, 0.42),
    breaks = seq(0.20, 0.40, by = 0.05),
    offset = 0.018
  ),
  list(
    trait = "Shoot dry weight (g/seedling)",
    y_title = "Shoot dry weight (g/seedlings)",
    label = "e",
    limits = c(0.076, 0.137),
    breaks = c(0.08, 0.10, 0.12),
    offset = 0.004
  ),
  list(
    trait = "Root dry weight (g/seedling)",
    y_title = "Root dry weight (g/seedling)",
    label = "f",
    limits = root_dry_limits,
    breaks = pretty(root_dry_limits, n = 5),
    offset = 0.12 * root_dry_span
  )
)

make_boxplot <- function(setting) {
  trait <- setting$trait

  annotation <- plot_data %>%
    group_by(Group) %>%
    summarise(y = max(.data[[trait]]), .groups = "drop") %>%
    left_join(tests[[trait]]$letters, by = "Group") %>%
    mutate(y = y + setting$offset)

  ggplot(plot_data, aes(x = Group, y = .data[[trait]], fill = Group)) +
    geom_boxplot(
      width = 0.42,
      linewidth = 0.8,
      color = "#2B2929",
      outlier.shape = NA
    ) +
    geom_point(
      position = position_jitter(width = 0.035, height = 0, seed = 7221),
      shape = 21,
      size = 2.6,
      stroke = 0.5,
      color = "white",
      alpha = 0.50
    ) +
    geom_text(
      data = annotation,
      aes(x = Group, y = y, label = Letter),
      inherit.aes = FALSE,
      size = 6.4,
      family = "sans",
      color = "black"
    ) +
    scale_fill_manual(values = group_colors, guide = "none") +
    scale_y_continuous(
      limits = setting$limits,
      breaks = setting$breaks,
      expand = expansion(mult = c(0, 0))
    ) +
    labs(x = NULL, y = setting$y_title) +
    annotate(
      "text",
      x = -Inf,
      y = Inf,
      label = setting$label,
      hjust = 1.7,
      vjust = 1.15,
      size = 8,
      fontface = "bold",
      family = "sans"
    ) +
    coord_cartesian(clip = "off") +
    theme_bw(base_size = 15, base_family = "sans") +
    theme(
      panel.grid.major = element_line(color = "#E5E5E5", linewidth = 0.6),
      panel.grid.minor = element_line(color = "#F1F1F1", linewidth = 0.4),
      panel.border = element_rect(
        color = "#2B2929",
        fill = NA,
        linewidth = 0.95
      ),
      axis.title.y = element_text(size = 15.5, margin = margin(r = 9)),
      axis.text.x = element_text(
        size = 15,
        color = "black",
        margin = margin(t = 6)
      ),
      axis.text.y = element_text(size = 12.5, color = "black"),
      axis.ticks = element_blank(),
      plot.margin = margin(20, 12, 12, 30)
    )
}

plots <- lapply(panel_settings, make_boxplot)

# ============================================================
# Export five-panel figure
# Top row: b-d; bottom row: e-f centered.
# ============================================================
dir.create("output/pdf", recursive = TRUE, showWarnings = FALSE)
dir.create("output/png", recursive = TRUE, showWarnings = FALSE)
dir.create("output/data", recursive = TRUE, showWarnings = FALSE)

pdf_path <- "output/pdf/FigS1_tolerant_sensitive_5_traits.pdf"
png_path <- "output/png/FigS1_tolerant_sensitive_5_traits_600dpi.png"

draw_five_panels <- function() {
  grid.newpage()
  pushViewport(
    viewport(
      layout = grid.layout(
        nrow = 2,
        ncol = 6,
        heights = unit(c(1, 1), "null"),
        widths = unit(rep(1, 6), "null")
      )
    )
  )

  print(plots[[1]], vp = viewport(layout.pos.row = 1, layout.pos.col = 1:2))
  print(plots[[2]], vp = viewport(layout.pos.row = 1, layout.pos.col = 3:4))
  print(plots[[3]], vp = viewport(layout.pos.row = 1, layout.pos.col = 5:6))
  print(plots[[4]], vp = viewport(layout.pos.row = 2, layout.pos.col = 2:3))
  print(plots[[5]], vp = viewport(layout.pos.row = 2, layout.pos.col = 4:5))
}

cairo_pdf(
  filename = pdf_path,
  width = 15,
  height = 9.5,
  family = "sans",
  onefile = TRUE
)
draw_five_panels()
dev.off()

png(
  filename = png_path,
  width = 15,
  height = 9.5,
  units = "in",
  res = 600,
  type = "cairo",
  bg = "white"
)
draw_five_panels()
dev.off()

write.csv(
  plot_data[, c("Name", "Cultivar", "Group", five_traits)],
  "output/data/FigS1_tolerant_sensitive_5_traits_source_data.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  statistics,
  "output/data/FigS1_tolerant_sensitive_5_traits_statistics.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

cat("Input used:", input_used, "\n")
cat("Samples plotted:", paste(plot_data$Name, collapse = ", "), "\n")
cat("Replicates per group:", paste(table(plot_data$Group), collapse = ", "), "\n")
print(statistics)
cat("PDF:", normalizePath(pdf_path, winslash = "/"), "\n")
cat("PNG:", normalizePath(png_path, winslash = "/"), "\n")
