library(dplyr)
library(stringr)
library(ggplot2)

# ============================================================
# Fig. S1: PTDI calculation and ranking plot
#
# Input: Source_Data_Supply_Fig.xlsx / Suppl.Fig.1
# Output directory: r_output
# ============================================================

# The first column must contain sample names such as:
# S7221-CK-1, S7221-D-1, YN836-CK-1, YN836-D-1, etc.
# Select the five phenotypic measurements by their Excel headers.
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

cells <- source_data_read("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.1", "A1:G2009")
traits <- c(
  "Primary root length",
  "Shoot fresh weight",
  "Root fresh weight",
  "Shoot dry weight",
  "Root dry weight"
)

# Resolve the sample and five trait columns by their Excel headers.
required_headers <- c(
  "Name",
  "Root length (cm/seedling)",
  "Shoot fresh weight (g/seedling)",
  "Root fresh weight (g/seedling)",
  "Shoot dry weight (g/seedling)",
  "Root dry weight (g/seedling)"
)
headers <- as.character(unlist(cells[1L, ], use.names = FALSE))
selected_columns <- match(required_headers, headers)
if (anyNA(selected_columns)) {
  stop("Missing Excel header(s): ", paste(required_headers[is.na(selected_columns)], collapse = ", "))
}
data_rows <- cells[-1L, , drop = FALSE]
df <- data_rows[, selected_columns, drop = FALSE]
for (j in seq_along(traits)) {
  df[[j + 1L]] <- source_data_num(data_rows, selected_columns[j + 1L])
}
names(df) <- c("Sample", traits)

# Extract cultivar and treatment information from sample names.
df <- df %>%
  mutate(
    Cultivar = str_extract(Sample, "^[^-]+"),
    Treatment = ifelse(str_detect(Sample, "-CK"), "CK", "D")
  )

if (anyNA(df$Cultivar)) {
  stop("Cultivar names could not be extracted from one or more samples.")
}

# ============================================================
# Calculate CK and drought-treatment means
# ============================================================
mean_df <- df %>%
  group_by(Cultivar, Treatment) %>%
  summarise(
    across(all_of(traits), mean, na.rm = TRUE),
    .groups = "drop"
  )

CK_mean <- mean_df %>%
  filter(Treatment == "CK") %>%
  select(-Treatment) %>%
  arrange(Cultivar)

D_mean <- mean_df %>%
  filter(Treatment == "D") %>%
  select(-Treatment) %>%
  arrange(Cultivar)

if (!identical(CK_mean$Cultivar, D_mean$Cultivar)) {
  stop("The cultivar sets or cultivar order differ between CK and D.")
}

if (nrow(CK_mean) == 0) {
  stop("No paired CK and D cultivar data were detected.")
}

# ============================================================
# Drought Resistance Index (DRI)
# DRI = drought-treatment mean / CK mean
# ============================================================
DRI <- CK_mean
DRI[, traits] <- D_mean[, traits] / CK_mean[, traits]

if (any(!is.finite(as.matrix(DRI[, traits])))) {
  stop("The DRI table contains non-finite values; check for zero CK means.")
}

# ============================================================
# Membership function
# ============================================================
membership <- DRI

membership[, traits] <- lapply(DRI[, traits], function(x) {
  value_range <- max(x) - min(x)

  if (value_range == 0) {
    stop("At least one trait has no variation among cultivars.")
  }

  (x - min(x)) / value_range
})

# ============================================================
# Principal component analysis (PCA)
# ============================================================
pca <- prcomp(
  membership[, traits],
  center = TRUE,
  scale. = TRUE
)

variance <- pca$sdev^2
variance_ratio <- variance / sum(variance)
cum <- cumsum(variance_ratio)

# Retain sufficient PCs to explain at least 85% of total variance.
m <- which(cum >= 0.85)[1]

loading <- abs(pca$rotation[, 1:m, drop = FALSE])

weight <- rowSums(
  sweep(
    loading,
    2,
    variance_ratio[1:m],
    "*"
  )
)

weight <- weight / sum(weight)

# ============================================================
# Plant drought tolerance index (PTDI)
# ============================================================
PTDI <- as.vector(
  as.matrix(membership[, traits]) %*% weight
)

result <- data.frame(
  Cultivar = membership$Cultivar,
  PTDI = PTDI
) %>%
  arrange(desc(PTDI)) %>%
  mutate(Rank = row_number())

# Validate the ranking before plotting.
stopifnot(
  nrow(result) == nrow(CK_mean),
  !anyNA(result$PTDI),
  !anyDuplicated(result$Cultivar),
  all(diff(result$PTDI) <= 0)
)

# ============================================================
# Export calculation results
# ============================================================
dir.create("r_output", showWarnings = FALSE, recursive = TRUE)

write.csv(
  CK_mean,
  "r_output/CK_mean.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  D_mean,
  "r_output/D_mean.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  DRI,
  "r_output/DRI.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  membership,
  "r_output/Membership.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  data.frame(Trait = traits, Weight = weight),
  "r_output/Trait_weight.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  result,
  "r_output/PTDI.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ============================================================
# PTDI ranking plot
# ============================================================
highlight_cultivars <- c("S7221", "YN836")

if (!all(highlight_cultivars %in% result$Cultivar)) {
  stop("S7221 or YN836 is absent from the calculated PTDI results.")
}

plot_df <- result %>%
  mutate(
    Plot_order = row_number(),
    Highlight = Cultivar %in% highlight_cultivars
  )

s7221 <- plot_df %>% filter(Cultivar == "S7221")
yn836 <- plot_df %>% filter(Cultivar == "YN836")

# Annotation offsets are defined from the actual PTDI range so that no
# calculated value is changed and labels remain visible.
ptdi_range <- diff(range(plot_df$PTDI))
if (ptdi_range == 0) {
  ptdi_range <- 1
}

y_lower <- max(0, min(plot_df$PTDI) - 0.05 * ptdi_range)
y_upper <- max(plot_df$PTDI) + 0.16 * ptdi_range

p <- ggplot(plot_df, aes(x = Plot_order, y = PTDI)) +
  geom_point(
    data = subset(plot_df, !Highlight),
    color = "#D8CAE0",
    size = 3.0,
    alpha = 0.90
  ) +
  geom_point(
    data = subset(plot_df, Highlight),
    color = "#E41A1C",
    size = 3.8
  ) +
  geom_segment(
    x = s7221$Plot_order,
    xend = s7221$Plot_order + 8,
    y = s7221$PTDI + 0.01 * ptdi_range,
    yend = s7221$PTDI + 0.08 * ptdi_range,
    color = "#4D4948",
    linewidth = 0.8
  ) +
  annotate(
    "text",
    x = s7221$Plot_order + 10,
    y = s7221$PTDI + 0.095 * ptdi_range,
    label = "S7221",
    hjust = 0,
    size = 6,
    family = "sans"
  ) +
  geom_segment(
    x = yn836$Plot_order,
    xend = yn836$Plot_order + 8,
    y = yn836$PTDI + 0.01 * ptdi_range,
    yend = yn836$PTDI + 0.07 * ptdi_range,
    color = "#4D4948",
    linewidth = 0.8
  ) +
  annotate(
    "text",
    x = yn836$Plot_order + 10,
    y = yn836$PTDI + 0.085 * ptdi_range,
    label = "YN836",
    hjust = 0,
    size = 6,
    family = "sans"
  ) +
  scale_x_continuous(
    breaks = NULL,
    expand = expansion(mult = c(0.04, 0.17))
  ) +
  scale_y_continuous(
    limits = c(y_lower, y_upper),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = "Variety",
    y = "Plant drought tolerance index"
  ) +
  theme_classic(base_size = 18, base_family = "sans") +
  theme(
    axis.title.x = element_text(
      size = 19,
      margin = margin(t = 12)
    ),
    axis.title.y = element_text(
      size = 19,
      margin = margin(r = 12)
    ),
    axis.text.y = element_text(
      size = 15,
      color = "black"
    ),
    axis.ticks.x = element_blank(),
    axis.line = element_line(
      color = "black",
      linewidth = 0.8
    ),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.8
    ),
    plot.margin = margin(16, 22, 12, 14)
  ) +
  coord_cartesian(clip = "off")

print(p)

# Editable vector PDF
ggsave(
  filename = "r_output/PTDI_ranking.pdf",
  plot = p,
  device = cairo_pdf,
  width = 8,
  height = 6
)

# High-resolution PNG
ggsave(
  filename = "r_output/PTDI_ranking_600dpi.png",
  plot = p,
  width = 8,
  height = 6,
  dpi = 600,
  bg = "white"
)

# ============================================================
# Console summary
# ============================================================
print(result)
print(data.frame(Trait = traits, Weight = weight))

cat("Retained PCs:", m, "\n")
cat("Cumulative variance:", cum[m], "\n")
cat("Input rows:", nrow(df), "\n")
cat("Cultivars:", nrow(result), "\n")
cat("Highest PTDI:", result$Cultivar[1], result$PTDI[1], "\n")
cat(
  "Lowest PTDI:",
  result$Cultivar[nrow(result)],
  result$PTDI[nrow(result)],
  "\n"
)
cat("PDF: r_output/PTDI_ranking.pdf\n")
cat("PNG: r_output/PTDI_ranking_600dpi.png\n")
