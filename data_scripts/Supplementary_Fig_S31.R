options(stringsAsFactors = FALSE, digits = 15)
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr)})


out_dir <- "C:/Users/AERO/Documents/Codex/2026-10-12/new-chat/outputs/FigS22_20261113_v2"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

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

source_data_columns <- function(book, sheet, range, columns, numeric) {
  cells <- source_data_read(book, sheet, range)
  stopifnot(ncol(cells) == length(columns))
  for (i in numeric) cells[[i]] <- source_data_num(cells, i)
  names(cells) <- columns
  cells
}

dat <- source_data_columns("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.31", "A2:E46",
  c("Sample", "CK", "Caffeic_acid", "Cinnamic_acid", "Phenylalanine"), 2:5)
dat$Time <- as.integer(sub("h-.*$", "", dat$Sample))

times <- c(4, 8, 12, 24, 48)
treatment_levels <- c("CK", "Caffeic acid", "Phenylalanine", "Cinnamic acid")

stopifnot(
  nrow(dat) == 45L,
  isTRUE(all.equal(as.numeric(sort(unique(dat$Time))), times)),
  all(table(dat$Time) == 9L),
  !anyNA(dat)
)

long <- dat %>%
  pivot_longer(
    c(CK, Caffeic_acid, Phenylalanine, Cinnamic_acid),
    names_to = "Treatment", values_to = "OD600"
  ) %>%
  mutate(
    Treatment = recode(
      Treatment,
      Caffeic_acid = "Caffeic acid",
      Cinnamic_acid = "Cinnamic acid"
    ),
    Treatment = factor(Treatment, levels = treatment_levels)
  )
stopifnot(all(table(long$Time, long$Treatment) == 9L))

summary_df <- long %>%
  group_by(Time, Treatment) %>%
  summarise(n = n(), mean = mean(OD600), sd = sd(OD600),
            sem = sd / sqrt(n), .groups = "drop")

anova_list <- list(); comparison_list <- list()
for (tm in times) {
  current <- filter(long, Time == tm)
  fit <- aov(OD600 ~ Treatment, data = current)
  tab <- summary(fit)[[1]]
  omnibus_p <- tab[["Pr(>F)"]][1]
  df_error <- df.residual(fit)
  mse <- deviance(fit) / df_error

  anova_list[[as.character(tm)]] <- data.frame(
    Time = tm, df_treatment = tab$Df[1], df_error = df_error,
    F_value = tab[["F value"]][1], p_value = omnibus_p, residual_MSE = mse
  )

  ck <- current$OD600[current$Treatment == "CK"]
  for (tr in treatment_levels[-1]) {
    x <- current$OD600[current$Treatment == tr]
    se_diff <- sqrt(mse * (1 / length(x) + 1 / length(ck)))
    mean_diff <- mean(x) - mean(ck)
    t_value <- mean_diff / se_diff
    comparison_list[[paste(tm, tr, sep = "_")]] <- data.frame(
      Time = tm, Treatment = tr, Comparison = paste(tr, "vs CK"),
      n_treatment = length(x), n_CK = length(ck),
      mean_treatment = mean(x), mean_CK = mean(ck),
      mean_difference = mean_diff, pooled_MSE = mse, df = df_error,
      t_value = t_value,
      p_raw = 2 * pt(abs(t_value), df = df_error, lower.tail = FALSE),
      ANOVA_p = omnibus_p
    )
  }
}

anova_df <- bind_rows(anova_list)
comparison_df <- bind_rows(comparison_list) %>%
  mutate(
    p_adj_BH = p.adjust(p_raw, method = "BH"),
    protected_LSD_significant = ANOVA_p < 0.05 & p_adj_BH < 0.05,
    significance = case_when(
      protected_LSD_significant & p_adj_BH < 0.001 ~ "***",
      protected_LSD_significant & p_adj_BH < 0.01 ~ "**",
      protected_LSD_significant & p_adj_BH < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

palette <- c(
  CK = "#4D4D4D",
  `Caffeic acid` = "#3F77B5",
  Phenylalanine = "#D98C3F",
  `Cinnamic acid` = "#8A6BBE"
)
shapes <- c(CK = 16, `Caffeic acid` = 17, Phenylalanine = 15, `Cinnamic acid` = 18)

time_top <- summary_df %>% group_by(Time) %>%
  summarise(top = max(mean + sem), .groups = "drop")
ann <- comparison_df %>% filter(significance != "") %>%
  left_join(time_top, by = "Time") %>%
  mutate(
    rank = match(Treatment, treatment_levels[-1]),
    x = Time + c(`Caffeic acid` = -0.7, Phenylalanine = 0,
                 `Cinnamic acid` = 0.7)[Treatment],
    y = top + 0.025 + 0.025 * (rank - 1)
  )
y_max <- max(c(summary_df$mean + summary_df$sem, ann$y), na.rm = TRUE) + 0.045

p <- ggplot(
  summary_df,
  aes(Time, mean, color = Treatment, shape = Treatment, group = Treatment)
) +
  geom_line(linewidth = 1.15) +
  geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem),
                width = 0.75, linewidth = 0.7) +
  geom_point(size = 3.2, stroke = 0.8) +
  geom_text(data = ann, aes(x, y, label = significance, color = Treatment),
            inherit.aes = FALSE, fontface = "bold", size = 4.6,
            show.legend = FALSE) +
  scale_color_manual(values = palette, drop = FALSE) +
  scale_shape_manual(values = shapes, drop = FALSE) +
  scale_x_continuous(breaks = times, limits = c(2.5, 49.5),
                     expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(limits = c(0, y_max), expand = expansion(mult = c(0, 0.01))) +
  labs(
    x = "Time (h)", y = expression(OD[600]), color = NULL, shape = NULL,
    caption = paste0(
      "Data are mean +/- SEM (n = 9). At each time point, treatments were assessed by one-way ANOVA,\n",
      "followed by protected two-sided Fisher's LSD comparisons versus CK. Benjamini-Hochberg FDR correction\n",
      "was applied across 15 planned comparisons. *** adjusted P < 0.001; ** adjusted P < 0.01; * adjusted P < 0.05."
    )
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.7),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    legend.position = "top", legend.direction = "horizontal",
    legend.justification = "left", legend.box.just = "left",
    legend.key.width = grid::unit(1.2, "cm"),
    plot.caption = element_text(size = 9, hjust = 0, lineheight = 1.08,
                                margin = margin(t = 12)),
    plot.margin = margin(12, 18, 12, 12),
    plot.background = element_rect(fill = "white", color = NA)
  )

write.csv(dat, file.path(out_dir, "FigS22_real_input_data.csv"), row.names = FALSE)
write.csv(summary_df, file.path(out_dir, "FigS22_mean_SEM.csv"), row.names = FALSE)
write.csv(anova_df, file.path(out_dir, "FigS22_one_way_ANOVA.csv"), row.names = FALSE)
write.csv(comparison_df, file.path(out_dir, "FigS22_Fisher_LSD_vs_CK_BH_FDR.csv"), row.names = FALSE)

ggsave(file.path(out_dir, "FigS22_E_ludwigii_growth_curve_editable.pdf"),
       p, width = 9.2, height = 6.9, device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "FigS22_E_ludwigii_growth_curve_300dpi.png"),
       p, width = 9.2, height = 6.9, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "FigS22_E_ludwigii_growth_curve_600dpi.png"),
       p, width = 9.2, height = 6.9, dpi = 600, bg = "white")

cat("\nANOVA results:\n"); print(anova_df, row.names = FALSE)
cat("\nProtected Fisher LSD versus CK with BH-FDR correction:\n")
print(comparison_df, row.names = FALSE)
