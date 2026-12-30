options(stringsAsFactors = FALSE, digits = 15)
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr)})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript Fig.3h.R [output_directory]")
out_dir <- if (length(args)) args[1L] else "Fig3h_5_timepoints_significance_results"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# User-supplied OD600 measurements. Each time point has three replicate columns.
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

cells <- source_data_read("Source_Data_Fig.xlsx", "Fig.3h", "A2:S16")
hours <- sub("h$", "", as.character(unlist(cells[1, 5:19], use.names = FALSE)))
reps <- ave(seq_along(hours), hours, FUN = seq_along)
wide <- cells[-1, , drop = FALSE]
for (j in 1:3) {
  previous_label <- cummax(ifelse(is.na(wide[[j]]), 0L, seq_len(nrow(wide))))
  stopifnot(all(previous_label > 0L))
  wide[[j]] <- wide[[j]][previous_label]
}
for (j in 5:19) wide[[j]] <- source_data_num(wide, j)
names(wide) <- c("Genus", "Species", "Strain", "Treatment", paste0("T", hours, "_R", reps))

times <- c(0, 8, 24, 48, 72)
treatment_levels <- c("CK", "10 mM prebiotic")
stopifnot(
  nrow(wide) == 14L,
  anyDuplicated(wide[c("Strain", "Treatment")]) == 0L,
  identical(names(wide)[-(1:4)], paste0(
    "T", rep(times, each = 3L), "_R", rep(1:3, times = length(times))
  ))
)
dat <- wide %>%
  pivot_longer(
    cols = -c(Genus, Species, Strain, Treatment),
    names_to = c("Time", "Replicate"),
    names_pattern = "^T([0-9]+)_R([0-9]+)$",
    names_transform = list(Time = as.integer, Replicate = as.integer),
    values_to = "OD600"
  ) %>%
  mutate(FullName = paste(Genus, Species, Strain)) %>%
  select(Genus, Species, Strain, FullName, Treatment, Time, Replicate, OD600)

stopifnot(
  nrow(dat) == 210L,
  all(is.finite(dat$OD600)),
  anyDuplicated(dat[c("Strain", "Treatment", "Time", "Replicate")]) == 0L,
  isTRUE(all.equal(as.numeric(sort(unique(dat$Time))), times)),
  identical(sort(unique(dat$Replicate)), 1:3),
  identical(sort(unique(dat$Treatment)), sort(treatment_levels)),
  length(unique(dat$Strain)) == 7L,
  !anyNA(dat)
)

dat <- dat %>%
  mutate(
    Treatment = factor(Treatment, levels = treatment_levels),
    StrainLabel = FullName,
    Panel = if_else(Genus == "Enterobacter", "Enterobacter strains", "Other strains")
  )

# The supplied table contains three observations per strain x treatment x time point.
replicate_check <- dat %>% count(StrainLabel, Treatment, Time, name = "n")
stopifnot(all(replicate_check$n == 3L))

summary_df <- dat %>%
  group_by(Panel, Genus, Species, Strain, StrainLabel, Time, Treatment) %>%
  summarise(n = n(), mean = mean(OD600), sd = sd(OD600),
            sem = sd / sqrt(n), .groups = "drop")

# Preserve the statistical logic of the supplied script:
# one-way ANOVA at each strain x time point, Fisher LSD versus CK using the
# pooled ANOVA residual variance, BH correction across all comparisons, and
# protected significance requiring both omnibus ANOVA P < 0.05 and adjusted P < 0.05.
anova_list <- list()
comparison_list <- list()
for (strain_name in unique(dat$StrainLabel)) {
  for (tm in times) {
    current <- filter(dat, StrainLabel == strain_name, Time == tm)
    fit <- aov(OD600 ~ Treatment, data = current)
    tab <- summary(fit)[[1]]
    omnibus_p <- tab[["Pr(>F)"]][1]
    df_error <- df.residual(fit)
    mse <- deviance(fit) / df_error

    anova_list[[paste(strain_name, tm, sep = "_")]] <- data.frame(
      StrainLabel = strain_name, Time = tm,
      df_treatment = tab$Df[1], df_error = df_error,
      F_value = tab[["F value"]][1], p_value = omnibus_p,
      residual_MSE = mse
    )

    ck <- current$OD600[current$Treatment == "CK"]
    x <- current$OD600[current$Treatment == "10 mM prebiotic"]
    se_diff <- sqrt(mse * (1 / length(x) + 1 / length(ck)))
    mean_diff <- mean(x) - mean(ck)
    t_value <- mean_diff / se_diff
    p_raw <- 2 * pt(abs(t_value), df = df_error, lower.tail = FALSE)

    # With exactly two groups, the ANOVA and pooled-variance Fisher LSD P values
    # must agree. Stop immediately if they do not.
    if (abs(p_raw - omnibus_p) > 1e-10) {
      stop("ANOVA/Fisher LSD mismatch for ", strain_name, " at ", tm, " h")
    }

    comparison_list[[paste(strain_name, tm, sep = "_")]] <- data.frame(
      StrainLabel = strain_name, Time = tm,
      Treatment = "10 mM prebiotic",
      Comparison = "10 mM prebiotic vs CK",
      n_treatment = length(x), n_CK = length(ck),
      mean_treatment = mean(x), mean_CK = mean(ck),
      mean_difference = mean_diff, pooled_MSE = mse, df = df_error,
      t_value = t_value, p_raw = p_raw, ANOVA_p = omnibus_p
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

# Reattach panel and taxonomic information for reporting and annotations.
strain_info <- dat %>%
  distinct(Panel, Genus, Species, Strain, StrainLabel)
anova_df <- left_join(anova_df, strain_info, by = "StrainLabel") %>%
  select(Panel, Genus, Species, Strain, everything())
comparison_df <- left_join(comparison_df, strain_info, by = "StrainLabel") %>%
  select(Panel, Genus, Species, Strain, everything())

write.csv(dat, file.path(out_dir, "strain_growth_raw_long_used_by_R.csv"), row.names = FALSE)
write.csv(summary_df, file.path(out_dir, "strain_growth_mean_SEM.csv"), row.names = FALSE)
write.csv(anova_df, file.path(out_dir, "strain_growth_one_way_ANOVA.csv"), row.names = FALSE)
write.csv(comparison_df,
          file.path(out_dir, "strain_growth_Fisher_LSD_vs_CK_BH_FDR.csv"),
          row.names = FALSE)

metabolite_palette <- c(
  "Enterobacter ludwigii D8" = "#0072B2",
  "Enterobacter ludwigii JUQ409" = "#D55E00",
  "Enterobacter bugandensis Eltt.P1" = "#009E73",
  "Bacillus velezensis QJ1-4" = "#CC79A7",
  "Microbacterium sp. CXTb3-9" = "#E69F00",
  "Pantoea vagans ASH38" = "#56B4E9",
  "Pseudomonas sp. cqsm_h4" = "#7A5195"
)
ck_palette <- c(
  "Enterobacter ludwigii D8" = "#303030",
  "Enterobacter ludwigii JUQ409" = "#606060",
  "Enterobacter bugandensis Eltt.P1" = "#909090",
  "Bacillus velezensis QJ1-4" = "#383838",
  "Microbacterium sp. CXTb3-9" = "#585858",
  "Pantoea vagans ASH38" = "#787878",
  "Pseudomonas sp. cqsm_h4" = "#989898"
)
treatment_shapes <- c(CK = 16, "10 mM prebiotic" = 17)
strain_linetypes <- c(
  "Enterobacter ludwigii D8" = "solid",
  "Enterobacter ludwigii JUQ409" = "longdash",
  "Enterobacter bugandensis Eltt.P1" = "dotted",
  "Bacillus velezensis QJ1-4" = "solid",
  "Microbacterium sp. CXTb3-9" = "longdash",
  "Pantoea vagans ASH38" = "dotdash",
  "Pseudomonas sp. cqsm_h4" = "dotted"
)

build_panel <- function(panel_name, tag, include_caption = FALSE) {
  panel_summary <- filter(summary_df, Panel == panel_name) %>%
    mutate(SeriesKey = paste(StrainLabel, Treatment, sep = "|||"))
  panel_comparisons <- filter(comparison_df, Panel == panel_name)
  strains <- unique(panel_summary$StrainLabel)
  series_palette <- c(
    setNames(unname(ck_palette[strains]), paste(strains, "CK", sep = "|||")),
    setNames(unname(metabolite_palette[strains]),
             paste(strains, "10 mM prebiotic", sep = "|||"))
  )

  metabolite_by_strain_time <- panel_summary %>%
    filter(Treatment == "10 mM prebiotic") %>%
    transmute(StrainLabel, Time, metabolite_top = mean + sem)

  panel_range <- diff(range(c(panel_summary$mean - panel_summary$sem,
                              panel_summary$mean + panel_summary$sem)))
  star_gap <- max(0.019, panel_range * 0.045)

  ann <- panel_comparisons %>%
    filter(significance != "") %>%
    left_join(metabolite_by_strain_time, by = c("StrainLabel", "Time")) %>%
    arrange(Time, metabolite_top, StrainLabel) %>%
    group_by(Time) %>%
    mutate(
      x = Time,
      offset = (row_number() - 1) * star_gap,
      y = cummax(metabolite_top + 0.65 * star_gap - offset) + offset,
      SeriesKey = paste(StrainLabel, "10 mM prebiotic", sep = "|||")
    ) %>%
    ungroup()

  y_data_min <- min(panel_summary$mean - panel_summary$sem)
  y_data_max <- max(c(panel_summary$mean + panel_summary$sem, ann$y), na.rm = TRUE)
  y_padding <- max(0.025, (y_data_max - y_data_min) * 0.08)
  y_min <- max(0, y_data_min - y_padding)
  y_max <- y_data_max + y_padding

  caption_text <- if (include_caption) {
    caption <- paste(
      "h, Growth dynamics of individual strains from SynCom C (top) and SynCom C+D (bottom) in response to prebiotic supplementation (10\u2009mM).",
      "At each strain and time point, statistical significance was assessed by one-way ANOVA followed by a two-sided Fisher\u2019s LSD comparison of 10 mM prebiotic treatment with CK.",
      "P values were adjusted using the Benjamini\u2013Hochberg FDR method (* adjusted P < 0.05, ** adjusted P < 0.01, *** adjusted P < 0.001, n = 3)."
    )
    paste(strwrap(caption, width = 118), collapse = "\n")
  } else NULL

  ggplot(panel_summary,
         aes(Time, mean, color = SeriesKey, shape = Treatment,
             linetype = StrainLabel,
             group = interaction(Treatment, StrainLabel))) +
    geom_line(linewidth = 1.05) +
    geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem),
                  width = 0.8, linewidth = 0.45, alpha = 0.85) +
    geom_point(size = 2.45, stroke = 0.65) +
    geom_text(data = ann, aes(x, y, label = significance, color = SeriesKey),
              inherit.aes = FALSE,
              fontface = "bold",
              size = 3.7, show.legend = FALSE) +
    scale_color_manual(values = series_palette, guide = "none") +
    scale_shape_manual(values = treatment_shapes,
                       breaks = c("CK", "10 mM prebiotic"),
                       labels = c("CK", "10 mM"), drop = FALSE) +
    scale_linetype_manual(values = strain_linetypes[strains], breaks = strains) +
    scale_x_continuous(breaks = times, limits = c(-1.5, 74),
                       expand = expansion(mult = c(0, 0))) +
    scale_y_continuous(limits = c(y_min, y_max),
                       expand = expansion(mult = c(0, 0.01))) +
    labs(
      title = if (panel_name == "Enterobacter strains") "SynCom C" else "SynCom C+D",
      tag = tag,
      x = "Time (h)", y = expression("The value of " * OD[600]),
      color = NULL, shape = "Treatment", linetype = "Strain",
      caption = caption_text
    ) +
    guides(
      shape = guide_legend(order = 1, nrow = 1,
                           override.aes = list(color = c("#666666", "#E64B35"),
                                               linetype = "solid", linewidth = 1.1)),
      linetype = guide_legend(order = 2, nrow = 2,
                              override.aes = list(color = unname(metabolite_palette[strains]),
                                                  shape = 17, linewidth = 1.1))
    ) +
    theme_classic(base_family = "sans", base_size = 13) +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.75),
      axis.ticks = element_line(color = "black", linewidth = 0.65),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black", size = 14),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.tag = element_text(size = 20, face = "bold"),
      plot.tag.position = c(0.01, 0.99),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.65),
      legend.position = "top",
      legend.direction = "horizontal",
      legend.box = "vertical",
      legend.justification = "left",
      legend.box.just = "left",
      legend.title = element_text(size = 12.5),
      legend.text = element_text(size = 10.2),
      legend.key.width = grid::unit(1.15, "cm"),
      legend.spacing.y = grid::unit(0.05, "cm"),
      plot.caption = element_text(size = 7.8, hjust = 0, lineheight = 1.05,
                                  margin = margin(t = 8)),
      plot.margin = margin(8, 12, 8, 12),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

p_enterobacter <- build_panel("Enterobacter strains", "a", include_caption = FALSE)
p_other <- build_panel("Other strains", "b", include_caption = TRUE)

draw_combined <- function() {
  grid::grid.newpage()
  layout <- grid::grid.layout(nrow = 2, ncol = 1,
                              heights = grid::unit(c(1, 1.09), "null"))
  grid::pushViewport(grid::viewport(layout = layout))
  print(p_enterobacter, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p_other, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
}

pdf_file <- file.path(out_dir, "Fig3h_5_timepoints_significance.pdf")
png_file <- file.path(out_dir, "Fig3h_5_timepoints_significance_600dpi.png")

grDevices::cairo_pdf(pdf_file, width = 9.2, height = 11.8, family = "sans")
draw_combined()
grDevices::dev.off()

grDevices::png(png_file, width = 9.2, height = 11.8, units = "in",
               res = 600, type = "cairo-png", bg = "white")
draw_combined()
grDevices::dev.off()

validation <- data.frame(
  item = c("raw_rows", "strains", "Enterobacter_strains", "other_strains",
           "time_points", "replicates_per_group", "comparisons_BH_family",
           "significant_adjusted_P_lt_0.05", "minimum_adjusted_P"),
  value = c(nrow(dat), length(unique(dat$StrainLabel)),
            n_distinct(filter(dat, Panel == "Enterobacter strains")$StrainLabel),
            n_distinct(filter(dat, Panel == "Other strains")$StrainLabel),
            length(times), 3, nrow(comparison_df),
            sum(comparison_df$protected_LSD_significant),
            min(comparison_df$p_adj_BH)),
  stringsAsFactors = FALSE
)
write.csv(validation, file.path(out_dir, "strain_growth_validation.csv"), row.names = FALSE)

cat("\nValidation:\n"); print(validation, row.names = FALSE)
cat("\nANOVA results:\n"); print(anova_df, row.names = FALSE)
cat("\nFisher LSD versus CK with BH-FDR correction:\n")
print(comparison_df, row.names = FALSE)
cat("\nPDF:", normalizePath(pdf_file, winslash = "/"), "\n")
cat("PNG:", normalizePath(png_file, winslash = "/"), "\n")
