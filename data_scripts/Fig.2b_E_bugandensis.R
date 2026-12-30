options(stringsAsFactors = FALSE, digits = 15)
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr)})


out_dir <- "C:/Users/AERO/Documents/Codex/2026-10-12/new-chat/output/E_bugandensis_growth_curve"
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

dat <- source_data_columns("Source_Data_Fig.xlsx", "Fig.2b", "F2:J46",
  c("Sample", "CK", "Thymidine", "Myristic_acid", "Uridine"), 2:5)

stopifnot(identical(names(dat), c("Sample", "CK", "Thymidine", "Myristic_acid", "Uridine")))
dat$Time <- as.integer(sub("h-.*$", "", dat$Sample))
dat$Replicate <- as.integer(sub("^.*h-", "", dat$Sample))
times <- c(4, 8, 12, 24, 48)
treatment_levels <- c("CK", "Thymidine", "Myristic acid", "Uridine")

stopifnot(
  nrow(dat) == 45L,
  isTRUE(all.equal(as.numeric(sort(unique(dat$Time))), times)),
  all(table(dat$Time) == 9L),
  !anyNA(dat),
  all(table(dat$Time, dat$Replicate) == 1L)
)

long <- dat %>%
  pivot_longer(c(CK, Thymidine, Myristic_acid, Uridine),
               names_to = "Treatment", values_to = "OD600") %>%
  mutate(
    Treatment = recode(Treatment, Myristic_acid = "Myristic acid"),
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

palette <- c(CK = "#4D4D4D", Thymidine = "#3F77B5",
             `Myristic acid` = "#D98C3F", Uridine = "#8A6BBE")
shapes <- c(CK = 16, Thymidine = 17, `Myristic acid` = 15, Uridine = 18)

ann <- comparison_df %>% filter(significance != "") %>%
  left_join(summary_df %>% select(Time, Treatment, mean, sem),
            by = c("Time", "Treatment")) %>%
  mutate(
    x = Time + ifelse(Time == 12,
                      c(Thymidine = -0.65, `Myristic acid` = 0,
                        Uridine = 0.65)[Treatment], 0),
    y = case_when(
      Time == 4  ~ mean - sem - 0.018,
      Time == 8  ~ mean - sem - 0.025,
      Time == 12 & Treatment == "Thymidine" ~ 0.045,
      Time == 12 & Treatment == "Myristic acid" ~ 0.014,
      Time == 12 & Treatment == "Uridine" ~ 0.066,
      TRUE ~ mean + sem + 0.018
    )
  )
y_max <- 0.78

p <- ggplot(summary_df,
            aes(Time, mean, color = Treatment, shape = Treatment, group = Treatment)) +
  geom_line(linewidth = 1.15) +
  geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem),
                width = 0.75, linewidth = 0.7) +
  geom_point(size = 3.2, stroke = 0.8) +
  geom_text(data = ann, aes(x, y, label = significance, color = Treatment),
            inherit.aes = FALSE, fontface = "bold", size = 4.6,
            show.legend = FALSE) +
  scale_color_manual(values = palette, drop = FALSE) +
  scale_shape_manual(values = shapes, drop = FALSE) +
  scale_x_continuous(breaks = c(4, 12, 24, 48), limits = c(2.5, 49.5),
                     expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(breaks = c(0, 0.2, 0.4, 0.6),
                     limits = c(0, y_max), expand = expansion(mult = c(0, 0))) +
  labs(
    x = "Time (h)",
    y = expression(italic("E. bugandensis")~"growth (OD"[600]*")"),
    color = NULL, shape = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.7),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    legend.position.inside = c(0.04, 0.97),
    legend.position = "inside", legend.direction = "vertical",
    legend.justification = c(0, 1), legend.box.just = "left",
    legend.key.width = grid::unit(1.0, "cm"),
    legend.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(12, 18, 12, 12),
    plot.background = element_rect(fill = "white", color = NA)
  )

write.csv(summary_df, file.path(out_dir, "E_bugandensis_mean_SEM.csv"), row.names = FALSE)
write.csv(anova_df, file.path(out_dir, "E_bugandensis_one_way_ANOVA.csv"), row.names = FALSE)
write.csv(comparison_df, file.path(out_dir, "E_bugandensis_Fisher_LSD_vs_CK_BH_FDR.csv"), row.names = FALSE)

ggsave(file.path(out_dir, "E_bugandensis_metabolite_growth_curve_editable.pdf"),
       p, width = 6.5, height = 5.5, device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "E_bugandensis_metabolite_growth_curve_600dpi.png"),
       p, width = 6.5, height = 5.5, dpi = 600, bg = "white")

cat("\nANOVA results:\n"); print(anova_df, row.names = FALSE)
cat("\nFisher LSD versus CK with BH-FDR correction:\n")
print(comparison_df, row.names = FALSE)
