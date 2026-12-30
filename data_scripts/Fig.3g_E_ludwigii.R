# Bar plot and significance tests using the exact E. ludwigii data provided by the user.
# Bars: mean +/- SE. Points: individual replicates.
# Significance: Welch t-test for every treatment vs CK, with Holm adjustment.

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

cells <- source_data_columns("Source_Data_Fig.xlsx", "Fig.3g", "A2:B81",
 c("Samples", "Area_mm2"), 2L)
species <- grepl("E[.][[:space:]]+ludwigii", cells$Samples)
raw_data <- cells[species, , drop = FALSE]
stopifnot(nrow(raw_data) == 40L)

normalize_sample <- function(x) trimws(gsub("\\s+", " ", x))

parse_group <- function(x) {
  x <- normalize_sample(x)
  if (grepl("^CK-[0-9]+ \\(.*\\)$", x)) {
    return(sub("^CK-[0-9]+ \\((.*)\\)$", "CK (\\1)", x))
  }
  sub("-[0-9]+$", "", x)
}

parse_replicate <- function(x) {
  x <- normalize_sample(x)
  as.integer(sub("^.*-([0-9]+)( \\(.*\\))?$", "\\1", x))
}

se <- function(x) sd(x) / sqrt(length(x))

stars <- function(p) {
  ifelse(p < 0.0001, "****",
    ifelse(p < 0.001, "***",
      ifelse(p < 0.01, "**",
        ifelse(p < 0.05, "*", "ns")
      )
    )
  )
}

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- if (length(file_arg) > 0) {
  normalizePath(sub("^--file=", "", file_arg[1]))
} else {
  tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NA_character_)
}
output_dir <- if (!is.na(script_path) && nzchar(script_path)) dirname(script_path) else getwd()

raw_data$Samples_clean <- normalize_sample(raw_data$Samples)
raw_data$Group <- vapply(raw_data$Samples_clean, parse_group, character(1))
raw_data$Replicate <- vapply(raw_data$Samples_clean, parse_replicate, integer(1))

group_order <- unique(raw_data$Group)
control_group <- "CK (E. ludwigii)"
raw_data$Group <- factor(raw_data$Group, levels = group_order)

summary_df <- aggregate(
  Area_mm2 ~ Group,
  data = raw_data,
  FUN = function(x) c(n = length(x), mean = mean(x), sd = sd(x), se = se(x))
)
summary_df <- do.call(data.frame, summary_df)
names(summary_df) <- c("Group", "n", "mean", "sd", "se")
summary_df$ShortLabel <- c(
  "CK",
  "Fictibacillus",
  "Microbacterium",
  "Pantoea",
  "Pseudarthrobacter",
  "Pseudomonas",
  "Ralstonia",
  "Bacillus"
)

treatments <- setdiff(group_order, control_group)
test_results <- lapply(treatments, function(group_name) {
  t.test(
    raw_data$Area_mm2[raw_data$Group == group_name],
    raw_data$Area_mm2[raw_data$Group == control_group],
    var.equal = FALSE
  )
})

significance_df <- data.frame(
  Group = treatments,
  Comparison = paste(treatments, "vs", control_group),
  t = vapply(test_results, function(x) unname(x$statistic), numeric(1)),
  df = vapply(test_results, function(x) unname(x$parameter), numeric(1)),
  p_raw = vapply(test_results, function(x) x$p.value, numeric(1)),
  stringsAsFactors = FALSE
)
significance_df$p_holm <- p.adjust(significance_df$p_raw, method = "holm")
significance_df$stars <- stars(significance_df$p_holm)

anova_fit <- aov(Area_mm2 ~ Group, data = raw_data)
anova_table <- summary(anova_fit)[[1]]
anova_text <- sprintf(
  "One-way ANOVA: F(%d, %d) = %.3f, p = %.4g",
  anova_table$Df[1],
  anova_table$Df[2],
  anova_table$`F value`[1],
  anova_table$`Pr(>F)`[1]
)

write.csv(raw_data, file.path(output_dir, "area_raw_data_E_ludwigii.csv"), row.names = FALSE)
write.csv(summary_df, file.path(output_dir, "area_summary_mean_se_E_ludwigii.csv"), row.names = FALSE)
write.csv(significance_df, file.path(output_dir, "area_welch_vs_ck_holm_E_ludwigii.csv"), row.names = FALSE)

plot_bar <- function(file, device = c("png", "pdf")) {
  device <- match.arg(device)
  if (device == "png") {
    png(file, width = 2400, height = 1600, res = 220)
  } else {
    pdf(file, width = 11, height = 7.5)
  }
  on.exit(dev.off())

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  par(mar = c(9.2, 5.2, 4.3, 1.2), xpd = NA)

  colors <- c("#4E79A7", "#E07B42", "#59A275", "#AF5F9B", "#C9AF46", "#5C9FB0", "#9274B3", "#6B7178")
  ymax <- max(summary_df$mean + summary_df$se) * 1.25
  mids <- barplot(
    summary_df$mean,
    names.arg = summary_df$ShortLabel,
    ylim = c(0, ymax),
    col = colors,
    border = "#303030",
    las = 2,
    ylab = expression(Area~(mm^2)),
    main = "E. ludwigii area by treatment",
    cex.names = 0.82,
    cex.lab = 1.15,
    cex.main = 1.2
  )
  mtext(anova_text, side = 3, line = 0.35, cex = 0.82, col = "#555555")

  arrows(
    mids,
    summary_df$mean - summary_df$se,
    mids,
    summary_df$mean + summary_df$se,
    angle = 90,
    code = 3,
    length = 0.055,
    lwd = 1.8
  )

  for (i in seq_along(group_order)) {
    values <- raw_data$Area_mm2[raw_data$Group == group_order[i]]
    reps <- raw_data$Replicate[raw_data$Group == group_order[i]]
    jitter_x <- mids[i] + (reps - mean(reps)) * 0.032
    points(jitter_x, values, pch = 21, bg = "white", col = "black", cex = 1.02, lwd = 1.1)
  }

  sig_lookup <- significance_df$stars
  names(sig_lookup) <- significance_df$Group
  for (i in seq_along(group_order)) {
    group <- group_order[i]
    if (group != control_group && sig_lookup[group] != "ns") {
      text(
        mids[i],
        summary_df$mean[i] + summary_df$se[i] + ymax * 0.035,
        labels = sig_lookup[group],
        cex = 1.2,
        font = 2
      )
    }
  }

  mtext(
    "Bars: mean +/- SE; points: raw replicates; significance: Welch t-test vs CK with Holm correction. ns labels are hidden.",
    side = 1,
    line = 7.5,
    cex = 0.7,
    col = "#555555"
  )
}

plot_bar(file.path(output_dir, "area_barplot_vs_ck_E_ludwigii.png"), "png")
plot_bar(file.path(output_dir, "area_barplot_vs_ck_E_ludwigii.pdf"), "pdf")

print(anova_text)
print(summary_df)
print(significance_df)
