suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
})

set.seed(20261019)

output_dir <- "C:/Users/AERO/Documents/Codex/2026-10-12/new-chat/output/pdf/FigS2_updated_20261112"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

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

source_data_replicate <- function(id) {
  replicate <- suppressWarnings(as.integer(sub("^.*?([0-9]+)$", "\\1", id, perl = TRUE)))
  if (anyNA(replicate)) stop("Cannot parse replicate from a workbook sample ID.")
  replicate
}

biomass <- source_data_read("Source_Data_Fig.xlsx", "Fig.1b", "A2:B41")
roots <- source_data_read("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.8", "A2:C41")
sample_id <- biomass[[1]]
stopifnot(!anyDuplicated(sample_id), !anyDuplicated(roots[[1]]), setequal(sample_id, roots[[1]]))
root_rows <- match(sample_id, roots[[1]])
dat <- data.frame(
  group = sample_id,
  replicate = source_data_replicate(sample_id),
  biomass = source_data_num(biomass, 2L),
  root_weight = source_data_num(roots, 2L)[root_rows],
  root_length = source_data_num(roots, 3L)[root_rows]
)

dat$treatment <- sub("-[0-9]+$", "", dat$group)
group_order <- c("BMS", "REMS", "RMS", "LEMS", "PMS")
dat$treatment <- factor(dat$treatment, levels = group_order)

stopifnot(nrow(dat) == 40L)
stopifnot(!anyDuplicated(dat$group))
stopifnot(all(table(dat$treatment) == 8L))
stopifnot(!anyNA(dat[, c("biomass", "root_weight", "root_length")]))

trait_labels <- c(
  biomass = "Biomass (g/seedlings)",
  root_weight = "Root fresh weight (g/seedlings)",
  root_length = "Root length (cm)"
)

group_colors <- c(
  BMS = "#4A4A4A",
  REMS = "#87C5D8",
  RMS = "#B6A6C9",
  LEMS = "#D5A4C5",
  PMS = "#CC69A1"
)

long <- dat |>
  pivot_longer(
    cols = c(biomass, root_weight, root_length),
    names_to = "trait",
    values_to = "value"
  ) |>
  mutate(trait = factor(trait, levels = names(trait_labels)))

pair_key <- function(a, b) paste(sort(c(as.character(a), as.character(b))), collapse = "-")

# Exact, non-greedy compact-letter construction. Every pair is verified below.
make_compact_letters <- function(groups, pairwise_table, alpha = 0.05) {
  significant_keys <- vapply(
    which(pairwise_table$p_fdr < alpha),
    function(i) pair_key(pairwise_table$group_1[i], pairwise_table$group_2[i]),
    character(1)
  )
  nonsignificant_keys <- vapply(
    which(pairwise_table$p_fdr >= alpha),
    function(i) pair_key(pairwise_table$group_1[i], pairwise_table$group_2[i]),
    character(1)
  )

  candidates <- unlist(
    lapply(seq_along(groups), function(k) combn(groups, k, simplify = FALSE)),
    recursive = FALSE
  )
  candidates <- Filter(function(candidate) {
    if (length(candidate) < 2L) return(TRUE)
    keys <- vapply(combn(candidate, 2, simplify = FALSE),
                   function(z) pair_key(z[1], z[2]), character(1))
    !any(keys %in% significant_keys)
  }, candidates)

  # Use all maximal nonsignificant cliques. This is exhaustive and deterministic,
  # not a greedy early-return algorithm. It guarantees exact pairwise consistency.
  is_strict_subset <- function(i, j) {
    length(candidates[[i]]) < length(candidates[[j]]) &&
      all(candidates[[i]] %in% candidates[[j]])
  }
  maximal <- vapply(seq_along(candidates), function(i) {
    !any(vapply(seq_along(candidates), function(j) {
      i != j && is_strict_subset(i, j)
    }, logical(1)))
  }, logical(1))
  selected_sets <- candidates[maximal]
  selected_sets <- selected_sets[order(
    vapply(selected_sets, function(z) min(match(z, groups)), integer(1)),
    -vapply(selected_sets, length, integer(1))
  )]
  letter_pool <- c(letters, paste0("a", letters))
  out <- stats::setNames(rep("", length(groups)), groups)
  for (i in seq_along(selected_sets)) {
    out[selected_sets[[i]]] <- paste0(out[selected_sets[[i]]], letter_pool[i])
  }
  out
}

analyze_trait <- function(trait_name) {
  x <- long |> filter(trait == trait_name) |> droplevels()
  fit <- aov(value ~ treatment, data = x)
  aov_tab <- summary(fit)[[1]]
  mse <- aov_tab["Residuals", "Mean Sq"]
  df_error <- aov_tab["Residuals", "Df"]

  summary_tab <- x |>
    group_by(treatment) |>
    summarise(n = n(), mean = mean(value), sd = sd(value), sem = sd / sqrt(n), .groups = "drop")

  comparisons <- combn(group_order, 2, simplify = FALSE)
  pairwise <- bind_rows(lapply(comparisons, function(pair) {
    s1 <- summary_tab |> filter(as.character(treatment) == pair[1])
    s2 <- summary_tab |> filter(as.character(treatment) == pair[2])
    difference <- s1$mean - s2$mean
    se_difference <- sqrt(mse * (1 / s1$n + 1 / s2$n))
    t_value <- difference / se_difference
    p_value <- 2 * pt(abs(t_value), df = df_error, lower.tail = FALSE)
    data.frame(
      trait = trait_name, group_1 = pair[1], group_2 = pair[2],
      mean_difference = difference, standard_error = se_difference,
      t_value = t_value, df = df_error, p_value = p_value
    )
  })) |>
    mutate(p_fdr = p.adjust(p_value, method = "BH"), significant_fdr = p_fdr < 0.05)

  # Assign the first letters from the highest mean downward; this changes only labels, not tests.
  mean_order <- as.character(summary_tab$treatment[order(-summary_tab$mean)])
  letters_out <- make_compact_letters(mean_order, pairwise, alpha = 0.05)
  summary_tab$letter <- unname(letters_out[as.character(summary_tab$treatment)])
  summary_tab$trait <- trait_name

  # Mandatory pairwise audit: shared letters iff adjusted P >= 0.05.
  audit <- pairwise |>
    rowwise() |>
    mutate(
      letters_1 = summary_tab$letter[match(group_1, as.character(summary_tab$treatment))],
      letters_2 = summary_tab$letter[match(group_2, as.character(summary_tab$treatment))],
      shares_letter = any(strsplit(letters_1, "")[[1]] %in% strsplit(letters_2, "")[[1]]),
      expected_share = p_fdr >= 0.05,
      audit_pass = identical(shares_letter, expected_share)
    ) |>
    ungroup()
  if (!all(audit$audit_pass)) stop("Compact-letter audit failed for trait: ", trait_name)

  anova <- data.frame(
    trait = trait_name,
    df_between = aov_tab["treatment", "Df"],
    df_within = df_error,
    f_value = aov_tab["treatment", "F value"],
    p_value = aov_tab["treatment", "Pr(>F)"]
  )
  list(summary = summary_tab, pairwise = pairwise, audit = audit, anova = anova)
}

analyses <- setNames(lapply(names(trait_labels), analyze_trait), names(trait_labels))
summary_all <- bind_rows(lapply(analyses, `[[`, "summary"))
pairwise_all <- bind_rows(lapply(analyses, `[[`, "pairwise"))
audit_all <- bind_rows(lapply(analyses, `[[`, "audit"))
anova_all <- bind_rows(lapply(analyses, `[[`, "anova"))

make_plot <- function(trait_name, panel_tag) {
  x <- long |> filter(trait == trait_name)
  s <- summary_all |> filter(trait == trait_name)
  y_range <- range(x$value)
  y_span <- diff(y_range)
  if (!is.finite(y_span) || y_span == 0) y_span <- max(abs(x$value), 1)
  group_max <- x |> group_by(treatment) |> summarise(max_value = max(value), .groups = "drop")
  s <- s |> left_join(group_max, by = "treatment") |>
    mutate(label_y = max_value + 0.08 * y_span)

  ggplot(x, aes(x = treatment, y = value, fill = treatment)) +
    geom_boxplot(width = 0.58, outlier.shape = NA, linewidth = 0.65, color = "#303030") +
    geom_point(
      shape = 21, size = 2.6, stroke = 0.5, color = "#303030", alpha = 0.82,
      position = position_jitter(width = 0.095, height = 0, seed = 20261019)
    ) +
    geom_text(
      data = s, aes(x = treatment, y = label_y, label = letter),
      inherit.aes = FALSE, family = "Arial", fontface = "bold", size = 5.2
    ) +
    scale_fill_manual(values = group_colors, drop = FALSE) +
    scale_y_continuous(
      expand = expansion(mult = c(0.06, 0.18)),
      labels = label_number(accuracy = if (trait_name == "root_length") 1 else 0.1, trim = TRUE)
    ) +
    labs(tag = panel_tag, x = NULL, y = unname(trait_labels[trait_name])) +
    coord_cartesian(clip = "off") +
    theme_bw(base_size = 13, base_family = "Arial") +
    theme(
      legend.position = "none",
      panel.border = element_rect(color = "#303030", linewidth = 0.75),
      panel.grid.major = element_line(color = "#E6E6E6", linewidth = 0.55),
      panel.grid.minor = element_line(color = "#F0F0F0", linewidth = 0.4),
      axis.text = element_text(size = 11, color = "#111111"),
      axis.text.x = element_text(angle = 35, hjust = 1),
      axis.title.y = element_text(size = 13, margin = margin(r = 9)),
      axis.ticks = element_line(color = "#303030"),
      plot.tag = element_text(size = 16, face = "bold"),
      plot.margin = margin(10, 18, 12, 10)
    )
}

p_biomass <- make_plot("biomass", "a")
p_root_weight <- make_plot("root_weight", "b")
p_root_length <- make_plot("root_length", "c")

# Editable vector PDF: biomass only.
biomass_pdf <- file.path(output_dir, "FigS2a_biomass.pdf")
cairo_pdf(biomass_pdf, width = 5.4, height = 4.8, family = "Arial")
print(p_biomass)
dev.off()

# Editable vector PDF: root fresh weight and root length arranged side by side.
root_traits_pdf <- file.path(output_dir, "FigS2bc_root_weight_root_length.pdf")
cairo_pdf(root_traits_pdf, width = 10.4, height = 4.8, family = "Arial")
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow = 1, ncol = 2,
  widths = unit(c(1, 1), "null"))))
print(p_root_weight, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_root_length, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
dev.off()

# High-resolution previews used for visual verification.
png(file.path(output_dir, "FigS2a_biomass_600dpi.png"), width = 5.4, height = 4.8,
    units = "in", res = 600, type = "cairo", bg = "white")
print(p_biomass)
dev.off()

png(file.path(output_dir, "FigS2bc_root_weight_root_length_600dpi.png"),
    width = 10.4, height = 4.8, units = "in", res = 600, type = "cairo", bg = "white")
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow = 1, ncol = 2,
  widths = unit(c(1, 1), "null"))))
print(p_root_weight, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_root_length, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
dev.off()

write.csv(dat, file.path(output_dir, "FigS2_input_data.csv"), row.names = FALSE)
write.csv(summary_all, file.path(output_dir, "FigS2_mean_sem_letters.csv"), row.names = FALSE)
write.csv(anova_all, file.path(output_dir, "FigS2_one_way_ANOVA.csv"), row.names = FALSE)
write.csv(pairwise_all, file.path(output_dir, "FigS2_Fisher_LSD_BH_FDR.csv"), row.names = FALSE)
write.csv(audit_all, file.path(output_dir, "FigS2_letter_pairwise_audit.csv"), row.names = FALSE)

cat("Analysis completed with R ", R.version.string, "\n", sep = "")
cat("All compact-letter pairwise audits passed: ", all(audit_all$audit_pass), "\n", sep = "")
print(anova_all)
print(summary_all[, c("trait", "treatment", "n", "mean", "sem", "letter")])
cat("Biomass PDF: ", biomass_pdf, "\n", sep = "")
cat("Root-traits PDF: ", root_traits_pdf, "\n", sep = "")
