# Initialize output paths and package lookup within this script.
project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
project_lib <- file.path(project_root, "library")
results_dir <- file.path(project_root, "results")
figures_dir <- file.path(project_root, "figures")

local_library <- file.path(Sys.getenv("USERPROFILE"), "Documents", "Codex",
                           "2026-10-09", "new-chat", "library")
.libPaths(c(project_lib, .libPaths(), local_library))

required_packages <- c(
  "readxl", "dplyr", "tidyr", "ggplot2", "patchwork",
  "openxlsx", "svglite", "scales"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install these R packages before running S2: ",
       paste(missing_packages, collapse = ", "), call. = FALSE)
}

write_analysis_session_info <- function(
    analysis_name,
    required_packages = character(),
    parameters = list()) {
  dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
  safe_name <- gsub("[^A-Za-z0-9_-]+", "_", analysis_name)
  output_file <- file.path(results_dir, paste0(safe_name, "_session_info.txt"))

  package_versions <- if (length(required_packages) == 0) {
    "No external R packages declared."
  } else {
    vapply(
      required_packages,
      function(pkg) {
        if (requireNamespace(pkg, quietly = TRUE)) {
          paste0(pkg, " ", as.character(utils::packageVersion(pkg)))
        } else {
          paste0(pkg, " NOT AVAILABLE")
        }
      },
      character(1)
    )
  }

  parameter_lines <- if (length(parameters) == 0) {
    "No additional parameters recorded."
  } else {
    paste(names(parameters), vapply(parameters, toString, character(1)), sep = ": ")
  }

  writeLines(
    c(
      paste0("Analysis: ", analysis_name),
      paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
      paste0("Project root: ", project_root),
      paste0("R library paths: ", paste(.libPaths(), collapse = "; ")),
      "",
      "R session:",
      capture.output(sessionInfo()),
      "",
      "Required package versions:",
      package_versions,
      "",
      "Analysis parameters:",
      parameter_lines
    ),
    con = output_file,
    useBytes = TRUE
  )

  invisible(output_file)
}

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(20261019)


group_order <- c("S7221", "BMS", "RMS", "PMS")
group_colors <- c(
  "S7221" = "#D9D9D9",
  "BMS" = "#4C78A8",
  "RMS" = "#F2C14E",
  "PMS" = "#59A14F"
)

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

input_file <- file.path(Sys.getenv("SOURCE_DATA_DIR", unset = dirname(source_data_script_dir)), "Source_Data_Supply_Fig.xlsx")
sheet_index <- "Suppl.Fig.2"
cells <- source_data_read("Source_Data_Supply_Fig.xlsx", sheet_index, "A2:E33")
raw <- data.frame(
  group = sub("-[0-9]+$", "", cells[[1]]),
  root_length = source_data_num(cells, 2L), plant_height = source_data_num(cells, 3L),
  belowground_fresh_weight = source_data_num(cells, 4L),
  aboveground_fresh_weight = source_data_num(cells, 5L)
)

if (ncol(raw) != 5L) {
  stop("Expected 5 columns in sheet 1, found ", ncol(raw), ".")
}

names(raw) <- c(
  "group", "root_length", "plant_height",
  "belowground_fresh_weight", "aboveground_fresh_weight"
)

dat <- raw %>%
  mutate(source_row = row_number()) %>%
  fill(group, .direction = "down") %>%
  mutate(
    group = factor(group, levels = group_order),
    replicate = ave(source_row, group, FUN = seq_along)
  ) %>%
  relocate(source_row, group, replicate)

trait_labels <- c(
  root_length = "Root length",
  plant_height = "Plant height",
  belowground_fresh_weight = "Belowground fresh weight",
  aboveground_fresh_weight = "Aboveground fresh weight"
)

missing_counts <- vapply(dat, function(x) sum(is.na(x)), integer(1))
group_counts <- dat %>% count(group, name = "n")
unknown_groups <- unique(as.character(dat$group[is.na(dat$group)]))
duplicate_count <- sum(duplicated(dat %>% select(-source_row, -replicate)))

qc <- tibble::tibble(
  check = c(
    "Rows in sheet 1",
    "Expected groups present",
    "All groups have n = 8",
    "Missing numeric values",
    "Exact duplicate measurement rows"
  ),
  result = c(
    nrow(dat),
    identical(as.character(group_counts$group), group_order),
    all(group_counts$n == 8L),
    sum(missing_counts[names(trait_labels)]),
    duplicate_count
  ),
  status = c(
    ifelse(nrow(dat) == 32L, "PASS", "CHECK"),
    ifelse(identical(as.character(group_counts$group), group_order), "PASS", "CHECK"),
    ifelse(all(group_counts$n == 8L), "PASS", "CHECK"),
    ifelse(sum(missing_counts[names(trait_labels)]) == 0L, "PASS", "CHECK"),
    ifelse(duplicate_count == 0L, "PASS", "CHECK")
  )
)

if (any(qc$status != "PASS")) {
  stop("Data-quality checks failed. See QC details in the console output.\n",
       paste(capture.output(print(qc)), collapse = "\n"))
}

long <- dat %>%
  pivot_longer(
    cols = all_of(names(trait_labels)),
    names_to = "trait",
    values_to = "value"
  ) %>%
  mutate(
    trait = factor(trait, levels = names(trait_labels)),
    trait_label = unname(trait_labels[as.character(trait)])
  )

analyze_trait <- function(trait_name) {
  x <- long %>% filter(trait == trait_name) %>% droplevels()
  fit <- stats::aov(value ~ group, data = x)
  aov_tab <- summary(fit)[[1]]
  mse <- aov_tab["Residuals", "Mean Sq"]
  df_error <- aov_tab["Residuals", "Df"]

  summary_tab <- x %>%
    group_by(group) %>%
    summarise(
      n = n(),
      mean = mean(value),
      sd = sd(value),
      sem = sd / sqrt(n),
      .groups = "drop"
    )

  comparisons <- combn(group_order, 2, simplify = FALSE)
  pairwise <- bind_rows(lapply(comparisons, function(pair) {
    g1 <- pair[1]
    g2 <- pair[2]
    s1 <- summary_tab %>% filter(as.character(group) == g1)
    s2 <- summary_tab %>% filter(as.character(group) == g2)
    difference <- s1$mean - s2$mean
    se_difference <- sqrt(mse * (1 / s1$n + 1 / s2$n))
    t_value <- difference / se_difference
    p_value <- 2 * stats::pt(abs(t_value), df = df_error, lower.tail = FALSE)
    tibble::tibble(
      trait = trait_name,
      group_1 = g1,
      group_2 = g2,
      mean_difference = difference,
      standard_error = se_difference,
      t_value = t_value,
      df = df_error,
      p_value = p_value
    )
  })) %>%
    mutate(
      p_fdr = p.adjust(p_value, method = "BH"),
      significant_fdr = p_fdr < 0.05,
      comparison = paste(group_1, group_2, sep = "-")
    )

  make_compact_letters <- function(groups, pairwise_table, alpha = 0.05) {
    pair_key <- function(a, b) paste(sort(c(a, b)), collapse = "-")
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

    universe <- c(paste0("group:", groups), paste0("pair:", nonsignificant_keys))
    coverage <- lapply(candidates, function(candidate) {
      group_items <- paste0("group:", candidate)
      pair_items <- if (length(candidate) >= 2L) {
        paste0("pair:", vapply(combn(candidate, 2, simplify = FALSE),
                               function(z) pair_key(z[1], z[2]), character(1)))
      } else {
        character()
      }
      unique(c(group_items, pair_items))
    })

    selected <- NULL
    for (k in seq_along(candidates)) {
      combos <- combn(seq_along(candidates), k, simplify = FALSE)
      valid <- Filter(function(idx) {
        all(universe %in% unique(unlist(coverage[idx], use.names = FALSE)))
      }, combos)
      if (length(valid) > 0L) {
        membership_size <- vapply(valid, function(idx) {
          sum(vapply(candidates[idx], length, integer(1)))
        }, integer(1))
        selected <- valid[[which.min(membership_size)]]
        break
      }
    }
    if (is.null(selected)) stop("Could not generate compact-letter display.")

    selected_sets <- candidates[selected]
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

  letters <- make_compact_letters(group_order, pairwise, alpha = 0.05)

  summary_tab <- summary_tab %>%
    mutate(
      trait = trait_name,
      letter = unname(letters[as.character(group)])
    ) %>%
    relocate(trait)

  anova <- tibble::tibble(
    trait = trait_name,
    df_between = aov_tab["group", "Df"],
    df_within = df_error,
    sum_sq_between = aov_tab["group", "Sum Sq"],
    sum_sq_within = aov_tab["Residuals", "Sum Sq"],
    mean_sq_between = aov_tab["group", "Mean Sq"],
    mean_sq_within = mse,
    f_value = aov_tab["group", "F value"],
    p_value = aov_tab["group", "Pr(>F)"]
  )

  list(summary = summary_tab, pairwise = pairwise, anova = anova)
}

analyses <- lapply(names(trait_labels), analyze_trait)
names(analyses) <- names(trait_labels)

summary_all <- bind_rows(lapply(analyses, `[[`, "summary")) %>%
  mutate(trait_label = unname(trait_labels[trait]))
pairwise_all <- bind_rows(lapply(analyses, `[[`, "pairwise")) %>%
  mutate(trait_label = unname(trait_labels[trait]))
anova_all <- bind_rows(lapply(analyses, `[[`, "anova")) %>%
  mutate(trait_label = unname(trait_labels[trait]))

plot_caption <- paste0(
  "Data are mean +/- s.e.m. (n = 8 biologically independent plants). ",
  "One-way ANOVA followed by Fisher's LSD test; within each trait, the six ",
  "pairwise P values were FDR-adjusted using the Benjamini-Hochberg method. ",
  "Groups without a shared letter differ at adjusted P < 0.05."
)

make_plot <- function(trait_name, panel_tag = NULL) {
  x <- long %>% filter(trait == trait_name)
  s <- summary_all %>% filter(trait == trait_name)
  y_span <- diff(range(c(0, x$value, s$mean + s$sem)))
  if (!is.finite(y_span) || y_span == 0) y_span <- max(abs(x$value), 1)
  group_max <- x %>%
    group_by(group) %>%
    summarise(max_observation = max(value), .groups = "drop")
  s <- s %>%
    left_join(group_max, by = "group") %>%
    mutate(label_y = pmax(mean + sem, max_observation) + 0.045 * y_span)

  ggplot() +
    geom_col(
      data = s,
      aes(x = group, y = mean, fill = group),
      width = 0.66,
      color = "#3A3A3A",
      linewidth = 0.55
    ) +
    geom_errorbar(
      data = s,
      aes(x = group, ymin = mean - sem, ymax = mean + sem),
      width = 0.16,
      linewidth = 0.65,
      color = "#303030"
    ) +
    geom_point(
      data = x,
      aes(x = group, y = value, fill = group),
      shape = 21,
      size = 2.5,
      stroke = 0.45,
      color = "#303030",
      position = position_jitter(width = 0.10, height = 0, seed = 20261019)
    ) +
    geom_text(
      data = s,
      aes(x = group, y = label_y, label = letter),
      size = 5.0,
      fontface = "bold",
      family = "Arial"
    ) +
    scale_fill_manual(values = group_colors, drop = FALSE) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.18)),
      labels = scales::label_number(accuracy = 0.01, trim = TRUE)
    ) +
    labs(
      tag = panel_tag,
      x = NULL,
      y = unname(trait_labels[trait_name]),
      caption = paste(strwrap(plot_caption, width = 72), collapse = "\n")
    ) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(
      legend.position = "none",
      axis.line = element_line(linewidth = 0.65, color = "#303030"),
      axis.ticks = element_line(linewidth = 0.55, color = "#303030"),
      axis.text = element_text(size = 10, color = "#222222"),
      axis.title.y = element_text(size = 11, margin = margin(r = 8)),
      plot.tag = element_text(size = 13, face = "bold"),
      plot.caption = element_text(size = 7.5, color = "#444444", hjust = 0),
      plot.margin = margin(8, 16, 8, 8)
    )
}

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

plots <- Map(
  function(trait_name, tag) make_plot(trait_name, tag),
  names(trait_labels),
  LETTERS[seq_along(trait_labels)]
)
names(plots) <- names(trait_labels)

for (trait_name in names(plots)) {
  base <- file.path(figures_dir, paste0("phenotype_", trait_name, "_anova_lsd_fdr"))
  ggsave(paste0(base, ".pdf"), plots[[trait_name]], width = 5.0, height = 4.7,
         device = cairo_pdf, units = "in")
  ggsave(paste0(base, ".svg"), plots[[trait_name]], width = 5.0, height = 4.7,
         device = svglite::svglite, units = "in")
  ggsave(paste0(base, ".png"), plots[[trait_name]], width = 5.0, height = 4.7,
         dpi = 600, units = "in", bg = "white")
}

combined_plots <- lapply(plots, function(p) p + labs(caption = NULL))
combined <- wrap_plots(combined_plots, ncol = 2) +
  plot_annotation(caption = paste(strwrap(plot_caption, width = 145), collapse = "\n")) &
  theme(plot.caption = element_text(family = "Arial", size = 8, hjust = 0))

combined_base <- file.path(figures_dir, "phenotype_sheet1_four_traits_anova_lsd_fdr")
ggsave(paste0(combined_base, ".pdf"), combined, width = 10.0, height = 8.6,
       device = cairo_pdf, units = "in")
ggsave(paste0(combined_base, ".svg"), combined, width = 10.0, height = 8.6,
       device = svglite::svglite, units = "in")
ggsave(paste0(combined_base, ".png"), combined, width = 10.0, height = 8.6,
       dpi = 600, units = "in", bg = "white")

write.csv(dat, file.path(results_dir, "phenotype_sheet1_cleaned_data.csv"), row.names = FALSE)
write.csv(summary_all, file.path(results_dir, "phenotype_sheet1_summary_mean_sem.csv"), row.names = FALSE)
write.csv(anova_all, file.path(results_dir, "phenotype_sheet1_one_way_anova.csv"), row.names = FALSE)
write.csv(pairwise_all, file.path(results_dir, "phenotype_sheet1_fisher_lsd_fdr.csv"), row.names = FALSE)
write.csv(qc, file.path(results_dir, "phenotype_sheet1_data_quality.csv"), row.names = FALSE)

openxlsx::write.xlsx(
  list(
    cleaned_data = dat,
    mean_sem_letters = summary_all,
    one_way_anova = anova_all,
    fisher_lsd_fdr = pairwise_all,
    data_quality = qc
  ),
  file = file.path(results_dir, "phenotype_sheet1_complete_analysis.xlsx"),
  overwrite = TRUE
)

writeLines(
  c(
    "Figure legend",
    plot_caption,
    "",
    "Statistical details",
    "Each phenotype was analyzed separately.",
    "The Fisher LSD standard error used the pooled residual mean square and residual degrees of freedom from the corresponding one-way ANOVA.",
    "The six pairwise P values within each phenotype were adjusted by the Benjamini-Hochberg FDR procedure.",
    "No observations were removed."
  ),
  file.path(results_dir, "phenotype_sheet1_figure_legend_and_methods.txt")
)

write_analysis_session_info(
  analysis_name = "phenotype_sheet1_anova_lsd_fdr",
  required_packages = required_packages,
  parameters = list(
    input_file = normalizePath(input_file, winslash = "/"),
    sheet = sheet_index,
    groups = paste(group_order, collapse = ", "),
    biological_replicates_per_group = 8,
    summary = "mean +/- SEM",
    omnibus_test = "one-way ANOVA, separately for each phenotype",
    post_hoc = "Fisher's LSD using pooled ANOVA residual variance",
    multiple_testing = "Benjamini-Hochberg FDR within each phenotype (6 comparisons)",
    alpha = 0.05,
    random_seed = 20261019
  )
)

cat("Analysis complete.\n")
print(qc)
print(anova_all %>% select(trait_label, f_value, p_value))
print(summary_all %>% select(trait_label, group, mean, sem, letter))
