options(stringsAsFactors = FALSE, digits = 15)

# ============================================================
# Enterobacter qPCR figure: Phyllosphere and Rhizosphere
# Normalization: 2^(-Delta Ct), Delta Ct = Ct_target - Ct_16S
# Statistics: two-way ANOVA on Delta Ct + planned contrasts
#             Holm correction within each niche
# ============================================================

.libPaths(c("C:/Users/AERO/Documents/Codex/2026-10-09/new-chat/library", .libPaths()))
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

out_dir <- "C:/Users/AERO/Documents/Codex/2026-10-12/new-chat/Enterobacter_qPCR_figure_outputs"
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

cells <- rbind(
  source_data_read("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.9", "A2:C41"),
  source_data_read("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.9", "D2:F41")
)
ids <- trimws(cells[[1]])
pattern <- "^(Rhizosphere|Phyllosphere)-([^-]+)-(CK|D)-([0-9]+)$"
stopifnot(nrow(cells) == 80L, !anyNA(ids), all(grepl(pattern, ids)))
gene <- tolower(trimws(cells[[2]]))
tgt <- which(gene == "hpabc")
ref <- which(gene == "16s")
stopifnot(length(tgt) == 40L, length(ref) == 40L, !anyDuplicated(ids[tgt]),
          !anyDuplicated(ids[ref]), setequal(ids[tgt], ids[ref]))
condition <- sub(pattern, "\\3", ids[tgt])
y <- source_data_num(cells, 3L)
dat <- data.frame(niche = sub(pattern, "\\1", ids[tgt]),
                  genotype = sub(pattern, "\\2", ids[tgt]),
                  treatment = ifelse(condition == "D", "Drought", condition),
                  replicate = as.integer(sub(pattern, "\\4", ids[tgt])),
                  ct16 = y[ref[match(ids[tgt], ids[ref])]], ct_target = y[tgt])

dat <- dat %>%
  mutate(
    niche = factor(niche, levels = c("Phyllosphere", "Rhizosphere")),
    genotype = factor(genotype, levels = c("S7221", "YN836")),
    treatment = factor(treatment, levels = c("CK", "Drought")),
    delta_ct = ct_target - ct16,
    normalized_abundance = 2^(-delta_ct)
  )

stopifnot(nrow(dat) == 40L)
stopifnot(all(table(dat$niche, dat$genotype, dat$treatment) == 5L))

summary_df <- dat %>%
  group_by(niche, genotype, treatment) %>%
  summarise(
    n = n(),
    mean = mean(normalized_abundance),
    sd = sd(normalized_abundance),
    sem = sd / sqrt(n),
    .groups = "drop"
  )

p_to_symbol <- function(p) {
  ifelse(p < 0.001, "***",
         ifelse(p < 0.01, "**",
                ifelse(p < 0.05, "*", "ns")))
}

analyse_niche <- function(niche_name) {
  z <- droplevels(subset(dat, niche == niche_name))
  # Reference levels are YN836 and CK; balanced 2 x 2 design, n = 5/cell.
  z$genotype <- factor(z$genotype, levels = c("YN836", "S7221"))
  z$treatment <- factor(z$treatment, levels = c("CK", "Drought"))
  fit <- lm(delta_ct ~ genotype * treatment, data = z)
  at <- anova(fit)

  cell_means <- tapply(z$delta_ct, list(z$genotype, z$treatment), mean)
  mse <- deviance(fit) / df.residual(fit)
  se_contrast <- sqrt(mse * (1/5 + 1/5))
  contrast_estimates <- c(
    cell_means["S7221", "Drought"] - cell_means["S7221", "CK"],
    cell_means["YN836", "Drought"] - cell_means["YN836", "CK"],
    cell_means["S7221", "CK"] - cell_means["YN836", "CK"],
    cell_means["S7221", "Drought"] - cell_means["YN836", "Drought"]
  )
  p_raw <- 2 * pt(abs(contrast_estimates / se_contrast),
                  df = df.residual(fit), lower.tail = FALSE)
  p_holm <- p.adjust(p_raw, method = "holm")

  contrasts <- data.frame(
    niche = niche_name,
    comparison = c(
      "S7221: Drought vs CK",
      "YN836: Drought vs CK",
      "CK: S7221 vs YN836",
      "Drought: S7221 vs YN836"
    ),
    estimate_delta_ct = contrast_estimates,
    standard_error = se_contrast,
    t_value = contrast_estimates / se_contrast,
    df = df.residual(fit),
    p_raw = p_raw,
    p_holm = p_holm,
    symbol = p_to_symbol(p_holm)
  )

  list(
    fit = fit,
    anova = at,
    interaction_p = at["genotype:treatment", "Pr(>F)"],
    contrasts = contrasts
  )
}

ph_stats <- analyse_niche("Phyllosphere")
rh_stats <- analyse_niche("Rhizosphere")
all_contrasts <- bind_rows(ph_stats$contrasts, rh_stats$contrasts)

# Bracket positions: dodged CK bars are at x - 0.18; Drought at x + 0.18.
bracket_data <- function(niche_name, stats_object) {
  sy <- setNames(stats_object$contrasts$symbol, stats_object$contrasts$comparison)
  if (niche_name == "Phyllosphere") {
    data.frame(
      x1 = c(0.82, 1.82, 0.82, 1.18),
      x2 = c(1.18, 2.18, 1.82, 2.18),
      y  = c(3.88e-5, 4.3e-6, 5.35e-5, 4.63e-5),
      h  = c(1.0e-6, 0.55e-6, 1.0e-6, 1.0e-6),
      label = c(sy["S7221: Drought vs CK"], sy["YN836: Drought vs CK"],
                sy["CK: S7221 vs YN836"], sy["Drought: S7221 vs YN836"])
    )
  } else {
    data.frame(
      x1 = c(0.82, 1.82, 0.82, 1.18),
      x2 = c(1.18, 2.18, 1.82, 2.18),
      y  = c(1.04e-3, 0.75e-3, 1.45e-3, 1.25e-3),
      h  = c(0.03e-3, 0.03e-3, 0.03e-3, 0.03e-3),
      label = c(sy["S7221: Drought vs CK"], sy["YN836: Drought vs CK"],
                sy["CK: S7221 vs YN836"], sy["Drought: S7221 vs YN836"])
    )
  }
}

draw_brackets <- function(p, b, text_offset) {
  p +
    geom_segment(data = b, aes(x = x1, xend = x2, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.55) +
    geom_segment(data = b, aes(x = x1, xend = x1, y = y, yend = y - h),
                 inherit.aes = FALSE, linewidth = 0.55) +
    geom_segment(data = b, aes(x = x2, xend = x2, y = y, yend = y - h),
                 inherit.aes = FALSE, linewidth = 0.55) +
    geom_text(data = b, aes(x = (x1 + x2)/2, y = y + text_offset, label = label),
              inherit.aes = FALSE, fontface = "bold", size = 4.3)
}

make_panel <- function(niche_name, stats_object, panel_tag) {
  z <- subset(dat, niche == niche_name)
  sm <- subset(summary_df, niche == niche_name)
  interaction_text <- paste0("Interaction P = ",
                             if (niche_name == "Phyllosphere")
                               formatC(stats_object$interaction_p, format = "f", digits = 4)
                             else
                               formatC(stats_object$interaction_p, format = "f", digits = 5))

  p <- ggplot(sm, aes(x = genotype, y = mean, fill = treatment)) +
    geom_col(position = position_dodge(width = 0.70), width = 0.58,
             color = "#3A3A3A", linewidth = 0.65) +
    geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem),
                  position = position_dodge(width = 0.70), width = 0.13,
                  linewidth = 0.65) +
    geom_point(data = z,
               aes(x = genotype, y = normalized_abundance, fill = treatment),
               position = position_jitterdodge(jitter.width = 0.08,
                                               dodge.width = 0.70,
                                               seed = 20261106),
               shape = 21, size = 2.35, stroke = 0.55,
               color = "#555555", inherit.aes = FALSE,
               show.legend = FALSE) +
    scale_fill_manual(values = c("CK" = "#6F95C1", "Drought" = "#F0C960")) +
    scale_x_discrete(labels = c("S7221" = "S7221\nDonor",
                                "YN836" = "YN836\nRecipient")) +
    labs(
      title = niche_name,
      subtitle = interaction_text,
      x = NULL,
      y = expression(italic(Enterobacter)~"abundance relative to total bacterial 16S"~(2^{-Delta*Ct})),
      tag = panel_tag,
      fill = NULL
    ) +
    theme_classic(base_size = 13, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = 17, hjust = 0.5),
      plot.subtitle = element_text(size = 11.5, hjust = 0.5, margin = margin(b = 6)),
      plot.tag = element_text(face = "bold", size = 17),
      plot.tag.position = c(0.015, 0.985),
      axis.title.y = element_text(size = 11.5, margin = margin(r = 9)),
      axis.text.x = element_text(size = 13, color = "black"),
      axis.text.y = element_text(size = 11.5, color = "black"),
      axis.line = element_line(linewidth = 0.65, color = "black"),
      axis.ticks = element_line(linewidth = 0.6, color = "black"),
      legend.position = c(0.88, 0.91),
      legend.key.size = grid::unit(0.72, "lines"),
      legend.text = element_text(size = 11.5),
      plot.margin = margin(10, 15, 10, 18)
    )

  if (niche_name == "Phyllosphere") {
    p <- p + scale_y_continuous(
      limits = c(0, 5.8e-5),
      breaks = seq(0, 5e-5, 1e-5),
      labels = label_scientific(digits = 0),
      expand = expansion(mult = c(0, 0))
    )
    draw_brackets(p, bracket_data(niche_name, stats_object), 0.8e-6)
  } else {
    p <- p + scale_y_continuous(
      limits = c(0, 1.58e-3),
      breaks = c(0, 0.0005, 0.0010, 0.0015),
      labels = label_number(accuracy = 0.0001),
      expand = expansion(mult = c(0, 0))
    )
    draw_brackets(p, bracket_data(niche_name, stats_object), 0.03e-3)
  }
}

p_ph <- make_panel("Phyllosphere", ph_stats, "a")
p_rh <- make_panel("Rhizosphere", rh_stats, "b")
combined <- p_ph + p_rh + plot_layout(ncol = 2, widths = c(1, 1))

write.csv(dat, file.path(out_dir, "Enterobacter_qPCR_processed_values.csv"), row.names = FALSE)
write.csv(summary_df, file.path(out_dir, "Enterobacter_qPCR_mean_SEM.csv"), row.names = FALSE)
write.csv(all_contrasts, file.path(out_dir, "Enterobacter_qPCR_planned_contrasts_Holm.csv"), row.names = FALSE)
write.csv(data.frame(
  niche = c("Phyllosphere", "Rhizosphere"),
  interaction_p = c(ph_stats$interaction_p, rh_stats$interaction_p)
), file.path(out_dir, "Enterobacter_qPCR_interaction_P.csv"), row.names = FALSE)

ggsave(file.path(out_dir, "Enterobacter_YN836_S7221_qPCR.png"), combined,
       width = 14, height = 5.7, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "Enterobacter_YN836_S7221_qPCR.pdf"), combined,
       width = 14, height = 5.7, device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "Enterobacter_YN836_S7221_qPCR.tif"), combined,
       width = 14, height = 5.7, dpi = 600, device = "tiff",
       compression = "lzw", bg = "white")

cat("Phyllosphere interaction P:", ph_stats$interaction_p, "\n")
cat("Rhizosphere interaction P:", rh_stats$interaction_p, "\n")
print(all_contrasts[, c("niche", "comparison", "p_holm", "symbol")])
