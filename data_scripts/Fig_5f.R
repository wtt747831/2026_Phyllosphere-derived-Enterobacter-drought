# Rscript Fig_5f_shoot_fresh_weight.R [output_directory]
# Data supplied by the user. The completed group has six measured values.
# Within each genotype: one-way ANOVA, two-sided pooled Fisher LSD, BH
# adjustment across all six pairwise treatment comparisons.
library(ggplot2)

genotypes <- c("WT", "pal-1", "pal-2")
groups <- c("CK", "CA", "SynCom C", "SynCom C+CA")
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

format_phenotype <- function(cells) {
  sample_id <- cells[[1]]
  pattern <- "^(WT|pal-[12])-(.+)-([0-9]+)$"
  stopifnot(all(grepl(pattern, sample_id)), !anyDuplicated(sample_id))
  data.frame(sample = sample_id, genotype = sub(pattern, "\\1", sample_id),
             treatment = sub(pattern, "\\2", sample_id),
             replicate = as.integer(sub(pattern, "\\3", sample_id)),
             value = source_data_num(cells, 2L))
}

raw <- format_phenotype(source_data_read("Source_Data_Fig.xlsx", "Fig.5f", "A2:B73"))

raw$genotype <- factor(raw$genotype, levels = genotypes)
raw$treatment <- factor(raw$treatment, levels = groups)
stopifnot(nrow(raw) == 72L, !anyDuplicated(raw$sample), !anyNA(raw),
          all(is.finite(raw$value)), all(xtabs(~ genotype + treatment + replicate, raw) == 1L))


compact_letters_exact <- function(group_order, pairwise, alpha = 0.05) {
  key <- function(a, b) paste(sort(c(a, b)), collapse = "-")
  sig <- vapply(which(pairwise$p_fdr < alpha), function(i) {
    key(pairwise$group_1[i], pairwise$group_2[i])
  }, character(1))
  nonsig <- vapply(which(pairwise$p_fdr >= alpha), function(i) {
    key(pairwise$group_1[i], pairwise$group_2[i])
  }, character(1))

  candidates <- unlist(lapply(seq_along(group_order), function(k) {
    combn(group_order, k, simplify = FALSE)
  }), recursive = FALSE)
  candidates <- Filter(function(z) {
    if (length(z) < 2L) return(TRUE)
    !any(vapply(combn(z, 2, simplify = FALSE), function(q) {
      key(q[1], q[2])
    }, character(1)) %in% sig)
  }, candidates)

  universe <- c(paste0("g:", group_order), paste0("p:", nonsig))
  coverage <- lapply(candidates, function(z) {
    c(
      paste0("g:", z),
      if (length(z) >= 2L) paste0("p:", vapply(combn(z, 2, simplify = FALSE), function(q) {
        key(q[1], q[2])
      }, character(1))) else character(0)
    )
  })

  selected <- NULL
  for (k in seq_along(candidates)) {
    choices <- combn(seq_along(candidates), k, simplify = FALSE)
    valid <- Filter(function(ii) all(universe %in% unique(unlist(coverage[ii]))), choices)
    if (length(valid)) {
      selected <- valid[[1]]
      break
    }
  }
  if (is.null(selected)) stop("Could not generate compact letters.")

  sets <- candidates[selected]
  sets <- sets[order(
    vapply(sets, function(z) min(match(z, group_order)), integer(1)),
    -vapply(sets, length, integer(1))
  )]
  letter_pool <- c(letters, paste0("a", letters))
  out <- setNames(rep("", length(group_order)), group_order)
  for (i in seq_along(sets)) out[sets[[i]]] <- paste0(out[sets[[i]]], letter_pool[i])

  # Verify every pair against its BH-adjusted P value; stop immediately on failure.
  for (i in seq_len(nrow(pairwise))) {
    a <- pairwise$group_1[i]; b <- pairwise$group_2[i]
    shared <- length(intersect(strsplit(out[a], "")[[1]], strsplit(out[b], "")[[1]])) > 0L
    significant <- pairwise$p_fdr[i] < alpha
    if (significant == shared) {
      stop("Compact-letter verification failed: ", a, " vs ", b)
    }
  }
  out
}

analyze <- function(genotype) {
  x <- raw[raw$genotype == genotype, ]
  fit <- aov(value ~ treatment, data = x)
  an <- summary(fit)[[1L]]
  vals <- split(x$value, x$treatment)
  means <- vapply(vals, mean, numeric(1))
  n <- lengths(vals)
  p <- combn(seq_along(groups), 2L)
  a <- p[1L, ]; b <- p[2L, ]
  mse <- an["Residuals", "Mean Sq"]
  df <- df.residual(fit)
  difference <- unname(means[a] - means[b])
  se <- unname(sqrt(mse * (1 / n[a] + 1 / n[b])))
  t <- difference / se
  raw_p <- 2 * pt(abs(t), df, lower.tail = FALSE)
  tests <- data.frame(genotype = genotype, group_1 = groups[a], group_2 = groups[b],
                      mean_difference = difference, se, t, residual_df = df,
                      anova_F = an[1L, "F value"], anova_p = an[1L, "Pr(>F)"],
                      p_value = raw_p, p_fdr = p.adjust(raw_p, "BH"))
  tests$significant <- tests$p_fdr < 0.05
  letters <- compact_letters_exact(names(sort(means, decreasing = TRUE)), tests)
  same <- mapply(function(i, j) {
    length(intersect(strsplit(letters[[i]], "")[[1L]],
                     strsplit(letters[[j]], "")[[1L]])) > 0L
  }, groups[a], groups[b])
  check <- pairwise.t.test(x$value, x$treatment, pool.sd = TRUE, p.adjust.method = "BH")
  stopifnot(max(abs(check$p.value[cbind(b - 1L, a)] - tests$p_fdr)) < 1e-12,
            all(same == !tests$significant))
  summary <- data.frame(genotype = genotype, treatment = factor(groups, levels = groups),
                        n = unname(n), median = unname(vapply(vals, median, numeric(1))),
                        q1 = unname(vapply(vals, quantile, numeric(1), probs = .25)),
                        q3 = unname(vapply(vals, quantile, numeric(1), probs = .75)),
                        letter = unname(letters[groups]),
                        label_y = unname(vapply(vals, max, numeric(1))) + .065)
  list(data = x, tests = tests, summary = summary)
}
result <- lapply(genotypes, analyze)

fills <- setNames(c("#D3DFEC", "#AFCEDC", "#C7BDD3", "#CBA8C3"), groups)
draw_panel <- function(k) {
  z <- result[[k]]
  bounds <- if (k == 1L) c(.31, 1.60) else if (k == 2L) c(.37, 1.51) else c(.27, 1.70)
  ticks <- if (k < 3L) c(.6, .9, 1.2, 1.5) else c(.4, .8, 1.2, 1.6)
  ggplot(z$data, aes(treatment, value)) +
    geom_boxplot(aes(fill = treatment), width = .71, outlier.shape = NA,
                 color = "#3A3A3A", linewidth = .57) +
    geom_point(aes(fill = treatment), shape = 21, color = "#555555", size = 2.05,
               alpha = .72, stroke = .46,
               position = position_jitter(width = .105, height = 0, seed = 20261108 + k)) +
    geom_text(data = z$summary, aes(treatment, label_y, label = letter),
              inherit.aes = FALSE, size = 4.25, color = "#161616") +
    annotate("text", x = .67, y = bounds[2L] - .07, label = genotypes[k],
             hjust = 0, vjust = 1, fontface = "italic", size = 4.6) +
    scale_fill_manual(values = fills, guide = "none") +
    scale_y_continuous(breaks = ticks, labels = function(x) sprintf("%.1f", x),
                       expand = expansion(mult = 0)) +
    coord_cartesian(ylim = bounds) +
    labs(x = NULL, y = "Shoot fresh weight (g/Seedlings)") +
    theme_bw(base_size = 11.5, base_family = "sans") +
    theme(
      axis.text = element_text(color = "#252525"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      axis.title.y = element_text(size = 11, margin = margin(r = 5)),
      panel.border = element_rect(color = "#3A3A3A", linewidth = .62),
      panel.grid.major = element_line(color = "#E5E5E5", linewidth = .55),
      panel.grid.minor = element_blank(),
      plot.margin = margin(9, 7, 6, 6)
    )
}

draw_figure <- function() {
  grid::grid.newpage()
  grobs <- lapply(seq_along(result), function(i) ggplotGrob(draw_panel(i)))
  heights <- do.call(grid::unit.pmax, lapply(grobs, function(g) g$heights))
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1L, length(grobs))))
  for (i in seq_along(grobs)) {
    grobs[[i]]$heights <- heights
    grid::pushViewport(grid::viewport(layout.pos.col = i))
    grid::grid.draw(grobs[[i]])
    grid::popViewport()
  }
  grid::popViewport()
}

save_figure <- function(open_device) {
  open_device()
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_figure()
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript Fig_5f_shoot_fresh_weight.R [output_directory]")
out <- if (length(args)) args[1L] else "."
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(out, "Fig_5f_shoot_fresh_weight")
save_figure(function() grDevices::cairo_pdf(paste0(stem, ".pdf"), width = 9.5, height = 3.7))
save_figure(function() grDevices::png(paste0(stem, ".png"), width = 9.5, height = 3.7,
                                      units = "in", res = 600, type = "cairo", bg = "white"))
tests <- do.call(rbind, lapply(result, function(x) x$tests))
summary <- do.call(rbind, lapply(result, function(x) x$summary))
stopifnot(nrow(tests) == 18L)
write.csv(tests, file.path(out, "Fig_5f_Fisher_LSD_BH.csv"), row.names = FALSE)
print(summary[, setdiff(names(summary), "label_y")], row.names = FALSE)

