# Rscript Fig_5f_root_fresh_weight.R [output_directory]
# Root fresh-weight observations come from Suppl.Fig.32 (n = 6 per group).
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

raw <- rbind(
  format_phenotype(source_data_read("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.32", "A3:B26")),
  format_phenotype(source_data_read("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.32", "D3:E26")),
  format_phenotype(source_data_read("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.32", "G3:H26"))
)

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
# Compute the box hinges and 1.5-IQR whiskers using the original ggplot2 stat.
panel_stats <- lapply(seq_along(result), function(i) {
  z <- result[[i]]
  p <- ggplot(z$data, aes(treatment, value)) +
    geom_boxplot(outlier.shape = NA) +
    geom_point(position = position_jitter(width = .11, height = 0, seed = 20261108 + i))
  layers <- ggplot_build(p)$data
  stopifnot(nrow(layers[[1L]]) == 4L, nrow(layers[[2L]]) == 24L,
            all(layers[[2L]]$y == z$data$value),
            isTRUE(all.equal(layers[[1L]]$lower, z$summary$q1)),
            isTRUE(all.equal(layers[[1L]]$middle, z$summary$median)),
            isTRUE(all.equal(layers[[1L]]$upper, z$summary$q3)))
  list(box = layers[[1L]], points = layers[[2L]])
})

library(grid)
figure_size <- c(2076, 639)
limits <- list(c(.329, 2.041), c(.541, 2.027), c(.504, 1.876))
ticks <- list(c(.5, 1, 1.5, 2), c(1, 1.5, 2), c(1, 1.5))
frame <- data.frame(left = c(138, 844, 1519), right = c(679, 1388, 2062),
                    top = c(51, 49, 51), bottom = c(469, 467, 470),
                    title_x = c(56, 754, 1447))
u <- function(x) unit(x, "native")
uy <- function(y) u(figure_size[2L] - y)
ink <- "#151515"
edge <- "#333333"
pen <- function(size, face = "plain", color = ink) {
  gpar(fontfamily = "Arial", fontsize = size, fontface = face, col = color)
}
line <- function(x1, y1, x2, y2, width, color = edge) {
  grid.segments(u(x1), uy(y1), u(x2), uy(y2), gp = gpar(lwd = width, col = color, lineend = "butt"))
}
draw_panel <- function(i) {
  f <- frame[i, ]
  span <- f$right - f$left
  lim <- limits[[i]]
  x <- function(g) f$left + (g - .4) / 4.2 * span
  y <- function(v) f$bottom - (v - lim[1L]) / diff(lim) * (f$bottom - f$top)
  centers <- x(seq_along(groups))
  yt <- y(ticks[[i]])
  grid_width <- if (i == 1L) 1.65 else 1.15
  line(centers, f$top, centers, f$bottom, grid_width, "#E2E2E2")
  line(f$left, yt, f$right, yt, grid_width, "#E1E1E1")
  grid.rect(u((f$left + f$right) / 2), uy((f$top + f$bottom) / 2),
            width = u(span), height = u(f$bottom - f$top),
            gp = gpar(col = "#303030", fill = NA, lwd = 1.15))
  line(f$left - 7, yt, f$left, yt, 1.2)
  line(centers, f$bottom, centers, f$bottom + 6, 1.2)
  grid.text(sprintf("%.1f", ticks[[i]]), u(f$left - 13), uy(yt - 3),
            hjust = 1, gp = pen(13.6))
  grid.text("Root fresh weight (g/Seedlings)", u(f$title_x), uy(244),
            rot = 90, gp = pen(13.6))
  grid.text(groups, u(centers + c(11, 13, 30, 44)),
            uy(f$bottom + c(37, 37, 24, 13)), rot = 45, hjust = 1, gp = pen(13.6))
  grid.text(genotypes[i], u(f$left + 38), uy(122), hjust = 0,
            gp = pen(13.7, if (i == 1L) "plain" else "italic"))
  tag <- c("a", "", "c")[i]
  if (nzchar(tag)) {
    grid.text(tag, u(c(13, 0, 1404)[i]), uy(c(43, 0, 52)[i]), hjust = 0,
              gp = pen(17.5, "bold", "black"))
  }
  box <- panel_stats[[i]]$box
  whisker_width <- if (i == 1L) 1.8 else 1.12
  median_width <- if (i == 1L) 4.0 else 1.12
  half_width <- span / 4.2 * .36
  line(centers, y(box$ymin), centers, y(box$lower), whisker_width)
  line(centers, y(box$upper), centers, y(box$ymax), whisker_width)
  grid.rect(u(centers), uy(y((box$lower + box$upper) / 2)),
            width = u(2 * half_width), height = u(y(box$lower) - y(box$upper)),
            gp = gpar(fill = unname(fills), col = edge, lwd = whisker_width))
  line(centers - half_width, y(box$middle), centers + half_width, y(box$middle), median_width)
  raw_points <- panel_stats[[i]]$points
  obs <- result[[i]]$data
  grid.circle(u(x(raw_points$x)), uy(y(raw_points$y)), r = u(5.8),
              gp = gpar(fill = adjustcolor(fills[as.character(obs$treatment)], alpha.f = .68),
                        col = "#777777", lwd = .85))
  annotation <- result[[i]]$summary
  grid.text(annotation$letter, u(centers + c(0, 4, 3, 5)),
            uy(y(annotation$label_y) - 11), gp = pen(13.5, "bold"))
}

draw_figure <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, figure_size[1L]), yscale = c(0, figure_size[2L])))
  for (i in seq_along(result)) draw_panel(i)
  popViewport()
}

save_figure <- function(open_device) {
  open_device()
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_figure()
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript Fig_5f_root_fresh_weight.R [output_directory]")
out <- if (length(args)) args[1L] else "."
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(out, "Fig_5f_root_fresh_weight")
save_figure(function() grDevices::cairo_pdf(paste0(stem, ".pdf"), width = 13.84, height = 4.26))
save_figure(function() grDevices::png(paste0(stem, ".png"), width = 13.84, height = 4.26,
                                      units = "in", res = 600, type = "cairo", bg = "white"))
tests <- do.call(rbind, lapply(result, function(x) x$tests))
summary <- do.call(rbind, lapply(result, function(x) x$summary))
stopifnot(nrow(tests) == 18L)
write.csv(tests, file.path(out, "Root_fresh_weight_Fisher_LSD_BH.csv"), row.names = FALSE)
plot_boxes <- do.call(rbind, lapply(seq_along(result), function(i) {
  box <- panel_stats[[i]]$box
  data.frame(genotype = genotypes[i], treatment = groups,
             lower_whisker = box$ymin, upper_whisker = box$ymax)
}))
stopifnot(all(summary$genotype == plot_boxes$genotype),
          all(as.character(summary$treatment) == plot_boxes$treatment))
summary <- cbind(summary[, setdiff(names(summary), "label_y")], plot_boxes[3:4])
write.csv(summary, file.path(out, "Root_fresh_weight_boxplot_summary.csv"), row.names = FALSE)
write.csv(raw, file.path(out, "Root_fresh_weight_source_data.csv"), row.names = FALSE)
print(summary, row.names = FALSE)

