# Run with Rscript Supplementary_Fig_S34b_d.R [output_directory].
# The plotted measurements are the 30 observations supplied in the request.
args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
out <- if (length(args)) args[1] else if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1])))
} else "."
dir.create(out, recursive = TRUE, showWarnings = FALSE)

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

dat <- source_data_columns("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.33", "A2:D31",
                           c("sample", "height", "shoot", "root"), 2:4)
dat$sample <- sub("^SynCom ", "", dat$sample)

groups <- c("CK", "SynCom A", "SynCom A+B", "SynCom C", "SynCom C+D")
dat$group <- factor(sub("-[1-6]$", "", dat$sample),
                    levels = c("ck", "A", "A+B", "C", "C+D"), labels = groups)
dat$sample <- paste0(ifelse(dat$group == "CK", "ck", as.character(dat$group)),
                     "-", sub("^.*-", "", dat$sample))
stopifnot(nrow(dat) == 30, all(table(dat$group) == 6),
          anyDuplicated(dat$sample) == 0, !anyNA(dat))

# Each letter denotes a maximal set of mutually non-significant groups.
significance_letters <- function(significant, means) {
  order_mean <- order(means, decreasing = TRUE)
  significant <- significant[order_mean, order_mean, drop = FALSE]
  sets <- unlist(lapply(seq_along(order_mean), function(size) {
    combn(seq_along(order_mean), size, simplify = FALSE)
  }), recursive = FALSE)
  compatible <- Filter(function(idx) !any(significant[idx, idx]), sets)
  maximal <- Filter(function(idx) !any(vapply(compatible, function(other) {
    length(other) > length(idx) && all(idx %in% other)
  }, logical(1))), compatible)
  maximal <- maximal[order(vapply(maximal, min, integer(1)))]
  labels <- vapply(seq_along(order_mean), function(i) {
    included <- vapply(maximal, function(idx) i %in% idx, logical(1))
    paste0(letters[which(included)], collapse = "")
  }, character(1))
  labels <- labels[order(order_mean)]
  shared <- outer(labels, labels, Vectorize(function(a, b) {
    any(strsplit(a, "")[[1]] %in% strsplit(b, "")[[1]])
  }))
  stopifnot(all(shared == !significant[order(order_mean), order(order_mean)]))
  labels
}

analyse <- function(trait) {
  y <- dat[[trait]]
  fit <- aov(y ~ group, data = dat)
  a <- summary(fit)[[1]]
  n <- as.integer(table(dat$group))
  means <- as.numeric(tapply(y, dat$group, mean))
  sem <- as.numeric(tapply(y, dat$group, sd)) / sqrt(n)
  comparisons <- t(combn(seq_along(groups), 2))
  i <- comparisons[, 1]
  j <- comparisons[, 2]
  diff <- means[i] - means[j]
  # Two-sided Fisher LSD uses the common ANOVA residual mean square.
  se_diff <- sqrt(a[2, "Mean Sq"] * (1 / n[i] + 1 / n[j]))
  df <- df.residual(fit)
  t_stat <- diff / se_diff
  p <- 2 * pt(-abs(t_stat), df)
  p_bh <- p.adjust(p, method = "BH")
  p_anova <- a[1, "Pr(>F)"]
  significant <- matrix(FALSE, length(groups), length(groups))
  # Display pairwise significance only after a significant omnibus ANOVA.
  rejected <- p_anova < 0.05 & p_bh < 0.05
  significant[cbind(i, j)] <- rejected
  significant[cbind(j, i)] <- rejected
  list(
    anova = data.frame(trait, F = a[1, "F value"], df_group = a[1, "Df"],
                       df_residual = df, residual_MSE = a[2, "Mean Sq"], p_anova),
    pairwise = data.frame(trait, group1 = groups[i], group2 = groups[j],
                          mean_difference = diff, t_stat, df, p_lsd = p,
                          p_bh, significant = rejected),
    summary = data.frame(trait, group = groups, n, mean = means, sem,
                         letter = significance_letters(significant, means))
  )
}

traits <- c("shoot", "height", "root")
results <- setNames(lapply(traits, analyse), traits)
for (item in c("anova", "pairwise", "summary")) {
  table_out <- do.call(rbind, lapply(results, function(result) result[[item]]))
  write.csv(table_out, file.path(out, paste0("SynCom_", item, ".csv")),
            row.names = FALSE)
}

palette <- c("#D5E4F0", "#92CBDA", "#D2C1D7", "#D8A9CA", "#CB74AA")
ink <- "#2D3030"

draw_panel <- function(trait, panel, y_label, ticks, ylim) {
  y <- dat[[trait]]
  stats <- results[[trait]]$summary
  x <- seq_along(groups)
  plot(NA, xlim = c(0.45, 5.55), ylim = ylim, xaxs = "i", yaxs = "i",
       xlab = "", ylab = "", axes = FALSE, type = "n")
  mid_ticks <- head(ticks, -1) + diff(ticks) / 2
  abline(h = mid_ticks, col = "#EFEFEF", lwd = 0.65)
  abline(h = ticks, v = x, col = "#E5E5E5", lwd = 0.8)
  boxplot(y ~ dat$group, add = TRUE, axes = FALSE, boxwex = 0.57,
          col = palette, border = ink, outline = FALSE,
          lwd = 1.15, medlwd = 2, staplewex = 0.45, whisklty = 1)
  # Jitter is horizontal and deterministic. Plot all six observations per group.
  for (i in x) {
    values <- y[dat$group == groups[i]]
    offsets <- c(-0.17, 0.11, -0.07, 0.18, -0.12, 0.045)
    points(i + offsets, values, pch = 21, cex = 0.85, lwd = 0.85,
           col = ink, bg = palette[i])
  }
  labels_y <- as.numeric(tapply(y, dat$group, max)) + diff(ylim) * 0.050
  text(x, labels_y, stats$letter, font = 2, cex = 1.08, col = ink)
  axis(2, at = ticks, las = 1, tcl = -0.22, cex.axis = 1.06, lwd = 0)
  axis(1, at = x, labels = FALSE, tcl = -0.22, lwd = 0)
  box(lwd = 1.12, col = ink)
  text(x, par("usr")[3] - diff(ylim) * 0.034, groups,
       srt = 33, adj = 1, xpd = NA, cex = 1.05)
  mtext(y_label, side = 2, line = 2.75, cex = 1.08)
  mtext(panel, side = 3, line = 0.26, adj = 0, font = 2, cex = 1.43)
}

grDevices::cairo_pdf(file.path(out, "Supplementary_Fig_S34b_d_corrected.pdf"),
                     width = 13.5, height = 4.95, family = "sans", bg = "white")
par(mfrow = c(1, 3), mar = c(5.7, 4.65, 1.85, 0.8),
    oma = c(1.3, 0, 0.5, 0), mgp = c(2, 0.52, 0), col.axis = ink)
draw_panel("shoot", "b", "Shoot fresh weight (g/seedling)",
           seq(0.5, 2.0, 0.5), c(0.35, 2.12))
draw_panel("height", "c", "Plant height (cm)",
           seq(24, 36, 4), c(20, 36.45))
draw_panel("root", "d", "Root fresh weight (g/seedling)",
           seq(0.3, 1.1, 0.2), c(0.285, 1.2))
mtext("Circles: individual plants (n = 6 per treatment)",
      side = 1, line = -0.05, outer = TRUE, cex = 0.87, col = ink)
invisible(dev.off())

