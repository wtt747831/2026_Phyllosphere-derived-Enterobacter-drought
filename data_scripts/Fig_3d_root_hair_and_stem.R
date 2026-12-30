# Rscript Fig_3d_root_hair_and_stem.R [output_directory]
# Each tissue is analysed separately by one-way ANOVA, two-sided pooled
# Fisher LSD for SynCom C vs CK, and BH adjustment within the tissue.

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

raw <- source_data_columns("Source_Data_Fig.xlsx", "Fig.3d", "A2:B25",
  c("sample", "value"), 2L)

groups <- c("CK", "SynCom C")
tissues <- c("Root hair", "Stem")
raw$tissue <- factor(sub("-.*$", "", raw$sample), levels = tissues)
raw$group <- factor(sub("^[^-]+-(.*)-[0-9]+$", "\\1", raw$sample), levels = groups)
raw$replicate <- as.integer(sub("^.*-([0-9]+)$", "\\1", raw$sample))
stopifnot(nrow(raw) == 24L, !anyDuplicated(raw$sample), !anyNA(raw),
          all(is.finite(raw$value)), all(xtabs(~ tissue + group + replicate, raw) == 1L))

analyze <- function(tissue) {
  x <- raw[raw$tissue == tissue, ]
  fit <- aov(value ~ group, data = x)
  tab <- summary(fit)[[1L]]
  vals <- split(x$value, x$group)
  n <- lengths(vals)
  means <- vapply(vals, mean, numeric(1L))
  sd <- vapply(vals, sd, numeric(1L))
  se <- sd / sqrt(n)
  df <- df.residual(fit)
  difference <- unname(diff(means))
  mse <- deviance(fit) / df
  t_stat <- difference / sqrt(mse * sum(1 / n))
  p <- 2 * pt(-abs(t_stat), df)
  p_bh <- p.adjust(p, method = "BH")
  stopifnot(isTRUE(all.equal(tab[1L, "Pr(>F)"], p)))
  mark <- if (p_bh < .001) "***" else if (p_bh < .01) "**" else if (p_bh < .05) "*" else ""
  summaries <- data.frame(tissue, group = groups, n = unname(n), mean = unname(means),
                          sd = unname(sd), sem = unname(se))
  tests <- data.frame(tissue, contrast = "SynCom C - CK", mean_difference = difference,
                      F = tab[1L, "F value"], t = t_stat, df_num = tab[1L, "Df"],
                      df_residual = df, p_raw = p, p_bh = p_bh, significance = mark)
  list(raw = x, summary = summaries, tests = tests)
}
result <- lapply(tissues, analyze)

library(grid)
canvas <- c(596, 1338)
panel <- data.frame(left = c(211.5, 215.7), top = c(87.5, 693), bottom = c(524, 1134),
                    maximum = c(20, 40), ck = c(314.8, 313.3), syncom = c(493.4, 492.3))
ticks <- list(seq(0, 20, 5), seq(0, 40, 10))
fills <- c("#D4D5D7", "#7C9E8B")
point_border <- c("#A8ABAE", "#385646")
# Reference positions are used only for the horizontal spread of the points.
# Vertical positions always come from the measured values.
point_x <- list(list(c(235, 296, 309, 321, 334, 346), c(462, 475, 487, 500, 513, 525)),
                list(c(281, 294, 307, 319, 332, 345), c(460, 473, 486, 498, 511, 524)))
u <- function(x) unit(x, "native")
uy <- function(y) u(canvas[2L] - y)
font <- function(size, face = "plain") {
  gpar(fontfamily = "Arial", fontsize = size, fontface = face, col = "#131313")
}
line <- function(x1, y1, x2, y2, width = 2.15) {
  grid.segments(u(x1), uy(y1), u(x2), uy(y2), gp = gpar(col = "#151515", lwd = width, lineend = "butt"))
}
draw_panel <- function(i) {
  f <- panel[i, ]
  z <- result[[i]]
  centers <- c(f$ck, f$syncom)
  y <- function(value) f$bottom - value * (f$bottom - f$top) / f$maximum
  yt <- y(ticks[[i]])
  line(f$left, f$top, f$left, f$bottom)
  line(f$left, f$bottom, f$syncom + 56, f$bottom, 1.25)
  line(f$left - 12, yt, f$left, yt, 2)
  grid.text(ticks[[i]], u(f$left - 15), uy(yt - 5), hjust = 1, gp = font(27))
  for (j in seq_along(groups)) {
    xi <- centers[j]
    m <- z$summary$mean[j]
    se <- z$summary$sem[j]
    grid.rect(u(xi), uy(y(m / 2)), width = u(109), height = u(f$bottom - y(m)),
              gp = gpar(fill = fills[j], col = "#36393F", lwd = 2.25, linejoin = "mitre"))
    line(xi, y(m - se), xi, y(m + se), 2.25)
    line(xi - 6.4, y(m - se), xi + 6.4, y(m - se), 2.25)
    line(xi - 6.4, y(m + se), xi + 6.4, y(m + se), 2.25)
    obs <- z$raw[z$raw$group == groups[j], ]
    obs <- obs[order(obs$replicate), ]
    grid.circle(u(point_x[[i]][[j]]), uy(y(obs$value)), r = u(if (j == 1L) 4.5 else 3.7),
                gp = gpar(fill = "#FFFFFFBF", col = point_border[j],
                          lwd = if (j == 1L) 1.75 else 1.3))
  }
  if (nzchar(z$tests$significance)) {
    highest <- max(z$raw$value[z$raw$group == "SynCom C"])
    grid.text(z$tests$significance, u(f$syncom - 2), uy(y(highest) - 23),
              gp = font(19, "bold"))
  }
  grid.text(groups, u(if (i == 1L) c(301, 503) else c(316, 543)),
            uy(if (i == 1L) c(544, 540) else c(1170, 1147)),
            rot = 38, hjust = 1, gp = font(if (i == 1L) 22.5 else 25.6))
}
draw <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, canvas[1L]), yscale = c(0, canvas[2L])))
  grid.text("d", u(21), uy(57), hjust = 0, gp = font(47, "bold"))
  grid.text("Average fluorescence intensity", u(76), uy(601), rot = 90, gp = font(26.1))
  draw_panel(1L)
  draw_panel(2L)
  popViewport()
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply at most one output directory.")
out <- if (length(args)) args[[1L]] else "."
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(out, "Fig_3d_fluorescence")
cairo_pdf(paste0(stem, ".pdf"), width = canvas[1L] / 150, height = canvas[2L] / 150,
          family = "Arial", bg = "white")
draw()
invisible(dev.off())
png(paste0(stem, ".png"), width = canvas[1L] * 4L, height = canvas[2L] * 4L,
    res = 600, type = "cairo", bg = "white")
draw()
invisible(dev.off())
summary <- do.call(rbind, lapply(result, `[[`, "summary"))
tests <- do.call(rbind, lapply(result, `[[`, "tests"))
write.csv(raw, paste0(stem, "_source_data.csv"), row.names = FALSE)
write.csv(summary, paste0(stem, "_summary.csv"), row.names = FALSE)
write.csv(tests, paste0(stem, "_tests.csv"), row.names = FALSE)
print(summary, row.names = FALSE)
print(tests, row.names = FALSE)
