# Run: Rscript Supplementary_Fig_S17d_S17e_S17f.R [output_directory]
# Mean +/- SEM; one-way ANOVA, two-sided Fisher LSD and BH FDR.
# The observations come from Suppl.Fig.18. Each panel analyses the five
# treatments shown in the reference, with BH applied to its 10 pairwise tests.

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

raw <- source_data_columns("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.18", "A2:D55",
  c("sample", "root_length", "plant_height", "root_fresh_weight"), 2:4)


groups <- c("CK", "SynCom C", "SynCom C+D", "Pb-SynCom C", "Pb-SynCom C+D")
palette <- setNames(c("#BDBDBD", "#3E6EAD", "#95BFD3", "#8667A8", "#C99DBD"), groups)
traits <- c("root_length", "plant_height", "root_fresh_weight")
raw$group <- sub("-[0-9]+$", "", raw$sample)
raw$replicate <- as.integer(sub("^.*-([0-9]+)$", "\\1", raw$sample))
raw$included_in_figure <- raw$group %in% groups
stopifnot(nrow(raw) == 54L, !anyDuplicated(raw$sample),
          all(table(raw$group) == 6L), all(is.finite(as.matrix(raw[traits]))))
included <- raw[raw$included_in_figure, ]
included$group <- factor(included$group, levels = groups)
stopifnot(all(table(included$group) == 6L))

# Find a minimal set of letters that covers all nonsignificant pairs.
compact_letters <- function(significant) {
  candidates <- unlist(lapply(seq_along(groups), function(k) {
    combn(seq_along(groups), k, simplify = FALSE)
  }), recursive = FALSE)
  candidates <- Filter(function(g) !any(significant[g, g]), candidates)
  possible <- lapply(candidates, function(g) {
    cover <- matrix(FALSE, length(groups), length(groups))
    cover[g, g] <- TRUE
    cover
  })
  required <- !significant
  for (k in seq_along(candidates)) {
    choices <- combn(seq_along(candidates), k, simplify = FALSE)
    valid <- vapply(choices, function(i) {
      all(!required | Reduce(`|`, possible[i]))
    }, logical(1))
    if (any(valid)) break
  }
  selected <- candidates[choices[[which(valid)[1L]]]]
  selected <- selected[order(vapply(selected, min, integer(1L)), -lengths(selected))]
  display <- setNames(rep("", length(groups)), groups)
  for (i in seq_along(selected)) {
    g <- selected[[i]]
    display[g] <- paste0(display[g], letters[i])
  }
  display
}

analyze <- function(trait) {
  values <- split(included[[trait]], included$group)
  fit <- aov(included[[trait]] ~ included$group)
  at <- summary(fit)[[1]]
  df <- df.residual(fit)
  mse <- deviance(fit) / df
  n <- lengths(values)
  means <- vapply(values, mean, numeric(1L))
  sd <- vapply(values, sd, numeric(1L))
  pair <- combn(groups, 2L)
  dif <- unname(means[pair[1, ]] - means[pair[2, ]])
  se <- unname(sqrt(mse * (1 / n[pair[1, ]] + 1 / n[pair[2, ]])))
  t <- dif / se
  p <- 2 * pt(-abs(t), df)
  bh <- p.adjust(p, method = "BH")
  sig <- bh < 0.05
  tests <- data.frame(trait, group_1 = pair[1, ], group_2 = pair[2, ],
                      mean_difference = dif, standard_error = se, t_value = t,
                      df, p_value = p, p_fdr = bh, significant_fdr = sig)
  significant <- matrix(FALSE, length(groups), length(groups), dimnames = list(groups, groups))
  significant[cbind(tests$group_1, tests$group_2)] <- sig
  significant[cbind(tests$group_2, tests$group_1)] <- sig
  label <- compact_letters(significant)
  shared <- mapply(function(a, b) {
    any(strsplit(label[a], "")[[1L]] %in% strsplit(label[b], "")[[1L]])
  }, tests$group_1, tests$group_2)
  check <- pairwise.t.test(included[[trait]], included$group, pool.sd = TRUE,
                           p.adjust.method = "BH")$p.value
  stopifnot(all(shared == !sig), isTRUE(all.equal(bh, unname(check[cbind(
    match(tests$group_2, rownames(check)), match(tests$group_1, colnames(check))
  )]))))
  summary <- data.frame(trait, group = groups, n = unname(n), mean = unname(means),
                        sd = unname(sd), sem = unname(sd / sqrt(n)), letter = unname(label))
  anova <- data.frame(trait, df_between = at[1, "Df"], df_within = df,
                      f_value = at[1, "F value"], p_value = at[1, "Pr(>F)"])
  list(summary = summary, tests = tests, anova = anova)
}

results <- setNames(lapply(traits, analyze), traits)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply at most one output directory.")
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
default_dir <- if (length(script_arg)) dirname(sub("^--file=", "", script_arg[1])) else "."
out <- if (length(args)) args[[1L]] else default_dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(out, "Supplementary_Fig_S17d_f")

# The coordinate system sets the panel bounds and artwork dimensions only.
# All data marks are scaled from the observed values and calculated summaries.
library(grid)
canvas <- c(2081, 651)
panel <- data.frame(
  tag = c("d", "e", "f"), axis_x = c(185, 860, 1534), top = c(44, 44, 55),
  baseline = c(417, 417, 429), tick_scale = c(15.24, 9.32, 571.5),
  title_x = c(73, 763, 1424), title_y = c(213, 239, 282),
  axis_title = c("Root length (cm)", "Plant height (cm/seedlings)",
                 "Root fresh weight (g/seedlings)")
)
ticks <- list(seq(0, 20, 5), seq(0, 30, 10), seq(0, .6, .2))
u <- function(x) unit(x, "native")
uy <- function(y) u(canvas[2] - y)
ink <- "#161616"
edge <- "#333333"
font <- function(size, face = "plain", col = ink) {
  gpar(fontfamily = "Arial", fontsize = size, fontface = face, col = col)
}
line <- function(x0, y0, x1, y1, color = ink, width = 1.8) {
  grid.segments(u(x0), uy(y0), u(x1), uy(y1), gp = gpar(col = color, lwd = width))
}

draw_panel <- function(i) {
  layout <- panel[i, ]
  trait <- traits[i]
  sm <- results[[trait]]$summary
  x <- layout$axis_x + 61 + 101.25 * (seq_along(groups) - 1)
  y <- function(value) layout$baseline - value * layout$tick_scale
  yt <- ticks[[i]]
  line(layout$axis_x, layout$baseline, layout$axis_x + 527, layout$baseline)
  line(layout$axis_x, layout$top, layout$axis_x, layout$baseline)
  line(layout$axis_x - 7, y(yt), layout$axis_x, y(yt))
  grid.text(sprintf(if (i == 3L) "%.2f" else "%.1f", yt),
            u(layout$axis_x - 12), uy(y(yt)), hjust = 1, gp = font(14.5))
  grid.text(layout$axis_title, u(layout$title_x), uy(layout$title_y), rot = 90,
            gp = font(16))
  grid.text(layout$tag, u(layout$axis_x - c(150, 166, 167)[i]), uy(layout$top),
            hjust = 0, gp = font(21, "bold", "black"))

  set.seed(20261019)
  for (j in seq_along(groups)) {
    color <- palette[[j]]
    xi <- x[j]
    values <- included[[trait]][included$group == groups[j]]
    avg <- sm$mean[j]
    err <- sm$sem[j]
    center <- y(avg / 2)
    grid.rect(u(xi), uy(center), width = u(69), height = u(avg * layout$tick_scale),
              gp = gpar(fill = color, col = edge, lwd = 1.75))
    line(xi, y(avg - err), xi, y(avg + err), width = 1.65)
    line(xi - 8, y(avg - err), xi + 8, y(avg - err), width = 1.65)
    line(xi - 8, y(avg + err), xi + 8, y(avg + err), width = 1.65)
    offsets <- runif(length(values), -10, 10)
    grid.circle(u(xi + offsets), uy(y(values)), r = u(6.5),
                gp = gpar(fill = color, col = edge, lwd = .95))
    top <- y(max(values, avg + err))
    grid.text(sm$letter[j], u(xi), uy(top - 12), gp = font(12, "bold"))
    line(xi, layout$baseline, xi, layout$baseline + 7, width = 1.5)
    grid.text(groups[j], u(xi + 14), uy(layout$baseline + 13), rot = 45,
              hjust = 1, gp = font(14.7))
  }
}

draw <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, canvas[1]), yscale = c(0, canvas[2])))
  for (i in seq_len(nrow(panel))) draw_panel(i)
  popViewport()
}

grDevices::cairo_pdf(paste0(stem, ".pdf"), width = canvas[1] / 150,
                      height = canvas[2] / 150, family = "Arial", bg = "white")
draw()
invisible(dev.off())
grDevices::png(paste0(stem, ".png"), width = canvas[1] * 2L, height = canvas[2] * 2L,
               res = 300, type = "cairo", bg = "white")
draw()
invisible(dev.off())

options(digits = 15)
for (entry in c("summary", "anova", "tests")) {
  result <- do.call(rbind, lapply(results, `[[`, entry))
  write.csv(result, paste0(stem, "_", entry, ".csv"), row.names = FALSE)
}
write.csv(raw, paste0(stem, "_source_data.csv"), row.names = FALSE)
print(do.call(rbind, lapply(results, `[[`, "summary")), row.names = FALSE)
