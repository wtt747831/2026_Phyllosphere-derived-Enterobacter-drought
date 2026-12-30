# Rscript Supplementary_Fig_S17a_S17b_S17c.R [output_directory]
# Reproduce the upper three panels using Suppl.Fig.18 in the source workbook;
# the original seven-group selection retains 42 observations per trait.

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

groups <- c("CK", "SynCom A", "SynCom B", "SynCom C", "SynCom D", "SynCom A+B", "SynCom C+D")
traits <- c("root_length", "plant_height", "root_fresh_weight")
trait_labels <- c("Root length (cm)", "Plant height (cm/seedlings)", "Root fresh weight (g/seedlings)")
raw$group <- sub("-[0-9]+$", "", raw$sample)
raw$replicate <- as.integer(sub("^.*-([0-9]+)$", "\\1", raw$sample))
raw$included_in_figure <- raw$group %in% groups
x <- raw[raw$included_in_figure, ]
x$group <- factor(x$group, levels = groups)
stopifnot(nrow(raw) == 54L, !anyDuplicated(raw$sample), !anyNA(raw),
          all(is.finite(as.matrix(raw[traits]))), nrow(x) == 42L,
          all(xtabs(~ group + replicate, x) == 1L))

compact_letters <- function(groups, pairwise, alpha = 0.05) {
  key <- function(a,b) paste(sort(c(a,b)), collapse="-")
  sig <- vapply(which(pairwise$p_fdr < alpha), function(i) key(pairwise$group_1[i], pairwise$group_2[i]), character(1))
  nonsig <- vapply(which(pairwise$p_fdr >= alpha), function(i) key(pairwise$group_1[i], pairwise$group_2[i]), character(1))
  candidates <- unlist(lapply(seq_along(groups), function(k) combn(groups,k,simplify=FALSE)), recursive=FALSE)
  candidates <- Filter(function(z) { if(length(z)<2) return(TRUE); !any(vapply(combn(z,2,simplify=FALSE), function(q) key(q[1],q[2]), character(1)) %in% sig) }, candidates)
  universe <- c(paste0("g:",groups), paste0("p:",nonsig))
  cov <- lapply(candidates, function(z) c(paste0("g:",z), if(length(z)>=2) paste0("p:",vapply(combn(z,2,simplify=FALSE), function(q) key(q[1],q[2]), character(1)))))
  selected <- NULL
  for(k in seq_along(candidates)) { cc <- combn(seq_along(candidates), k, simplify=FALSE); ok <- Filter(function(ii) all(universe %in% unique(unlist(cov[ii]))), cc); if(length(ok)){selected <- ok[[1]]; break}}
  if(is.null(selected)) stop("Could not generate compact-letter display")
  sets <- candidates[selected]; sets <- sets[order(vapply(sets,function(z)min(match(z,groups)),integer(1)), -vapply(sets,length,integer(1)))]
  pool <- c(letters, paste0("a",letters)); out <- setNames(rep("",length(groups)),groups)
  for(i in seq_along(sets)) out[sets[[i]]] <- paste0(out[sets[[i]]],pool[i])
  out
}

analyze <- function(trait) {
  vals <- split(x[[trait]], x$group)
  n <- lengths(vals)
  means <- vapply(vals, mean, numeric(1L))
  sd <- vapply(vals, sd, numeric(1L))
  fit <- aov(x[[trait]] ~ x$group)
  tab <- summary(fit)[[1L]]
  df <- df.residual(fit)
  mse <- deviance(fit) / df
  pair <- combn(seq_along(groups), 2L)
  a <- pair[1, ]
  b <- pair[2, ]
  difference <- unname(means[a] - means[b])
  se <- unname(sqrt(mse * (1 / n[a] + 1 / n[b])))
  t_stat <- difference / se
  p <- 2 * pt(-abs(t_stat), df)
  fdr <- p.adjust(p, "BH")
  tests <- data.frame(trait, group_1 = groups[a], group_2 = groups[b],
                      mean_difference = difference, se, t_stat, df,
                      p_raw = p, p_fdr = fdr, significant = fdr < .05)
  letter <- compact_letters(groups, tests)
  reference <- pairwise.t.test(x[[trait]], x$group, pool.sd = TRUE, p.adjust.method = "BH")$p.value
  shared <- mapply(function(i, j) {
    any(strsplit(letter[[i]], "")[[1L]] %in% strsplit(letter[[j]], "")[[1L]])
  }, groups[a], groups[b])
  stopifnot(max(abs(fdr - reference[cbind(b - 1L, a)])) < 1e-12,
            all(shared == !tests$significant))
  summary <- data.frame(trait, group = groups, n = unname(n), mean = unname(means),
                        sd = unname(sd), sem = unname(sd / sqrt(n)),
                        letter = unname(letter[groups]))
  anova <- data.frame(trait, df_treatment = tab[1L, "Df"], df_residual = df,
                      F = tab[1L, "F value"], P = tab[1L, "Pr(>F)"])
  list(vals = vals, summary = summary, tests = tests, anova = anova)
}
results <- lapply(traits, analyze)

library(grid)
canvas <- c(2219, 654)
panels <- data.frame(left = c(192.5, 912.3, 1629), first = c(239.6, 959.2, 1675.5),
                     top = c(42, 42, 51), baseline = c(470.6, 470.6, 480.3),
                     scale = c(18.49, 10.955, 868), title_x = c(52, 804, 1514))
ticks <- list(seq(0, 20, 5), seq(0, 30, 10), seq(0, .4, .1))
fills <- c("#BDBDBD", "#396AAB", "#9AC5DA", "#8567A7", "#CEA3C2", "#EAAE61", "#DFB29E")
label_floor <- list(c(128, 128, 128, 106, 140, 140, 141),
                    c(119, 119, 110, 118, 119, 119, 119),
                    c(174, 174, 174, 176, 174, 174, 152))
u <- function(x) unit(x, "native")
uy <- function(y) u(canvas[2L] - y)
font <- function(size, face = "plain") {
  gpar(fontfamily = "Arial", fontsize = size, fontface = face, col = "#141414")
}
line <- function(x1, y1, x2, y2, width = 1.35) {
  grid.segments(u(x1), uy(y1), u(x2), uy(y2), gp = gpar(col = "#151515", lwd = width, lineend = "butt"))
}
draw_panel <- function(i) {
  f <- panels[i, ]
  z <- results[[i]]
  centers <- f$first + 77.9 * (seq_along(groups) - 1L)
  y <- function(v) f$baseline - f$scale * v
  yt <- y(ticks[[i]])
  line(f$left, f$top, f$left, f$baseline)
  line(f$left, f$baseline, f$left + 562, f$baseline)
  line(f$left - 6, yt, f$left, yt)
  line(centers, f$baseline, centers, f$baseline + 6)
  grid.text(sprintf(if (i == 3L) "%.2f" else "%.1f", ticks[[i]]),
            u(f$left - 9), uy(yt), hjust = 1, gp = font(16))
  grid.text(trait_labels[i], u(f$title_x), uy(c(257, 257, 278)[i]), rot = 90, gp = font(17))
  grid.text(letters[i], u(c(16, 746, 1462)[i]), uy(c(54, 48, 53)[i]),
            hjust = 0, gp = font(23, "bold"))
  grid.text(groups, u(centers + 14), uy(f$baseline + 19), rot = 40,
            hjust = 1, gp = font(17))

  set.seed(20261019)
  for (j in seq_along(groups)) {
    xi <- centers[j]
    m <- z$summary$mean[j]
    se <- z$summary$sem[j]
    grid.rect(u(xi), uy(y(m / 2)), width = u(53.8), height = u(f$baseline - y(m)),
              gp = gpar(fill = fills[j], col = "#333333", lwd = 1.65, linejoin = "mitre"))
    line(xi, y(m - se), xi, y(m + se), 1.7)
    line(xi - 6, y(m - se), xi + 6, y(m - se), 1.7)
    line(xi - 6, y(m + se), xi + 6, y(m + se), 1.7)
    v <- z$vals[[j]]
    dx <- runif(length(v), -8.5, 8.5)
    grid.circle(u(xi + dx), uy(y(v)), r = u(6.75),
                gp = gpar(fill = fills[j], col = "#3B3B3B", lwd = .85))
    letter_y <- min(label_floor[[i]][j], y(max(c(v, m + se))) - 16)
    grid.text(z$summary$letter[j], u(xi), uy(letter_y), gp = font(16, "bold"))
  }
}
draw <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, canvas[1L]), yscale = c(0, canvas[2L])))
  for (i in seq_along(traits)) draw_panel(i)
  popViewport()
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply at most one output directory.")
out <- if (length(args)) args[[1L]] else "."
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(out, "Supplementary_Fig_S17a-c")
cairo_pdf(paste0(stem, ".pdf"), canvas[1L] / 150, canvas[2L] / 150, family = "Arial", bg = "white")
draw()
invisible(dev.off())
png(paste0(stem, ".png"), width = canvas[1L] * 4L, height = canvas[2L] * 4L,
    res = 600, type = "cairo", bg = "white")
draw()
invisible(dev.off())
for (key in c("summary", "tests", "anova")) {
  tab <- do.call(rbind, lapply(results, `[[`, key))
  write.csv(tab, paste0(stem, "_", key, ".csv"), row.names = FALSE)
}
write.csv(raw, paste0(stem, "_source_data.csv"), row.names = FALSE)
print(do.call(rbind, lapply(results, `[[`, "summary")), row.names = FALSE)
