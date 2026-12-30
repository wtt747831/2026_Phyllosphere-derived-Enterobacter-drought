# Run with: Rscript Fig_3c_combined.R [output_directory]
# Requires ggplot2 and Cairo graphics support. Observations come from Fig.3c in the source workbook.
# The same six measured CK values are used in both panels.

library(ggplot2)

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

cells <- source_data_read("Source_Data_Fig.xlsx", "Fig.3c", "A2:B73")
group <- sub("-?[0-9]+$", "", cells[[1]])
replicate <- source_data_replicate(cells[[1]])
groups_source <- unique(group)
stopifnot(!anyDuplicated(data.frame(group, replicate)))
readings <- source_data_num(cells, 2L)
wide <- data.frame(group = groups_source)
for (j in sort(unique(replicate))) {
  rows <- which(replicate == j)
  wide[[paste0("r", j)]] <- readings[rows][match(groups_source, group[rows])]
}

stopifnot(nrow(wide) == 12L, ncol(wide) == 7L, anyDuplicated(wide$group) == 0L,
          all(is.finite(as.matrix(wide[-1]))))
raw <- data.frame(
  group = rep(wide$group, each = 6L),
  replicate = rep(1:6, nrow(wide)),
  value = as.vector(t(as.matrix(wide[-1L])))
)
panels <- list(Without_Pb = wide$group[1:7], With_Pb = wide$group[c(1, 8:12)])
labels <- setNames(c("CK", "A", "B", "C", "D", "A+B", "C+D",
                     "CK-Pb", "Pb-A", "Pb-A+B", "Pb-C", "Pb-C+D"), wide$group)
colors <- setNames(c("#B7B7B7", "#4B6898", "#A6C0D2", "#8271A5", "#C2A4BC",
                     "#D8AC70", "#D0AD9C", "#D3D3D3", "#4B6898", "#D8AC70",
                     "#8271A5", "#D0AD9C"), wide$group)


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

analyze_panel <- function(panel, groups) {
  x <- raw[raw$group %in% groups, ]
  x$group <- factor(x$group, levels = groups)
  fit <- aov(value ~ group, data = x)
  by_group <- split(x$value, x$group)
  n <- unname(lengths(by_group))
  avg <- unname(vapply(by_group, mean, numeric(1)))
  sem <- unname(vapply(by_group, sd, numeric(1))) / sqrt(n)
  highest <- unname(vapply(by_group, max, numeric(1)))
  df <- df.residual(fit)
  mse <- deviance(fit) / df
  pairs <- combn(seq_along(groups), 2)
  a <- pairs[1, ]
  b <- pairs[2, ]
  difference <- avg[a] - avg[b]
  se <- sqrt(mse * (1 / n[a] + 1 / n[b]))
  t_score <- difference / se
  p <- 2 * pt(abs(t_score), df, lower.tail = FALSE)
  at <- summary(fit)[[1]]
  tests <- data.frame(panel = panel, group_1 = groups[a], group_2 = groups[b],
                      mean_difference = difference, contrast_se = se, t = t_score,
                      residual_df = df, anova_F = unname(at[1, "F value"]),
                      anova_p = unname(at[1, "Pr(>F)"]), p_raw = p, p_fdr = p.adjust(p, "BH"))
  tests$significant_fdr <- tests$p_fdr < 0.05
  cld <- compact_letters(groups, tests)
  sm <- data.frame(panel = panel, group = factor(groups, levels = groups),
                   n = n, mean = avg, sem = sem, letter = unname(cld[groups]),
                   label_y = pmax(highest, avg + sem) + .063)

  reference <- pairwise.t.test(x$value, x$group, pool.sd = TRUE, p.adjust.method = "BH")$p.value
  p_check <- reference[cbind(b - 1L, a)]
  shared <- mapply(function(u, v) {
    length(intersect(strsplit(cld[[u]], "")[[1L]], strsplit(cld[[v]], "")[[1L]])) > 0
  }, tests$group_1, tests$group_2)
  stopifnot(all(n == 6L), max(abs(tests$p_fdr - p_check)) < 1e-12,
            all(shared == !tests$significant_fdr))
  list(data = x, summary = sm, tests = tests)
}

result <- Map(analyze_panel, names(panels), panels)
stopifnot(nrow(raw) == 72L, nrow(result[[1]]$data) == 42L, nrow(result[[2]]$data) == 36L,
          identical(result[[1]]$data$value[result[[1]]$data$group == "CK"],
                    result[[2]]$data$value[result[[2]]$data$group == "CK"]))

make_panel <- function(r, upper) {
  ymax <- if (upper) 1.43 else 1.79
  ticks <- if (upper) c(0, .5, 1) else c(0, .5, 1, 1.5)
  ggplot() +
    geom_col(data = r$summary, aes(group, mean, fill = group), width = .68,
             linewidth = .56, color = "#333333") +
    geom_errorbar(data = r$summary, aes(group, ymin = mean - sem, ymax = mean + sem),
                  width = .16, linewidth = .58) +
    geom_point(data = r$data, aes(group, value, fill = group), shape = 21,
               color = "#333333", size = 2.35, stroke = .52,
               position = position_jitter(width = .11, height = 0, seed = 20261019)) +
    geom_text(data = r$summary, aes(group, label_y, label = letter), family = "sans", size = 4.8) +
    scale_fill_manual(values = colors) +
    scale_x_discrete(labels = labels) +
    scale_y_continuous(breaks = ticks, labels = function(x) sprintf("%.1f", x),
                       limits = c(0, ymax), expand = expansion(mult = 0)) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 12, base_family = "sans") +
    theme(
      legend.position = "none",
      axis.line = element_line(linewidth = .52, color = "#111111"),
      axis.ticks = element_line(linewidth = .45, color = "#111111"),
      axis.text = element_text(color = "#111111"),
      axis.text.y = element_text(size = 12),
      axis.text.x = element_text(size = 13, angle = if (upper) 0 else 27,
                                 hjust = if (upper) .5 else 1, vjust = 1),
      plot.margin = margin(5, 8, 3, 2)
    )
}

draw_figure <- function() {
  grid::grid.newpage()
  top <- ggplotGrob(make_panel(result[[1L]], TRUE))
  bottom <- ggplotGrob(make_panel(result[[2L]], FALSE))
  common_widths <- grid::unit.pmax(top$widths, bottom$widths)
  top$widths <- bottom$widths <- common_widths
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 3, ncol = 2,
    heights = grid::unit(c(1, .027, 1.10), "null"),
    widths = grid::unit.c(grid::unit(.45, "in"), grid::unit(1, "null"))
  )))
  grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
  grid::grid.draw(top)
  grid::popViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = 3, layout.pos.col = 2))
  grid::grid.draw(bottom)
  grid::popViewport()
  grid::grid.text("Shoot fresh weight (g/seedling)", x = grid::unit(.22, "in"),
                  y = grid::unit(.53, "npc"), rot = 90,
                  gp = grid::gpar(fontfamily = "sans", fontsize = 14))
  grid::grid.text("c", x = grid::unit(.075, "in"), y = grid::unit(.985, "npc"),
                  just = c("left", "top"),
                  gp = grid::gpar(fontfamily = "sans", fontsize = 20, fontface = "bold"))
  grid::popViewport()
}

save_figure <- function(open_device) {
  open_device()
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_figure()
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript Fig_3c_combined.R [output_directory]")
out <- if (length(args)) args[1L] else "."
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(out, "Fig_3c_combined")
save_figure(function() grDevices::cairo_pdf(paste0(stem, ".pdf"), width = 5, height = 5.75))
save_figure(function() grDevices::png(paste0(stem, ".png"), width = 5, height = 5.75,
                                      units = "in", res = 600, type = "cairo", bg = "white"))
tests <- do.call(rbind, lapply(result, function(x) x$tests))
summary_data <- do.call(rbind, lapply(result, function(x) x$summary))
stopifnot(nrow(tests) == 36L)
write.csv(tests, file.path(out, "Fig_3c_Fisher_LSD_BH.csv"), row.names = FALSE)
print(summary_data[c("panel", "group", "n", "mean", "sem", "letter")], row.names = FALSE)

