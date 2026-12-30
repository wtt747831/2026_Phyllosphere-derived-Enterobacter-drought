# Fig. 4i colony-area boxplots. Requires ggplot2 and Cairo graphics support.
# Run: Rscript Fig_4i_colony_area.R [output_directory]
# Each species is analyzed separately. Two-sided Fisher LSD contrasts use
# the one-way ANOVA residual variance. BH correction covers all six
# pairwise comparisons within that species.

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

cells <- source_data_read("Source_Data_Fig.xlsx", "Fig.4i", "A2:E13")
panel <- function(labels, values) {
  id <- trimws(gsub("[[:space:]]+", " ", cells[[labels]]))
  pattern <- "^.+-(E[.] [^ -]+)( [^-]+)?-[0-9]+$"
  if (anyNA(id) || !all(grepl(pattern, id))) stop("Unexpected Fig.4i sample ID.")
  species <- sub(pattern, "\\1", id)
  treatment <- sub("-E[.].*$", "", id)
  treatment[treatment == "CK"] <- "Control"
  treatment[treatment == "Phenylalaine"] <- "Phenylalanine"
  replicate <- source_data_replicate(id)
  keys <- unique(treatment)
  stopifnot(length(unique(species)) == 1L, !anyDuplicated(data.frame(treatment, replicate)))
  y <- source_data_num(cells, values)
  result <- data.frame(species = species[1L], treatment = keys)
  for (j in sort(unique(replicate))) {
    rows <- which(replicate == j)
    result[[paste0("rep", j)]] <- y[rows][match(keys, treatment[rows])]
  }
  result
}
observations <- rbind(panel(1L, 2L), panel(4L, 5L))

groups <- c("Control", "Phenylalanine", "Cinnamic acid", "Caffeic acid")
species_names <- c("E. ludwigii", "E. bugandensis")
data <- data.frame(
  species = rep(observations$species, each = 3L),
  treatment = factor(rep(observations$treatment, each = 3L), levels = groups),
  replicate = rep(1:3, nrow(observations)),
  area = as.vector(t(as.matrix(observations[, 3:5])))
)
stopifnot(nrow(data) == 24L, all(is.finite(data$area)),
          all(table(data$species, data$treatment) == 3L))

# Assign a compact letter display. Every nonsignificant pair shares a
# letter, and significant pairs cannot share any letter.
compact_letters <- function(ordered_groups, significant) {
  subsets <- do.call(c, lapply(seq_along(ordered_groups), function(k) {
    combn(ordered_groups, k, simplify = FALSE)
  }))
  valid <- Filter(function(z) !any(significant[z, z]), subsets)
  upper <- upper.tri(significant)
  required_pairs <- which(upper & !significant, arr.ind = TRUE)
  nodes <- rownames(significant)
  required <- c(nodes, paste(nodes[required_pairs[, 1L]], nodes[required_pairs[, 2L]], sep = "|"))
  coverage <- lapply(valid, function(z) {
    selected <- nodes %in% z
    look <- required_pairs[selected[required_pairs[, 1L]] & selected[required_pairs[, 2L]], , drop = FALSE]
    c(z, paste(nodes[look[, 1L]], nodes[look[, 2L]], sep = "|"))
  })
  chosen <- NULL
  for (k in seq_along(valid)) {
    candidates <- combn(seq_along(valid), k, simplify = FALSE)
    for (index in candidates) {
      if (all(required %in% unlist(coverage[index]))) {
        chosen <- valid[index]
        break
      }
    }
    if (!is.null(chosen)) break
  }
  stopifnot(!is.null(chosen))
  priority <- vapply(chosen, function(z) min(match(z, ordered_groups)), integer(1))
  chosen <- chosen[order(priority, -lengths(chosen))]
  display <- setNames(rep("", length(ordered_groups)), ordered_groups)
  for (i in seq_along(chosen)) {
    display[chosen[[i]]] <- paste0(display[chosen[[i]]], letters[i])
  }
  display
}

analyze <- function(species_name) {
  x <- data[data$species == species_name, ]
  fit <- aov(area ~ treatment, data = x)
  an <- summary(fit)[[1L]]
  df <- df.residual(fit)
  mse <- deviance(fit) / df
  counts <- table(x$treatment)
  means <- tapply(x$area, x$treatment, mean)
  indices <- combn(seq_along(groups), 2L)
  a <- indices[1L, ]
  b <- indices[2L, ]
  d <- unname(means[a] - means[b])
  se <- sqrt(mse * (1 / as.numeric(counts[a]) + 1 / as.numeric(counts[b])))
  t <- d / se
  raw_p <- 2 * pt(abs(t), df, lower.tail = FALSE)
  pairwise <- data.frame(
    species = species_name, treatment_1 = groups[a], treatment_2 = groups[b],
    mean_difference = d, contrast_se = se, t = t, residual_df = df,
    anova_F = unname(an[1L, "F value"]), anova_p = unname(an[1L, "Pr(>F)"]),
    p_raw = raw_p, p_bh = p.adjust(raw_p, method = "BH")
  )
  pairwise$significant <- pairwise$p_bh < 0.05
  ref <- pairwise.t.test(x$area, x$treatment, p.adjust.method = "BH", pool.sd = TRUE)
  stopifnot(max(abs(ref$p.value[cbind(b - 1L, a)] - pairwise$p_bh)) < 1e-12)

  significantly_different <- matrix(FALSE, nrow = 4L, ncol = 4L, dimnames = list(groups, groups))
  significantly_different[cbind(a, b)] <- pairwise$significant
  significantly_different[cbind(b, a)] <- pairwise$significant
  cld <- compact_letters(names(sort(means, decreasing = TRUE)), significantly_different)
  shares_letter <- mapply(function(g1, g2) {
    length(intersect(strsplit(cld[[g1]], "")[[1L]], strsplit(cld[[g2]], "")[[1L]])) > 0L
  }, groups[a], groups[b])
  stopifnot(all(shares_letter == !pairwise$significant))
  annotation <- data.frame(treatment = factor(groups, levels = groups),
                           y = unname(tapply(x$area, x$treatment, max)) + .7,
                           letter = unname(cld[groups]))
  list(data = x, test = pairwise, annotation = annotation)
}

result <- lapply(species_names, analyze)
fills <- setNames(c("#9EC5D4", "#CEA8C4", "#ADC9B3", "#E4BBA7"), groups)

draw_panel <- function(k) {
  v <- result[[k]]
  x <- v$data
  y_label <- bquote(atop(italic(.(species_names[k]))~"colony area", "(mm"^2*")"))
  extent <- if (k == 1L) c(43.3, 68.4) else c(40, 67)
  ggplot(x, aes(treatment, area, fill = treatment)) +
    geom_boxplot(width = .41, linewidth = .7, color = "#343434",
                 staplewidth = .76, outlier.shape = NA) +
    geom_point(shape = 21, color = "#454545", alpha = .48, size = 1.7, stroke = .19,
               position = position_jitter(width = .025, height = 0, seed = 31)) +
    geom_text(data = v$annotation, aes(treatment, y, label = letter),
              inherit.aes = FALSE, size = 4.3, family = "sans") +
    scale_fill_manual(values = fills) +
    scale_y_continuous(breaks = c(45, 55, 65), minor_breaks = seq(40, 67.5, 2.5),
                       limits = extent, expand = expansion(mult = 0)) +
    labs(x = NULL, y = y_label) +
    theme_bw(base_size = 12, base_family = "sans") +
    theme(legend.position = "none", axis.title.y = element_text(size = 12, margin = margin(r = 8)),
          axis.text = element_text(color = "#141414"),
          axis.text.x = element_text(angle = 32, hjust = 1, vjust = 1, size = 11),
          panel.border = element_rect(color = "#363636", linewidth = .65),
          panel.grid.major = element_line(color = "#E6E6E6", linewidth = .58),
          panel.grid.minor.y = element_line(color = "#E9E9E9", linewidth = .35),
          plot.margin = margin(10, 9, 6, 9))
}

draw_figure <- function() {
  grid::grid.newpage()
  left <- ggplotGrob(draw_panel(1L))
  right <- ggplotGrob(draw_panel(2L))
  left$heights <- right$heights <- grid::unit.pmax(left$heights, right$heights)
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1L, 2L)))
  grid::pushViewport(grid::viewport(layout.pos.col = 1L))
  grid::grid.draw(left)
  grid::popViewport()
  grid::pushViewport(grid::viewport(layout.pos.col = 2L))
  grid::grid.draw(right)
  grid::popViewport()
  grid::grid.text("i", x = grid::unit(.045, "npc"), y = grid::unit(.992, "npc"),
                  just = c("left", "top"), gp = grid::gpar(fontsize = 17, fontface = "bold"))
  grid::popViewport()
}

save_figure <- function(open_device) {
  open_device()
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_figure()
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript Fig_4i_colony_area.R [output_directory]")
out <- if (length(args)) args[1L] else "."
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(out, "Fig_4i_colony_area")
save_figure(function() grDevices::cairo_pdf(paste0(stem, ".pdf"), width = 8.4, height = 3.8))
save_figure(function() grDevices::png(paste0(stem, ".png"), width = 8.4, height = 3.8,
                                      units = "in", res = 600, type = "cairo", bg = "white"))
comparisons <- do.call(rbind, lapply(result, function(r) r$test))
stopifnot(nrow(comparisons) == 12L)
write.csv(comparisons, file.path(out, "Fig_4i_Fisher_LSD_BH.csv"), row.names = FALSE)
for (k in seq_along(result)) {
  cat(species_names[k], "\n")
  print(result[[k]]$annotation[c("treatment", "letter")], row.names = FALSE)
}
print(comparisons[c("species", "treatment_1", "treatment_2", "p_bh")], row.names = FALSE)

