# Rscript Fig_5c_PAL.R [output_directory]
# Target and Actin Ct values come from Fig.5c in the source workbook.
# ANOVA and two-sided pooled-error Fisher LSD are performed on 2^(-DeltaDeltaCt).
# BH controls FDR across the six pairwise treatment contrasts for this gene.

library(ggplot2)

target <- "PAL"
groups <- c("CK", "SP", "SSP", "RSP")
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

cells <- source_data_read("Source_Data_Fig.xlsx", "Fig.5c", "A2:C97")
gene <- tolower(cells[[2]])
target_rows <- which(gene == tolower(target))
actin_rows <- which(gene == "act")
ids <- sub("^RS-([0-9]+)$", "SP-\\1", cells[[1]])
stopifnot(!anyDuplicated(ids[target_rows]), !anyDuplicated(ids[actin_rows]),
          setequal(ids[target_rows], ids[actin_rows]))
y <- source_data_num(cells, 3L)
ref <- actin_rows[match(ids[target_rows], ids[actin_rows])]
ct <- data.frame(sample = ids[target_rows],
                 group = sub("-[0-9]+$", "", ids[target_rows]),
                 Ct_target = y[target_rows], Ct_actin = y[ref])

ct$group <- factor(ct$group, levels = groups)
stopifnot(nrow(ct) == 32L, !anyDuplicated(ct$sample), !anyNA(ct),
          all(table(ct$group) == 8L), all(is.finite(ct$Ct_target)), all(is.finite(ct$Ct_actin)))

ct$delta_ct <- ct$Ct_target - ct$Ct_actin
baseline <- mean(ct$delta_ct[ct$group == "CK"])
ct$delta_delta_ct <- ct$delta_ct - baseline
ct$relative_mrna <- 2^(-ct$delta_delta_ct)

model <- aov(relative_mrna ~ group, data = ct)
anova <- summary(model)[[1L]]
by_group <- split(ct$relative_mrna, ct$group)
n <- lengths(by_group)
means <- vapply(by_group, mean, numeric(1))
pairs <- combn(seq_along(groups), 2L)
a <- pairs[1L, ]
b <- pairs[2L, ]
difference <- unname(means[a] - means[b])
mse <- anova["Residuals", "Mean Sq"]
df <- df.residual(model)
se <- unname(sqrt(mse * (1 / n[a] + 1 / n[b])))
t_value <- difference / se
p_raw <- 2 * pt(abs(t_value), df, lower.tail = FALSE)
tests <- data.frame(group1 = groups[a], group2 = groups[b], difference,
                    pooled_mse = mse, contrast_se = se, t = t_value, df = df,
                    anova_F = anova[1L, "F value"], anova_p = anova[1L, "Pr(>F)"],
                    p_raw, p_bh = p.adjust(p_raw, "BH"))
tests$significant <- tests$p_bh < 0.05
reference <- pairwise.t.test(ct$relative_mrna, ct$group, pool.sd = TRUE, p.adjust.method = "BH")
stopifnot(max(abs(reference$p.value[cbind(b - 1L, a)] - tests$p_bh)) < 1e-12)

# Assign compact letters by covering nonsignificant pairs with valid cliques.
# A shared letter must match a nonsignificant pair, and vice versa.
significant <- matrix(FALSE, length(groups), length(groups), dimnames = list(groups, groups))
significant[cbind(a, b)] <- significant[cbind(b, a)] <- tests$significant
order_by_mean <- names(sort(means, decreasing = TRUE))
subsets <- do.call(c, lapply(seq_along(order_by_mean), function(k) {
  combn(order_by_mean, k, simplify = FALSE)
}))
cliques <- Filter(function(g) !any(significant[g, g]), subsets)
nonsig <- which(upper.tri(significant) & !significant, arr.ind = TRUE)
pair_keys <- paste(groups[nonsig[, 1L]], groups[nonsig[, 2L]], sep = "|")
required <- c(groups, pair_keys)
coverage <- lapply(cliques, function(z) {
  selected <- groups %in% z
  c(z, pair_keys[selected[nonsig[, 1L]] & selected[nonsig[, 2L]]])
})
chosen <- NULL
for (k in seq_along(cliques)) {
  choices <- combn(seq_along(cliques), k, simplify = FALSE)
  for (candidate in choices) {
    if (all(required %in% unlist(coverage[candidate]))) {
      chosen <- cliques[candidate]
      break
    }
  }
  if (!is.null(chosen)) break
}
stopifnot(!is.null(chosen))
first_rank <- vapply(chosen, function(z) min(match(z, order_by_mean)), integer(1))
chosen <- chosen[order(first_rank, -lengths(chosen))]
display <- setNames(rep("", length(groups)), groups)
for (i in seq_along(chosen)) display[chosen[[i]]] <- paste0(display[chosen[[i]]], letters[i])
shares_letter <- mapply(function(j, k) {
  length(intersect(strsplit(display[[j]], "")[[1L]], strsplit(display[[k]], "")[[1L]])) > 0L
}, groups[a], groups[b])
stopifnot(all(shares_letter == !tests$significant))

# These y positions reproduce the annotation placement in the supplied image.
# Letters themselves are always computed from the statistical tests above.
axis_ticks <- c(0, 5, 10, 15, 20)
axis_limits <- c(-.45, 23.0)
label_y <- c(6.66, 10.20, 6.51, 18.81)
fills <- setNames(c("#D1D5DD", "#98B3C1", "#A4BEC5", "#98B2C1"), groups)
annotations <- data.frame(group = factor(groups, levels = groups), y = label_y, letter = display[groups])

plot <- ggplot(ct, aes(group, relative_mrna)) +
  geom_boxplot(aes(fill = group), width = .62, color = "#333333", linewidth = .58,
               outlier.shape = NA, coef = 1.5) +
  geom_point(shape = 21, fill = "#757B83", color = "#F4F4F4", alpha = .72,
             size = 2.06, stroke = .52,
             position = position_jitter(width = .075, height = 0, seed = 115)) +
  geom_text(data = annotations, aes(group, y, label = letter),
            inherit.aes = FALSE, color = "#171717", family = "sans", size = 5.4) +
  scale_fill_manual(values = fills, guide = "none") +
  scale_y_continuous(breaks = axis_ticks, minor_breaks = head(axis_ticks, -1) + 2.5,
                     expand = expansion(mult = 0)) +
  coord_cartesian(ylim = axis_limits) +
  labs(x = NULL, y = "Relative mRNA levels") +
  theme_bw(base_family = "sans", base_size = 13) +
  theme(
    axis.text = element_text(color = "#161616", size = 16),
    axis.title.y = element_text(size = 16, margin = margin(r = 4)),
    axis.ticks = element_line(linewidth = .57, color = "#2A2A2A"),
    panel.border = element_rect(color = "#353535", linewidth = .56),
    panel.grid.major = element_line(color = "#E1E1E1", linewidth = .65),
    panel.grid.minor = element_line(color = "#E8E8E8", linewidth = .53),
    plot.margin = margin(30, 13, 6, 5)
  )

draw <- function(open_device) {
  open_device()
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot)
  if (target == "CAD") {
    grid::grid.text("c", x = grid::unit(.067, "npc"), y = grid::unit(.99, "npc"),
                    just = c("left", "top"), gp = grid::gpar(fontsize = 25, fontface = "bold"))
  }
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript Fig_5c_PAL.R [output_directory]")
out <- if (length(args)) args[1L] else "."
dir.create(out, showWarnings = FALSE, recursive = TRUE)
stem <- file.path(out, paste0("Fig_5c_", target))
draw(function() grDevices::cairo_pdf(paste0(stem, ".pdf"), width = 4.72, height = 3.32))
draw(function() grDevices::png(paste0(stem, ".png"), width = 4.72, height = 3.32,
                               units = "in", res = 600, type = "cairo", bg = "white"))
write.csv(ct, paste0(stem, "_expression.csv"), row.names = FALSE)
write.csv(tests, paste0(stem, "_Fisher_LSD_BH.csv"), row.names = FALSE)
print(data.frame(group = groups, median = vapply(by_group, median, numeric(1)),
                 n = n, letter = unname(display[groups])), row.names = FALSE)

