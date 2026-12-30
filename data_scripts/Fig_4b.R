# Usage: Rscript Fig_4b_shoot_fresh_weight.R [output_directory]
# Set SOURCE_DATA_DIR to use a different location for Source_Data_Fig.xlsx.
library(ggplot2)

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1L])))
book_name <- "Source_Data_Fig.xlsx"
project_directory <- "E:/\u526f\u6559\u6388\u540e\u9636\u6bb5/16S/\u6297\u65f1/YN836\u548cS7221\u56db\u4e2a\u90e8\u4f4d\u5fae\u751f\u7269\u529f\u80fd/\u6295\u7a3f/nature plant/Nature Communications"
data_directory <- Sys.getenv("SOURCE_DATA_DIR")
directories <- if (nzchar(data_directory)) {
  data_directory
} else {
  c(dirname(script_dir), script_dir, project_directory)
}
candidates <- file.path(directories, book_name)
found <- candidates[file.exists(candidates)]
if (!length(found)) stop("Cannot find ", book_name, ". Set SOURCE_DATA_DIR to its directory.")

read_fig4b <- function(workbook) {
  local_copy <- tempfile(fileext = ".xlsx")
  on.exit(unlink(local_copy), add = TRUE)
  if (!file.copy(workbook, local_copy)) stop("Cannot read workbook: ", workbook)
  readxl::read_excel(local_copy, sheet = "Fig.4b", range = "A2:B31",
                     col_names = c("sample", "shoot_fresh_weight"),
                     col_types = c("text", "numeric"))
}

cells <- read_fig4b(found[[1L]])
groups <- c("CK", "SS", "RS", "SSP", "RSP")
expected_ids <- as.vector(outer(seq_len(6L), groups, function(i, g) paste(g, i, sep = "-")))
stopifnot(nrow(cells) == length(expected_ids), !anyNA(cells),
          !anyDuplicated(cells$sample), setequal(cells$sample, expected_ids),
          all(is.finite(cells$shoot_fresh_weight)))
raw <- data.frame(group = factor(sub("-[0-9]+$", "", cells$sample), levels = groups),
                  shoot_fresh_weight = cells$shoot_fresh_weight)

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

analyze_trait <- function(trait) {
  x <- data.frame(group = raw$group, value = raw[[trait]])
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
  tests <- data.frame(trait = trait, group_1 = groups[a], group_2 = groups[b],
                      mean_difference = difference, contrast_se = se, t = t_score,
                      residual_df = df, anova_F = unname(at[1, "F value"]),
                      anova_p = unname(at[1, "Pr(>F)"]), p_raw = p, p_fdr = p.adjust(p, "BH"))
  tests$significant_fdr <- tests$p_fdr < 0.05
  cld <- compact_letters(groups, tests)
  sm <- data.frame(trait = trait, group = factor(groups, levels = groups),
                   n = n, mean = avg, sem = sem, letter = unname(cld[groups]),
                   label_y = pmax(highest, avg + sem) + .055 * max(highest))

  reference <- pairwise.t.test(x$value, x$group, pool.sd = TRUE, p.adjust.method = "BH")$p.value
  p_check <- reference[cbind(b - 1L, a)]
  shared <- mapply(function(u, v) {
    length(intersect(strsplit(cld[[u]], "")[[1L]], strsplit(cld[[v]], "")[[1L]])) > 0
  }, tests$group_1, tests$group_2)
  stopifnot(sum(n) == nrow(raw), max(abs(tests$p_fdr - p_check)) < 1e-12,
            all(shared == !tests$significant_fdr))
  list(data = x, summary = sm, tests = tests)
}


colors <- setNames(c("#B7B7B7", "#4B6898", "#A6C0D2", "#D8AC70", "#D0AD9C"), groups)
make_plot <- function(result, axis_label) {
  ymax <- max(result$summary$label_y) + 0.07 * max(result$data$value)
  ggplot() +
    geom_col(data = result$summary, aes(group, mean, fill = group),
             width = .68, linewidth = .56, color = "#333333") +
    geom_errorbar(data = result$summary, aes(group, ymin = mean - sem, ymax = mean + sem),
                  width = .16, linewidth = .58) +
    geom_point(data = result$data, aes(group, value, fill = group),
               shape = 21, color = "#333333", size = 2.35, stroke = .52,
               position = position_jitter(width = .11, height = 0, seed = 20261019)) +
    geom_text(data = result$summary, aes(group, label_y, label = letter),
              family = "sans", size = 4.8) +
    scale_fill_manual(values = colors, guide = "none") +
    scale_y_continuous(limits = c(0, ymax), expand = expansion(mult = 0)) +
    labs(x = NULL, y = axis_label) +
    theme_classic(base_size = 12, base_family = "sans") +
    theme(axis.line = element_line(linewidth = .52, color = "#111111"),
          axis.ticks = element_line(linewidth = .45, color = "#111111"),
          axis.text = element_text(color = "#111111", size = 12),
          axis.text.x = element_text(size = 13),
          plot.margin = margin(5, 8, 4, 5))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript Fig_4b_shoot_fresh_weight.R [output_directory]")
out <- if (length(args)) args[1L] else script_dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)

result <- analyze_trait("shoot_fresh_weight")
figure <- make_plot(result, "Shoot fresh weight (g/seedling)")
ggsave(file.path(out, "Fig_4b_shoot_fresh_weight.pdf"), figure,
       device = grDevices::cairo_pdf, width = 5, height = 4, units = "in", bg = "white")
print(result$summary[c("group", "n", "mean", "sem", "letter")], row.names = FALSE)
