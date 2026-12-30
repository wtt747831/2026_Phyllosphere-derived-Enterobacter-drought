options(stringsAsFactors = FALSE)

args <- commandArgs()
fp <- sub("^--file=", "", args[grep("^--file=", args)])
out_dir <- normalizePath(dirname(fp), winslash = "/")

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

cells <- source_data_read("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.24", "K3:L11")
strains <- sub("-[0-9]+$", "", cells[[1]])
dat <- data.frame(
  Strain = factor(strains, levels = c("E. ludwigii D8", "E. ludwigii JUQ409", "E. bugandensis")),
  IAA_mg_L = source_data_num(cells, 2L)
)

stopifnot(nrow(dat) == 9L, all(table(dat$Strain) == 3L))
write.csv(dat, file.path(out_dir, "IAA_raw_data.csv"), row.names = FALSE)

fit <- aov(IAA_mg_L ~ Strain, data = dat)
at <- as.data.frame(summary(fit)[[1]])
at$Term <- trimws(rownames(at))
rownames(at) <- NULL
write.csv(at, file.path(out_dir, "IAA_one_way_ANOVA.csv"), row.names = FALSE)

# Fisher's LSD using pooled ANOVA residual variance, followed by BH correction.
groups <- levels(dat$Strain)
means <- tapply(dat$IAA_mg_L, dat$Strain, mean)
ns <- table(dat$Strain)
mse <- at$`Mean Sq`[at$Term == "Residuals"]
df_res <- at$Df[at$Term == "Residuals"]
pairs <- combn(groups, 2, simplify = FALSE)
lsd <- do.call(rbind, lapply(pairs, function(pr) {
  d <- unname(means[pr[2]] - means[pr[1]])
  se <- sqrt(mse * (1 / ns[pr[1]] + 1 / ns[pr[2]]))
  tv <- d / se
  pv <- 2 * pt(abs(tv), df = df_res, lower.tail = FALSE)
  tc <- qt(0.975, df = df_res)
  data.frame(Group_1 = pr[1], Group_2 = pr[2], Difference = d,
             Pooled_residual_MSE = mse, Residual_df = df_res,
             SE_difference = se, t_value = tv,
             P_raw_two_sided = pv,
             Lower_95_CI = d - tc * se, Upper_95_CI = d + tc * se)
}))
lsd$P_BH_FDR_adjusted <- p.adjust(lsd$P_raw_two_sided, method = "BH")
lsd$Significant <- lsd$P_BH_FDR_adjusted < 0.05
write.csv(lsd, file.path(out_dir, "IAA_Fisher_LSD_BH_FDR.csv"), row.names = FALSE)

# Exact non-greedy letter assignment by exhaustive set-cover search.
sig <- setNames(lsd$Significant, paste(lsd$Group_1, lsd$Group_2, sep = "|"))
is_sig <- function(a, b) {
  key <- paste(a, b, sep = "|")
  key2 <- paste(b, a, sep = "|")
  if (key %in% names(sig)) sig[[key]] else sig[[key2]]
}
subsets <- lapply(seq_len(2^length(groups) - 1L), function(mask) {
  groups[as.logical(intToBits(mask)[seq_along(groups)])]
})
subsets <- subsets[vapply(subsets, function(s) {
  if (length(s) < 2L) return(TRUE)
  all(!vapply(combn(s, 2, simplify = FALSE), function(pr) is_sig(pr[1], pr[2]), logical(1)))
}, logical(1))]
cover <- function(sel) all(vapply(groups, function(g) any(vapply(sel, function(i) g %in% subsets[[i]], logical(1))), logical(1)))
best <- NULL
for (k in seq_len(length(subsets))) {
  candidates <- combn(seq_along(subsets), k, simplify = FALSE)
  valid <- candidates[vapply(candidates, cover, logical(1))]
  if (length(valid)) { best <- valid[[1]]; break }
}
if (is.null(best)) stop("Unable to assign significance letters.")
best <- best[order(vapply(best, function(i) max(means[subsets[[i]]]), numeric(1), USE.NAMES = FALSE), decreasing = TRUE)]
letter_labels <- setNames(rep("", length(groups)), groups)
for (j in seq_along(best)) for (g in subsets[[best[j]]]) letter_labels[g] <- paste0(letter_labels[g], base::letters[j])
letters_df <- data.frame(Strain = groups, Letter = unname(letter_labels))
write.csv(letters_df, file.path(out_dir, "IAA_significance_letters.csv"), row.names = FALSE)

summary_df <- do.call(rbind, lapply(groups, function(g) {
  x <- dat$IAA_mg_L[dat$Strain == g]
  data.frame(Strain = g, n = length(x), Mean = mean(x), SD = sd(x), SEM = sd(x) / sqrt(length(x)))
}))
summary_df <- merge(summary_df, letters_df, by = "Strain", sort = FALSE)
summary_df$Strain <- factor(summary_df$Strain, levels = groups)
summary_df <- summary_df[order(summary_df$Strain), ]
write.csv(summary_df, file.path(out_dir, "IAA_summary_mean_SEM_letters.csv"), row.names = FALSE)

library(ggplot2)
summary_df$label_y <- vapply(seq_len(nrow(summary_df)), function(i) {
  max(dat$IAA_mg_L[dat$Strain == summary_df$Strain[i]]) + 0.7
}, numeric(1))
cols <- c("E. ludwigii D8" = "#66C2A5", "E. ludwigii JUQ409" = "#FC8D62", "E. bugandensis" = "#8DA0CB")
p <- ggplot(dat, aes(Strain, IAA_mg_L, fill = Strain)) +
  geom_boxplot(width = 0.62, outlier.shape = NA, color = "#333333", linewidth = 0.8) +
  geom_jitter(width = 0.06, height = 0, size = 3.5, shape = 21, fill = "white", color = "#333333", stroke = 0.8) +
  geom_text(data = summary_df, aes(Strain, label_y, label = Letter), inherit.aes = FALSE, size = 7, fontface = "bold") +
  scale_fill_manual(values = cols, guide = "none") +
  scale_y_continuous(limits = c(5, 23), breaks = seq(6, 22, 2), expand = c(0, 0)) +
  labs(x = NULL, y = "IAA concentration (mg/L)") +
  theme_classic(base_size = 22) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1, color = "black", size = 20),
        axis.text.y = element_text(color = "black", size = 20), axis.title.y = element_text(size = 24),
        axis.line = element_line(color = "black", linewidth = 0.8), axis.ticks = element_line(color = "black", linewidth = 0.8),
        plot.margin = margin(12, 18, 12, 18))
ggsave(file.path(out_dir, "IAA_E_ludwigii_editable.pdf"), p, device = cairo_pdf, width = 10, height = 7.5, units = "in")
ggsave(file.path(out_dir, "IAA_E_ludwigii_600dpi.png"), p, width = 10, height = 7.5, units = "in", dpi = 600, bg = "white")
cat("Completed R analysis.\n")
print(lsd)
print(summary_df)
