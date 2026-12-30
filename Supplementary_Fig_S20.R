options(stringsAsFactors = FALSE, digits = 15)
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

source_data_script_dir <- local({
  paths <- unlist(lapply(rev(sys.frames()), function(frame) frame$ofile),
                  use.names = FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
  paths <- paths[file.exists(paths)]
  directory <- if (length(paths)) dirname(paths[1L]) else getwd()
  normalizePath(directory, winslash = "/", mustWork = TRUE)
})

data_file <- file.path(source_data_script_dir, "S19_source_data.csv")
raw_wide <- read.csv(data_file, colClasses = c("character", rep("numeric", 4L)))
group_levels <- c("CK", "SynCom C", "SynCom C+D", "SynCom C+D (-3 Genera)")
raw_wide$Group <- sub("-[1-6]$", "", raw_wide$Sample)
raw_wide$Replicate <- as.integer(sub("^.*-([1-6])$", "\\1", raw_wide$Sample))
expected_ids <- unlist(lapply(group_levels, function(group) paste0(group, "-", 1:6)),
                       use.names = FALSE)
stopifnot(length(raw_wide$Sample) == length(expected_ids),
          identical(sort(raw_wide$Sample), sort(expected_ids)))
display_labels <- setNames(group_levels, group_levels)
display_labels[4] <- "SynCom C+D\n(-3 Genera)"
trait_levels <- c("Root_length", "Plant_height", "Root_fresh_weight", "Shoot_fresh_weight")
trait_labels <- c(
  "Root_length" = "Root length (cm)",
  "Plant_height" = "Plant height (cm/seedlings)",
  "Root_fresh_weight" = "Root fresh weight (g/seedling)",
  "Shoot_fresh_weight" = "Shoot fresh weight (g/seedling)"
)
panel_tags <- c("Root_length" = "a", "Plant_height" = "b",
                "Root_fresh_weight" = "c", "Shoot_fresh_weight" = "d")
palette <- c("CK" = "#4E79A7", "SynCom C" = "#F3C34D", "SynCom C+D" = "#59A14F",
             "SynCom C+D (-3 Genera)" = "#B07AA1")

dat <- raw_wide %>%
  mutate(Group = factor(Group, levels = group_levels)) %>%
  pivot_longer(cols = all_of(trait_levels), names_to = "Trait", values_to = "Value") %>%
  mutate(Trait = factor(Trait, levels = trait_levels))

stopifnot(
  nrow(raw_wide) == 24L,
  nrow(dat) == 96L,
  !anyNA(dat),
  all(table(dat$Trait, dat$Group) == 6L),
  identical(sort(unique(raw_wide$Replicate)), 1:6)
)

summary_df <- dat %>%
  group_by(Trait, Group) %>%
  summarise(n = n(), mean = mean(Value), sd = sd(Value),
            sem = sd / sqrt(n), .groups = "drop")

# Exhaustive compact-letter display. No greedy assignment is used.
# A valid solution must make every non-significant pair share a letter and
# every significant pair share no letters. Among all valid solutions, the
# minimum number of letters is selected and then verified pair by pair.
exact_cld <- function(groups, significant_matrix, means) {
  n <- length(groups)
  subsets <- unlist(lapply(seq_len(n), function(k) combn(groups, k, simplify = FALSE)),
                    recursive = FALSE)
  is_clique <- function(s) {
    if (length(s) < 2) return(TRUE)
    all(!significant_matrix[s, s][upper.tri(significant_matrix[s, s])])
  }
  candidates <- subsets[vapply(subsets, is_clique, logical(1))]

  nonsig_pairs <- combn(groups, 2, simplify = FALSE)
  nonsig_pairs <- nonsig_pairs[vapply(nonsig_pairs, function(p) !significant_matrix[p[1], p[2]], logical(1))]

  valid_collection <- function(selected) {
    if (!all(groups %in% unlist(selected))) return(FALSE)
    if (length(nonsig_pairs) > 0) {
      covered <- vapply(nonsig_pairs, function(p) {
        any(vapply(selected, function(s) all(p %in% s), logical(1)))
      }, logical(1))
      if (!all(covered)) return(FALSE)
    }
    TRUE
  }

  solutions <- list()
  for (k in seq_along(candidates)) {
    idx_sets <- combn(seq_along(candidates), k, simplify = FALSE)
    for (idx in idx_sets) {
      selected <- candidates[idx]
      if (valid_collection(selected)) solutions[[length(solutions) + 1L]] <- selected
    }
    if (length(solutions) > 0) break
  }
  if (length(solutions) == 0) stop("No valid exact compact-letter solution")

  assignment_count <- vapply(solutions, function(sol) sum(lengths(sol)), integer(1))
  selected <- solutions[[which.min(assignment_count)]]
  subset_score <- vapply(selected, function(s) max(means[s]), numeric(1))
  selected <- selected[order(subset_score, decreasing = TRUE)]
  letter_pool <- c(letters, paste0("a", letters))
  if (length(selected) > length(letter_pool)) stop("Too many compact letters")

  labels <- setNames(rep("", n), groups)
  for (i in seq_along(selected)) {
    labels[selected[[i]]] <- paste0(labels[selected[[i]]], letter_pool[i])
  }
  labels
}

anova_rows <- list()
pairwise_rows <- list()
for (tr in trait_levels) {
  current <- filter(dat, Trait == tr)
  fit <- aov(Value ~ Group, data = current)
  tab <- summary(fit)[[1]]
  omnibus_p <- tab[["Pr(>F)"]][1]
  mse <- deviance(fit) / df.residual(fit)
  df_error <- df.residual(fit)

  anova_rows[[tr]] <- data.frame(
    Trait = tr,
    df_group = tab$Df[1],
    df_error = df_error,
    F_value = tab[["F value"]][1],
    p_value = omnibus_p,
    residual_MSE = mse
  )

  pairs <- combn(group_levels, 2, simplify = FALSE)
  pairwise_rows[[tr]] <- bind_rows(lapply(pairs, function(p) {
    x <- current$Value[current$Group == p[1]]
    y <- current$Value[current$Group == p[2]]
    se_diff <- sqrt(mse * (1 / length(x) + 1 / length(y)))
    mean_diff <- mean(x) - mean(y)
    t_value <- mean_diff / se_diff
    p_raw <- 2 * pt(abs(t_value), df = df_error, lower.tail = FALSE)
    data.frame(
      Trait = tr, Group1 = p[1], Group2 = p[2],
      n1 = length(x), n2 = length(y),
      mean1 = mean(x), mean2 = mean(y), mean_difference = mean_diff,
      pooled_MSE = mse, df = df_error, t_value = t_value,
      p_raw = p_raw, ANOVA_p = omnibus_p
    )
  }))
}

anova_df <- bind_rows(anova_rows)
pairwise_df <- bind_rows(pairwise_rows) %>%
  group_by(Trait) %>%
  mutate(
    p_adj_BH = p.adjust(p_raw, method = "BH"),
    protected_significant = ANOVA_p < 0.05 & p_adj_BH < 0.05
  ) %>%
  ungroup()

letter_rows <- list()
audit_rows <- list()
for (tr in trait_levels) {
  pw <- filter(pairwise_df, Trait == tr)
  sig_mat <- matrix(FALSE, nrow = length(group_levels), ncol = length(group_levels),
                    dimnames = list(group_levels, group_levels))
  for (i in seq_len(nrow(pw))) {
    sig_mat[pw$Group1[i], pw$Group2[i]] <- pw$protected_significant[i]
    sig_mat[pw$Group2[i], pw$Group1[i]] <- pw$protected_significant[i]
  }
  means <- summary_df$mean[summary_df$Trait == tr]
  names(means) <- as.character(summary_df$Group[summary_df$Trait == tr])
  cld <- exact_cld(group_levels, sig_mat, means)
  letter_rows[[tr]] <- data.frame(Trait = tr, Group = names(cld), Letter = unname(cld))

  audit_rows[[tr]] <- bind_rows(lapply(seq_len(nrow(pw)), function(i) {
    l1 <- strsplit(cld[pw$Group1[i]], "")[[1]]
    l2 <- strsplit(cld[pw$Group2[i]], "")[[1]]
    shares_letter <- length(intersect(l1, l2)) > 0
    expected_share <- !pw$protected_significant[i]
    data.frame(
      Trait = tr, Group1 = pw$Group1[i], Group2 = pw$Group2[i],
      p_adj_BH = pw$p_adj_BH[i], protected_significant = pw$protected_significant[i],
      Letter1 = cld[pw$Group1[i]], Letter2 = cld[pw$Group2[i]],
      shares_letter = shares_letter, expected_share = expected_share,
      audit_pass = identical(shares_letter, expected_share)
    )
  }))
}

letter_df <- bind_rows(letter_rows)
audit_df <- bind_rows(audit_rows)
if (!all(audit_df$audit_pass)) stop("Compact-letter audit failed; plotting stopped")

raw_position_df <- dat %>%
  group_by(Trait, Group) %>%
  summarise(raw_max = max(Value), .groups = "drop") %>%
  left_join(
    dat %>% group_by(Trait) %>%
      summarise(panel_max = max(Value), .groups = "drop"),
    by = "Trait"
  )

plot_df <- summary_df %>%
  mutate(Group = as.character(Group)) %>%
  left_join(letter_df, by = c("Trait", "Group")) %>%
  left_join(raw_position_df %>% mutate(Group = as.character(Group)),
            by = c("Trait", "Group")) %>%
  mutate(
    Group = factor(Group, levels = group_levels),
    letter_y = pmax(raw_max, mean + sem) + panel_max * 0.105
  )

out_dir <- file.path(source_data_script_dir, "results_font2x")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(dat, file.path(out_dir, "raw_data_used_by_R.csv"), row.names = FALSE)
write.csv(summary_df, file.path(out_dir, "mean_SEM_n6.csv"), row.names = FALSE)
write.csv(anova_df, file.path(out_dir, "one_way_ANOVA.csv"), row.names = FALSE)
write.csv(pairwise_df, file.path(out_dir, "Fisher_LSD_pairwise_BH_FDR.csv"), row.names = FALSE)
write.csv(letter_df, file.path(out_dir, "exact_compact_letters.csv"), row.names = FALSE)
write.csv(audit_df, file.path(out_dir, "pairwise_letter_audit.csv"), row.names = FALSE)

build_plot <- function(trait_name) {
  pdat <- filter(plot_df, Trait == trait_name)
  rdat <- filter(dat, Trait == trait_name)
  ggplot(pdat, aes(Group, mean, fill = Group)) +
    geom_col(width = 0.68, color = "#303030", linewidth = 0.7) +
    geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem),
                  width = 0.16, linewidth = 0.8, color = "black") +
    geom_point(data = rdat, aes(Group, Value, fill = Group),
               inherit.aes = FALSE, shape = 21, size = 2.7,
               stroke = 0.65, color = "#303030",
               position = position_jitter(width = 0.08, height = 0, seed = 20261110)) +
    geom_text(aes(y = letter_y, label = Letter), fontface = "bold", size = 10.2) +
    scale_fill_manual(values = palette, guide = "none") +
    scale_x_discrete(labels = display_labels) +
    scale_y_continuous(labels = function(x) formatC(x, format = "f", digits = 2),
                       expand = expansion(mult = c(0, 0.16))) +
    labs(x = NULL,
         y = sub(" (", "\n(", unname(trait_labels[trait_name]), fixed = TRUE),
         tag = unname(panel_tags[trait_name])) +
    theme_classic(base_family = "sans", base_size = 26) +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.8),
      axis.ticks = element_line(color = "black", linewidth = 0.65),
      axis.text = element_text(color = "black", size = 24),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      axis.title.y = element_text(color = "black", size = 30, margin = margin(r = 10)),
      plot.tag = element_text(size = 42, face = "bold"),
      plot.tag.position = "topleft",
      plot.margin = margin(20, 26, 34, 48),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

plots <- lapply(trait_levels, build_plot)

draw_combined <- function() {
  grid::grid.newpage()
  lay <- grid::grid.layout(2, 2, widths = grid::unit(c(1, 1), "null"),
                           heights = grid::unit(c(1, 1), "null"))
  grid::pushViewport(grid::viewport(layout = lay))
  for (i in seq_along(plots)) {
    row <- ifelse(i <= 2, 1, 2)
    col <- ifelse(i %% 2 == 1, 1, 2)
    print(plots[[i]], vp = grid::viewport(layout.pos.row = row, layout.pos.col = col))
  }
}

pdf_file <- file.path(out_dir, "Supplementary_Fig_S19a-d_font2x.pdf")
png_file <- file.path(out_dir, "Supplementary_Fig_S19a-d_font2x_600dpi.png")

grDevices::cairo_pdf(pdf_file, width = 13.2, height = 12, family = "sans")
draw_combined()
grDevices::dev.off()

grDevices::png(png_file, width = 13.2, height = 12, units = "in", res = 600,
               type = "cairo-png", bg = "white")
draw_combined()
grDevices::dev.off()

validation <- data.frame(
  item = c("raw_rows", "traits", "groups", "replicates_per_group",
           "pairwise_tests", "letter_audit_failures"),
  value = c(nrow(raw_wide), length(trait_levels), length(group_levels), 6,
            nrow(pairwise_df), sum(!audit_df$audit_pass))
)
write.csv(validation, file.path(out_dir, "validation.csv"), row.names = FALSE)

cat("\nValidation:\n"); print(validation, row.names = FALSE)
cat("\nANOVA:\n"); print(anova_df, row.names = FALSE)
cat("\nFisher LSD with within-trait BH-FDR correction:\n"); print(pairwise_df, row.names = FALSE)
cat("\nExact compact letters:\n"); print(letter_df, row.names = FALSE)
cat("\nPairwise letter audit (all must pass):\n"); print(audit_df, row.names = FALSE)
cat("\nPDF:", normalizePath(pdf_file, winslash = "/"), "\n")
cat("PNG:", normalizePath(png_file, winslash = "/"), "\n")
