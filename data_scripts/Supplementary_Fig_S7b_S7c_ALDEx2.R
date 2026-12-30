
############################################################
## NC Article - Supplementary Figure S7
## Differential ASV analysis using ALDEx2 (Scheme C)
## Volcano plots + Upregulated/Downregulated Venn diagrams
############################################################

## 1. Install and load packages
packages <- c(
  "ALDEx2",
  "ggplot2",
  "dplyr",
  "tidyr",
  "ggrepel",
  "ggVennDiagram",
  "readr",
  "stringr",
  "purrr"
)

for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (p == "ALDEx2") {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager")
      }
      BiocManager::install("ALDEx2")
    } else {
      install.packages(p)
    }
  }
}

library(ALDEx2)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggrepel)
library(ggVennDiagram)
library(readr)
library(stringr)
library(purrr)

set.seed(123)

## 2. Select input files (latest uploaded format)
## Select ASVs_table(6).txt, Sample(6).txt and ASVs_taxonomy(6).txt

cat("Please select the ASV abundance table\n")
asv_file <- file.choose()

cat("Please select the sample metadata file\n")
sample_file <- file.choose()

cat("Please select the ASV taxonomy file\n")
taxonomy_file <- file.choose()

# Save outputs beside the selected ASV table
input_dir <- dirname(normalizePath(asv_file, winslash = "/", mustWork = TRUE))
output_root <- file.path(input_dir, "FigureS7_ALDEx2")

## 3. Read input files
asv <- read.delim(
  asv_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

sample <- read.delim(
  sample_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

taxonomy <- read.delim(
  taxonomy_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

## 4. Standardize metadata column names
## Latest Sample file uses SampleID and Group (not Sample and Group2)
if (all(c("SampleID", "Group") %in% names(sample))) {
  sample <- dplyr::rename(sample, Sample = SampleID, Group2 = Group)
} else if (!all(c("Sample", "Group2") %in% names(sample))) {
  stop(
    "Sample metadata must contain either SampleID + Group, ",
    "or Sample + Group2. Found columns: ",
    paste(names(sample), collapse = ", ")
  )
}

sample$Sample <- as.character(sample$Sample)
sample$Group2 <- as.character(sample$Group2)

if (anyDuplicated(sample$Sample)) {
  stop("Duplicated Sample IDs found in metadata!")
}

## 5. Process ASV abundance table
if (!"ASVID" %in% names(asv)) {
  stop("ASV abundance table must contain an ASVID column.")
}

asv$ASVID <- as.character(asv$ASVID)
if (anyDuplicated(asv$ASVID)) {
  stop("Duplicated ASVIDs found in abundance table!")
}

rownames(asv) <- asv$ASVID
asv$ASVID <- NULL

asv[] <- lapply(asv, function(x) as.numeric(as.character(x)))
asv_matrix <- as.matrix(asv)

if (anyNA(asv_matrix)) {
  stop("Non-numeric or missing values detected in ASV abundance table.")
}
if (any(asv_matrix < 0)) {
  stop("Negative values detected in ASV abundance table.")
}

# ALDEx2 requires non-negative integer count data
if (any(abs(asv_matrix - round(asv_matrix)) > 1e-8)) {
  stop("ASV table contains non-integer values; please provide raw integer counts.")
}
storage.mode(asv_matrix) <- "integer"

# Remove ASVs with zero total abundance
asv_matrix <- asv_matrix[rowSums(asv_matrix) > 0, , drop = FALSE]

## 6. Match samples between ASV table and metadata
if (anyDuplicated(colnames(asv_matrix))) {
  stop("Duplicated sample names found in ASV abundance table!")
}

missing_meta <- setdiff(colnames(asv_matrix), sample$Sample)
extra_meta <- setdiff(sample$Sample, colnames(asv_matrix))

if (length(missing_meta) > 0) {
  stop("These ASV-table samples are missing from metadata: ",
       paste(missing_meta, collapse = ", "))
}

# Keep metadata rows corresponding to ASV table columns, in exactly the same order
sample <- sample[match(colnames(asv_matrix), sample$Sample), , drop = FALSE]
stopifnot(identical(colnames(asv_matrix), sample$Sample))

cat("\nSample matching successful. Samples per group:\n")
print(table(sample$Group2))

## 6. Process taxonomy annotation

taxonomy <- taxonomy %>%
  distinct(ASVID, .keep_all = TRUE)

taxonomy$ASVID <- as.character(taxonomy$ASVID)

## 7. Define five comparisons
## Group1 vs Group2
## Positive log2FC = enrichment in Group1

comparisons <- list(
  
  "S7221_Leaf_Endosphere_vs_LEMS-RS" =
    c("S7221_Leaf_Endosphere", "LEMS-RS"),
  
  "S7221_Phyllosphere_vs_PMS-RS" =
    c("S7221_Phyllosphere", "PMS-RS"),
  
  "S7221_Root_Endosphere_vs_REMS-RS" =
    c("S7221_Root_Endosphere", "REMS-RS"),
  
  "S7221_Rhizosphere_vs_RMS-RS" =
    c("S7221_Rhizosphere", "RMS-RS"),
  
  "YN836_Rhizosphere_vs_BMS-RS" =
    c("YN836_Rhizosphere", "BMS-RS")
 )

# Verify that every requested group exists in the metadata
required_groups <- unique(unlist(comparisons))
missing_groups <- setdiff(required_groups, unique(sample$Group2))
if (length(missing_groups) > 0) {
  stop("These comparison groups are absent from metadata: ",
       paste(missing_groups, collapse = ", "))
}

## 8. Set differential analysis parameters

q_cutoff <- 0.05

effect_cutoff <- 1

# 256 Monte Carlo instances; use 1000 for more stable effect estimates
mc_samples <- 256

## Pseudocount for descriptive relative abundance log2FC
pseudocount <- 1e-6

## Output directories
out_volcano <- file.path(output_root, "Volcano")
out_results <- file.path(output_root, "Results")
out_venn <- file.path(output_root, "Venn")

for (d in c(output_root, out_volcano, out_results, out_venn)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  if (!dir.exists(d)) stop("Cannot create output directory: ", d)
}

## 9. Function for ALDEx2 differential analysis

run_aldex2 <- function(comparison_name, groups) {
  
  cat("\n--------------------------------------\n")
  cat("Running:", comparison_name, "\n")
  cat("--------------------------------------\n")
  
  group1 <- groups[1]
  group2 <- groups[2]
  
  # Select samples according to Group2
  selected_meta <- sample %>%
    filter(Group2 %in% c(group1, group2))
  
  # Verify sample number
  n1 <- sum(selected_meta$Group2 == group1)
  n2 <- sum(selected_meta$Group2 == group2)
  
  if (n1 < 2 || n2 < 2) {
    stop(
      paste(
        "Insufficient replicates:",
        group1, n1,
        group2, n2
      )
    )
  }
  
  # Extract abundance matrix
  selected_samples <- selected_meta$Sample
  
  count_matrix <- asv_matrix[
    ,
    selected_samples,
    drop = FALSE
  ]
  
  # Remove ASVs absent in both groups
  count_matrix <- count_matrix[
    rowSums(count_matrix) > 0,
    ,
    drop = FALSE
  ]
  
  # Ensure integer counts
  storage.mode(count_matrix) <- "integer"
  
  # Set condition order
  # Group1 is the numerator for log2FC
  conds <- factor(
    selected_meta$Group2,
    levels = c(group1, group2)
  )
  
  # ALDEx2 Monte Carlo CLR transformation
  clr <- aldex.clr(
    count_matrix,
    conds,
    mc.samples = mc_samples,
    denom = "all",
    verbose = FALSE
  )
  
  # Welch's and Wilcoxon tests
  test_result <- aldex.ttest(
    clr,
    paired.test = FALSE,
    verbose = FALSE
  )
  
  # Effect size
  effect_result <- aldex.effect(
    clr,
    verbose = FALSE
  )
  
  test_result <- as.data.frame(test_result)
  effect_result <- as.data.frame(effect_result)
  
  # Combine results
  result <- data.frame(
    ASVID = rownames(test_result),
    test_result,
    check.names = FALSE
  )
  
  effect_result$ASVID <- rownames(effect_result)
  
  result <- left_join(
    result,
    effect_result,
    by = "ASVID",
    suffix = c("", "_effect")
  )
  
  # Calculate mean relative abundance in each group
  relative_abundance <- sweep(
    count_matrix,
    2,
    colSums(count_matrix),
    "/"
  )
  
  group1_samples <- selected_meta$Sample[
    selected_meta$Group2 == group1
  ]
  
  group2_samples <- selected_meta$Sample[
    selected_meta$Group2 == group2
  ]
  
  mean_group1 <- rowMeans(
    relative_abundance[
      ,
      group1_samples,
      drop = FALSE
    ]
  )
  
  mean_group2 <- rowMeans(
    relative_abundance[
      ,
      group2_samples,
      drop = FALSE
    ]
  )
  
  # Calculate log2FC: Group1 / Group2
  log2FC <- log2(
    (mean_group1 + pseudocount) /
      (mean_group2 + pseudocount)
  )
  
  result$Mean_Group1 <- mean_group1[result$ASVID]
  result$Mean_Group2 <- mean_group2[result$ASVID]
  
  result$log2FC <- log2FC[result$ASVID]
  
  # Check ALDEx2 output columns
  if (!"we.eBH" %in% colnames(result)) {
    stop("we.eBH column not found in ALDEx2 test results!")
  }

  if (!all(c("effect", "diff.btw") %in% colnames(result))) {
    stop("effect and/or diff.btw columns not found in ALDEx2 effect results!")
  }

  # BH-adjusted Welch P value
  result$FDR <- result$we.eBH

  # ALDEx2 standardized effect size
  # Positive effect = enrichment in Group1; negative effect = enrichment in Group2
  result$Effect <- result$effect

  # Scheme C: FDR < 0.05 AND |effect| >= 1
  result$Regulation <- "Not meeting criteria"

  result$Regulation[
    !is.na(result$FDR) &
      !is.na(result$Effect) &
      result$FDR < q_cutoff &
      result$Effect >= effect_cutoff
  ] <- "Up"

  result$Regulation[
    !is.na(result$FDR) &
      !is.na(result$Effect) &
      result$FDR < q_cutoff &
      result$Effect <= -effect_cutoff
  ] <- "Down"

  # Add taxonomy
  result <- left_join(
    result,
    taxonomy,
    by = "ASVID"
  )
  
  # Count differential ASVs
  up_n <- sum(result$Regulation == "Up", na.rm = TRUE)
  
  down_n <- sum(result$Regulation == "Down", na.rm = TRUE)
  
  other_n <- sum(
    result$Regulation == "Not meeting criteria",
    na.rm = TRUE
  )

  cat("Group1:", group1, "\n")
  cat("Group2:", group2, "\n")
  cat("Upregulated ASVs:", up_n, "\n")
  cat("Downregulated ASVs:", down_n, "\n")
  cat("Not meeting criteria:", other_n, "\n")
  
  # Save complete results
  write.csv(
    result,
    file.path(
      out_results,
      paste0(comparison_name, "_All_ASVs.csv")
    ),
    row.names = FALSE
  )
  
  # Save significant ASVs
  write.csv(
    result %>% filter(Regulation != "Not meeting criteria"),
    file.path(
      out_results,
      paste0(comparison_name, "_Differential_ASVs.csv")
    ),
    row.names = FALSE
  )
  
  # Save upregulated ASVs
  write.csv(
    result %>% filter(Regulation == "Up"),
    file.path(
      out_results,
      paste0(comparison_name, "_Up_ASVs.csv")
    ),
    row.names = FALSE
  )
  
  # Save downregulated ASVs
  write.csv(
    result %>% filter(Regulation == "Down"),
    file.path(
      out_results,
      paste0(comparison_name, "_Down_ASVs.csv")
    ),
    row.names = FALSE
  )
  
  # Volcano plot
  plot_data <- result %>%
    mutate(
      negLog10FDR = -log10(
        pmax(FDR, 1e-300)
      )
    )
  
  plot_data$Regulation <- factor(
    plot_data$Regulation,
    levels = c("Up", "Down", "Not meeting criteria")
  )
  
  volcano <- ggplot(
    plot_data,
    aes(
      x = Effect,
      y = negLog10FDR,
      color = Regulation
    )
  ) +
    
    geom_point(
      size = 1.8,
      alpha = 0.75
    ) +
    
    scale_color_manual(
      values = c(
        "Up" = "#D73027",
        "Down" = "#4575B4",
        "Not meeting criteria" = "grey75"
      )
    ) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dotted",
      color = "black",
      linewidth = 0.4
    ) +

    geom_vline(
      xintercept = c(-effect_cutoff, effect_cutoff),
      linetype = "dashed",
      color = "black",
      linewidth = 0.4
    ) +
    
    geom_hline(
      yintercept = -log10(q_cutoff),
      linetype = "dashed",
      color = "black",
      linewidth = 0.4
    ) +
    
    labs(
      title = comparison_name,
      subtitle = paste0(
        "ALDEx2 | Welch's test | FDR < ",
        q_cutoff,
        " and |effect| >= ",
        effect_cutoff
      ),
      x = "ALDEx2 standardized effect size",
      y = expression(-log[10]("FDR")),
      color = "ASV regulation"
    ) +
    
    annotate(
      "text",
      x = Inf,
      y = Inf,
      label = paste0(
        "Up: ", up_n,
        "\nDown: ", down_n,
        "\nOther: ", other_n
      ),
      hjust = 1.15,
      vjust = 1.2,
      size = 4,
      color = "black"
    ) +
    
    theme_bw(base_size = 12) +
    
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 11
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 9
      ),
      legend.position = "right",
      panel.grid = element_blank(),
      axis.text = element_text(color = "black")
    )
  
  # Save volcano plot
  ggsave(
    file.path(
      out_volcano,
      paste0(comparison_name, "_Volcano.pdf")
    ),
    volcano,
    width = 7,
    height = 6
  )
  
  ggsave(
    file.path(
      out_volcano,
      paste0(comparison_name, "_Volcano.png")
    ),
    volcano,
    width = 7,
    height = 6,
    dpi = 600
  )
  
  return(result)
}

## 10. Run all five comparisons
## Preallocate a named list so every comparison has a stable slot
all_results <- setNames(
  vector("list", length(comparisons)),
  names(comparisons)
)

for (comparison_name in names(comparisons)) {
  cat("\nRunning comparison: ", comparison_name, "\n", sep = "")

  all_results[[comparison_name]] <- run_aldex2(
    comparison_name,
    comparisons[[comparison_name]]
  )

  if (is.null(all_results[[comparison_name]]) ||
      !is.data.frame(all_results[[comparison_name]])) {
    stop("ALDEx2 did not return a valid data frame for: ", comparison_name)
  }

  cat("Completed: ", comparison_name,
      " | ASVs tested: ", nrow(all_results[[comparison_name]]), "\n", sep = "")
}

if (length(all_results) != length(comparisons) ||
    any(vapply(all_results, is.null, logical(1)))) {
  stop("One or more ALDEx2 comparisons did not complete.")
}

## 11. Extract upregulated and downregulated ASVs
up_list <- lapply(all_results, function(x) {
  unique(as.character(x$ASVID[x$Regulation == "Up"]))
})

down_list <- lapply(all_results, function(x) {
  unique(as.character(x$ASVID[x$Regulation == "Down"]))
})

# Names must match the actual results list (five comparisons)
names(up_list) <- names(all_results)
names(down_list) <- names(all_results)

cat("\nUpregulated ASV numbers by comparison:\n")
print(vapply(up_list, length, integer(1)))
cat("\nDownregulated ASV numbers by comparison:\n")
print(vapply(down_list, length, integer(1)))

stopifnot(
  length(up_list) == length(comparisons),
  length(down_list) == length(comparisons),
  identical(names(up_list), names(comparisons)),
  identical(names(down_list), names(comparisons))
)

## 12. Upregulated ASV Venn diagram

venn_up <- ggVennDiagram(
  up_list,
  label_alpha = 0,
  label = "count",
  edge_size = 0.8
) +
  
  scale_fill_gradient(
    low = "white",
    high = "#D73027"
  ) +
  
  labs(
    title = "Upregulated ASVs",
    subtitle = paste0(
      "ALDEx2: BH-adjusted FDR < ", q_cutoff,
      " and |effect| >= ", effect_cutoff
    )
  ) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 10
    ),
    legend.position = "right"
  )

ggsave(
  file.path(out_venn, "Upregulated_ASVs_Venn.pdf"),
  venn_up,
  width = 9,
  height = 8
)

ggsave(
  file.path(out_venn, "Upregulated_ASVs_Venn.png"),
  venn_up,
  width = 9,
  height = 8,
  dpi = 600
)

## 13. Downregulated ASV Venn diagram

venn_down <- ggVennDiagram(
  down_list,
  label_alpha = 0,
  label = "count",
  edge_size = 0.8
) +
  
  scale_fill_gradient(
    low = "white",
    high = "#4575B4"
  ) +
  
  labs(
    title = "Downregulated ASVs",
    subtitle = paste0(
      "ALDEx2: BH-adjusted FDR < ", q_cutoff,
      " and |effect| >= ", effect_cutoff
    )
  ) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 10
    ),
    legend.position = "right"
  )

ggsave(
  file.path(out_venn, "Downregulated_ASVs_Venn.pdf"),
  venn_down,
  width = 9,
  height = 8
)

ggsave(
  file.path(out_venn, "Downregulated_ASVs_Venn.png"),
  venn_down,
  width = 9,
  height = 8,
  dpi = 600
)

## 14. Export Venn intersection information

write.csv(
  stack(up_list),
  file.path(out_venn, "Upregulated_ASV_membership.csv"),
  row.names = FALSE
)

write.csv(
  stack(down_list),
  file.path(out_venn, "Downregulated_ASV_membership.csv"),
  row.names = FALSE
)

## 15. Export ASVs shared by all five comparisons

shared_up <- Reduce(
  intersect,
  up_list
)

shared_down <- Reduce(
  intersect,
  down_list
)

write.csv(
  data.frame(ASVID = shared_up),
  file.path(out_venn, "Shared_Upregulated_ASVs.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(ASVID = shared_down),
  file.path(out_venn, "Shared_Downregulated_ASVs.csv"),
  row.names = FALSE
)

## 16. Summary table

summary_table <- data.frame(
  Comparison = names(all_results),
  
  Upregulated_ASVs = sapply(
    all_results,
    function(x) sum(x$Regulation == "Up", na.rm = TRUE)
  ),
  
  Downregulated_ASVs = sapply(
    all_results,
    function(x) sum(x$Regulation == "Down", na.rm = TRUE)
  ),
  
  Not_meeting_criteria_ASVs = sapply(
    all_results,
    function(x) sum(
      x$Regulation == "Not meeting criteria",
      na.rm = TRUE
    )
  )
)

write.csv(
  summary_table,
  file.path(out_results, "ASV_Differential_Summary.csv"),
  row.names = FALSE
)

print(summary_table)

cat("\n====================================\n")
cat("ALDEx2 differential analysis completed!\n")
cat("Shared upregulated ASVs:", length(shared_up), "\n")
cat("Shared downregulated ASVs:", length(shared_down), "\n")
cat("All results saved in: ", output_root, "\n", sep = "")
cat("====================================\n")

