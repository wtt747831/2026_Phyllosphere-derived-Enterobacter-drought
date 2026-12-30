############################################################
## Group-level Spearman correlation:
## Phenotype group means (8 replicates/group) vs genus relative
## abundance group means (5 microbiome replicates/group)
##
## Four independent niche-specific shared-ASV genus tables:
## 1 Rhizosphere:       83 genera
## 2 Root Endosphere:   27 genera
## 3 Phyllosphere:      65 genera
## 4 Leaf Endosphere:    9 genera
##
## Five matched groups:
## RMS-RS, REMS-RS, PMS-RS, LEMS-RS, BMS-RS
##
## For each niche:
## - Calculate phenotype means across phenotype replicates
## - Calculate genus mean relative abundance across microbiome replicates
## - Match by treatment group (NOT by individual sample)
## - Spearman correlation across the five group means (n = 5)
## - NO multiple-testing correction is applied to P values
## - Export all raw P values and rho; heatmaps show genera significant for
##   at least one phenotype trait (both traits are displayed for each selected genus)
##
## IMPORTANT:
## This is group-level ecological association (n=5), not
## individual-level correlation or causal inference.
############################################################

rm(list = ls())
options(stringsAsFactors = FALSE)

############################
## 1. Required package
############################
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2", repos = "https://cloud.r-project.org")
}
library(ggplot2)

############################
## 2. Select phenotype file
############################
cat("\nSelect phenotype.txt.\n")
phenotype_file <- file.choose()

phenotype <- read.delim(
  phenotype_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE
)

required_pheno_cols <- c(
  "SampleID",
  "Group1",
  "Root fresh weight(g/Seedlings)",
  "Root_length(cm/seedlings)"
)

missing_pheno_cols <- setdiff(required_pheno_cols, colnames(phenotype))
if (length(missing_pheno_cols) > 0) {
  stop(
    "Phenotype file is missing columns: ",
    paste(missing_pheno_cols, collapse = ", ")
  )
}

phenotype$SampleID <- as.character(phenotype$SampleID)
phenotype$Group1 <- as.character(phenotype$Group1)

trait_cols <- c(
  "Root fresh weight(g/Seedlings)",
  "Root_length(cm/seedlings)"
)

for (tr in trait_cols) {
  phenotype[[tr]] <- suppressWarnings(
    as.numeric(as.character(phenotype[[tr]]))
  )
}

if (anyNA(phenotype[, c("SampleID", "Group1")])) {
  stop("Missing SampleID or Group1 values in phenotype data.")
}

############################
## 3. Define five matched treatment groups
############################
group_levels <- c(
  "RMS-RS",
  "REMS-RS",
  "PMS-RS",
  "LEMS-RS",
  "BMS-RS"
)

# Sample ID prefixes in the microbiome genus tables.
sample_prefix <- c(
  "RMS-RS" = "RMS_",
  "REMS-RS" = "REMS_",
  "PMS-RS" = "PMS_",
  "LEMS-RS" = "LEMS_",
  "BMS-RS" = "BMS_"
)

missing_pheno_groups <- setdiff(group_levels, unique(phenotype$Group1))
if (length(missing_pheno_groups) > 0) {
  stop(
    "These groups are missing in phenotype Group1: ",
    paste(missing_pheno_groups, collapse = ", ")
  )
}

############################
## 4. Calculate phenotype group means
############################
phenotype_group_mean <- do.call(
  rbind,
  lapply(group_levels, function(g) {
    dat <- phenotype[phenotype$Group1 == g, , drop = FALSE]

    data.frame(
      Group = g,
      N_phenotype = nrow(dat),
      Root_fresh_weight_mean = mean(
        dat[["Root fresh weight(g/Seedlings)"]],
        na.rm = TRUE
      ),
      Root_fresh_weight_SD = sd(
        dat[["Root fresh weight(g/Seedlings)"]],
        na.rm = TRUE
      ),
      Root_length_mean = mean(
        dat[["Root_length(cm/seedlings)"]],
        na.rm = TRUE
      ),
      Root_length_SD = sd(
        dat[["Root_length(cm/seedlings)"]],
        na.rm = TRUE
      ),
      stringsAsFactors = FALSE
    )
  })
)

if (any(!is.finite(phenotype_group_mean$Root_fresh_weight_mean)) ||
    any(!is.finite(phenotype_group_mean$Root_length_mean))) {
  stop("At least one phenotype group mean is not finite. Check phenotype values.")
}

############################
## 5. Select the four genus relative-abundance files
############################
cat(
  "\nPlease select the FOUR genus-level RELATIVE abundance files, ",
  "one by one, in this exact order:\n",
  "1. Rhizosphere (83 genera)\n",
  "2. Root Endosphere (27 genera)\n",
  "3. Phyllosphere (65 genera)\n",
  "4. Leaf Endosphere (9 genera)\n",
  sep = ""
)

niche_info <- data.frame(
  Niche = c(
    "01_Rhizosphere",
    "02_Root_Endosphere",
    "03_Phyllosphere",
    "04_Leaf_Endosphere"
  ),
  Expected_Genera = c(83, 27, 65, 9),
  stringsAsFactors = FALSE
)

genus_files <- character(4)

for (i in seq_len(4)) {
  cat("\nSelect genus relative abundance file for: ",
      niche_info$Niche[i], "\n", sep = "")
  genus_files[i] <- file.choose()
}

############################
## 6. Select output directory
############################
cat("\nSelect an existing output folder.\n")

if (.Platform$OS.type == "windows") {
  output_parent <- choose.dir(
    default = dirname(phenotype_file),
    caption = "Select output folder for four Spearman analyses"
  )
} else {
  output_parent <- readline("Enter an existing output folder path: ")
}

if (is.null(output_parent) || length(output_parent) != 1 ||
    is.na(output_parent) || !nzchar(output_parent)) {
  stop("No output directory was selected.")
}

output_parent <- normalizePath(
  output_parent,
  winslash = "/",
  mustWork = TRUE
)
output_parent <- sub("/+$", "", output_parent)

out_dir <- paste0(output_parent, "/Four_Niches_Group_Level_Spearman_sig")

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}
if (!dir.exists(out_dir)) {
  stop("Cannot create output folder: ", out_dir)
}

############################
## 7. Safe CSV writer
############################
write_csv_safe <- function(x, filename) {
  parent_dir <- dirname(filename)

  if (!dir.exists(parent_dir)) {
    dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(parent_dir)) {
    stop("Cannot create output folder: ", parent_dir)
  }

  filename <- paste0(
    normalizePath(parent_dir, winslash = "/", mustWork = TRUE),
    "/",
    basename(filename)
  )

  utils::write.csv(
    x,
    file = filename,
    row.names = FALSE,
    na = "",
    fileEncoding = "UTF-8"
  )

  if (!file.exists(filename)) {
    stop("Output file was not created: ", filename)
  }
  invisible(filename)
}

############################
## 8. Match microbiome sample columns to five groups
############################
get_group_samples <- function(column_names, group_name) {
  prefix <- unname(sample_prefix[group_name])
  matched <- column_names[startsWith(column_names, prefix)]

  if (length(matched) == 0) {
    stop(
      "No sample columns found for ", group_name,
      " (expected prefix: ", prefix, ")."
    )
  }

  # Sort samples numerically by replicate suffix, e.g. RMS_1 ... RMS_5.
  suffix_num <- suppressWarnings(
    as.numeric(sub(paste0("^", prefix), "", matched))
  )
  matched[order(suffix_num)]
}

############################
## 9. Function to analyze one niche
############################
analyze_one_niche <- function(i) {

  niche <- niche_info$Niche[i]
  genus_file <- genus_files[i]

  cat("\n")
  cat("====================================================\n")
  cat("Analyzing: ", niche, "\n")
  cat("Input: ", basename(genus_file), "\n")
  cat("====================================================\n")

  genus_dat <- read.csv(
    genus_file,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )

  if (!"Genus" %in% colnames(genus_dat)) {
    stop("Genus column not found in file: ", genus_file)
  }

  genus_dat$Genus <- as.character(genus_dat$Genus)

  if (anyDuplicated(genus_dat$Genus)) {
    stop(
      "Duplicated genus names in ", basename(genus_file),
      ". Aggregate duplicate genus rows before analysis."
    )
  }

  # Identify the 25 sample columns, group by group.
  group_sample_list <- lapply(
    group_levels,
    function(g) get_group_samples(colnames(genus_dat), g)
  )
  names(group_sample_list) <- group_levels

  all_micro_samples <- unlist(group_sample_list, use.names = FALSE)

  if (length(all_micro_samples) != 25) {
    warning(
      niche, ": expected 25 microbiome samples (5 per group), found ",
      length(all_micro_samples), "."
    )
  }

  # Convert abundance columns to numeric.
  for (s in all_micro_samples) {
    genus_dat[[s]] <- suppressWarnings(
      as.numeric(as.character(genus_dat[[s]]))
    )
  }

  value_check <- as.matrix(genus_dat[, all_micro_samples, drop = FALSE])
  if (anyNA(value_check)) {
    stop("NA/non-numeric values found in genus abundance file: ", genus_file)
  }
  if (any(value_check < 0)) {
    stop("Negative relative abundance values found: ", genus_file)
  }

  # Build genus x sample matrix.
  genus_mat <- as.matrix(
    genus_dat[, all_micro_samples, drop = FALSE]
  )
  storage.mode(genus_mat) <- "numeric"
  rownames(genus_mat) <- genus_dat$Genus

  # Calculate genus mean relative abundance within each of the five groups.
  genus_group_mean <- sapply(
    group_levels,
    function(g) {
      smp <- group_sample_list[[g]]
      rowMeans(genus_mat[, smp, drop = FALSE], na.rm = TRUE)
    }
  )

  genus_group_mean <- as.matrix(genus_group_mean)
  rownames(genus_group_mean) <- genus_dat$Genus
  colnames(genus_group_mean) <- group_levels

  # Save group-level genus means.
  genus_mean_df <- data.frame(
    Genus = rownames(genus_group_mean),
    genus_group_mean,
    check.names = FALSE
  )

  niche_out <- paste0(out_dir, "/", niche)
  if (!dir.exists(niche_out)) {
    dir.create(niche_out, recursive = TRUE, showWarnings = FALSE)
  }

  write_csv_safe(
    genus_mean_df,
    paste0(niche_out, "/01_Genus_Group_Mean_Relative_Abundance.csv")
  )

  ############################
  ## 9.1 Combine phenotype and genus means by group
  ############################
  pheno_x <- data.frame(
    Group = phenotype_group_mean$Group,
    Root_fresh_weight = phenotype_group_mean$Root_fresh_weight_mean,
    Root_length = phenotype_group_mean$Root_length_mean,
    stringsAsFactors = FALSE
  )

  # Ensure identical group order in both datasets.
  pheno_x <- pheno_x[
    match(group_levels, pheno_x$Group),
    ,
    drop = FALSE
  ]

  genus_group_mean <- genus_group_mean[
    ,
    group_levels,
    drop = FALSE
  ]

  # Rows = five groups; columns = two phenotype traits + genera.
  combined <- data.frame(
    Group = group_levels,
    Root_fresh_weight = pheno_x$Root_fresh_weight,
    Root_length = pheno_x$Root_length,
    t(genus_group_mean),
    check.names = FALSE
  )

  write_csv_safe(
    combined,
    paste0(niche_out, "/02_Combined_Group_Mean_Data.csv")
  )

  ############################
  ## 9.2 Spearman correlations
  ############################
  genus_names <- rownames(genus_group_mean)
  trait_names <- c("Root_fresh_weight", "Root_length")

  result_list <- list()
  k <- 1

  for (genus in genus_names) {

    x <- as.numeric(genus_group_mean[genus, group_levels])

    for (trait in trait_names) {

      y <- if (trait == "Root_fresh_weight") {
        pheno_x$Root_fresh_weight
      } else {
        pheno_x$Root_length
      }

      valid <- is.finite(x) & is.finite(y)
      n_valid <- sum(valid)

      if (n_valid < 3 ||
          length(unique(x[valid])) < 2 ||
          length(unique(y[valid])) < 2) {

        rho <- NA_real_
        p_value <- NA_real_

      } else {

        test <- suppressWarnings(
          cor.test(
            x[valid],
            y[valid],
            method = "spearman",
            exact = FALSE
          )
        )

        rho <- unname(test$estimate)
        p_value <- test$p.value
      }

      result_list[[k]] <- data.frame(
        Niche = niche,
        Genus = genus,
        Trait = trait,
        N_Groups = n_valid,
        Spearman_rho = rho,
        P_value = p_value,
        stringsAsFactors = FALSE
      )
      k <- k + 1
    }
  }

  cor_result <- do.call(rbind, result_list)

  # No P-value adjustment: retain and report unadjusted Spearman P values.
  cor_result$Significance <- ifelse(
    is.na(cor_result$P_value), "",
    ifelse(
      cor_result$P_value < 0.001, "***",
      ifelse(
        cor_result$P_value < 0.01, "**",
        ifelse(cor_result$P_value < 0.05, "*", "ns")
      )
    )
  )

  cor_result <- cor_result[
    order(cor_result$Trait, cor_result$P_value),
    ,
    drop = FALSE
  ]

  write_csv_safe(
    cor_result,
    paste0(niche_out, "/03_Spearman_All_Genera_Traits_RawP_NoCorrection.csv")
  )

  ############################
  ## 9.3 Wide matrices: rho and raw p
  ############################
  make_wide_matrix <- function(data, value_col) {

    mat <- matrix(
      NA_real_,
      nrow = length(genus_names),
      ncol = length(trait_names),
      dimnames = list(genus_names, trait_names)
    )

    for (j in seq_len(nrow(data))) {
      mat[data$Genus[j], data$Trait[j]] <- data[[value_col]][j]
    }

    as.data.frame(mat, check.names = FALSE)
  }

  rho_wide <- data.frame(
    Genus = genus_names,
    make_wide_matrix(cor_result, "Spearman_rho"),
    check.names = FALSE
  )

  p_wide <- data.frame(
    Genus = genus_names,
    make_wide_matrix(cor_result, "P_value"),
    check.names = FALSE
  )

  write_csv_safe(
    rho_wide,
    paste0(niche_out, "/04_Spearman_Rho_Matrix.csv")
  )
  write_csv_safe(
    p_wide,
    paste0(niche_out, "/05_Spearman_RawP_Matrix.csv")
  )
  ############################
  ## 9.4 Heatmap: significant genera only
  ## A genus is selected if raw P < 0.05 for either phenotype trait.
  ## Both traits are displayed for each selected genus.
  ############################

  significant_genera <- unique(
    cor_result$Genus[
      !is.na(cor_result$P_value) &
        cor_result$P_value < 0.05
    ]
  )

  plot_height <- max(4.5, min(18, 0.45 * length(significant_genera) + 2.5))

  if (length(significant_genera) > 0) {

    plot_dat <- cor_result[
      cor_result$Genus %in% significant_genera,
      ,
      drop = FALSE
    ]

    genus_order <- names(sort(
      tapply(
        plot_dat$P_value,
        plot_dat$Genus,
        function(z) {
          z <- z[is.finite(z)]
          if (length(z) == 0) Inf else min(z)
        }
      )
    ))

    plot_dat$Genus <- factor(plot_dat$Genus, levels = rev(genus_order))
    plot_dat$Trait <- factor(plot_dat$Trait, levels = trait_names)

    plot_dat$Label <- ifelse(
      is.na(plot_dat$Spearman_rho),
      "NA",
      paste0(
        "r=", sprintf("%.2f", plot_dat$Spearman_rho),
        "\nP=",
        ifelse(
          is.na(plot_dat$P_value),
          "NA",
          format.pval(plot_dat$P_value, digits = 2, eps = 0.001)
        ),
        ifelse(
          !is.na(plot_dat$P_value) & plot_dat$P_value < 0.05,
          "*",
          ""
        )
      )
    )

    p_heat <- ggplot(
      plot_dat,
      aes(x = Trait, y = Genus, fill = Spearman_rho)
    ) +
      geom_tile(color = "white", linewidth = 0.35) +
      geom_text(
        aes(label = Label),
        size = 2.7,
        lineheight = 0.9
      ) +
      scale_fill_gradient2(
        low = "#2166AC",
        mid = "white",
        high = "#B2182B",
        midpoint = 0,
        limits = c(-1, 1),
        na.value = "grey90",
        name = "Spearman r"
      ) +
      labs(
        title = paste0(
          gsub("^0[1-4]_", "", niche),
          ": significant genus–phenotype associations"
        ),
        subtitle = paste0(
          "Five treatment-group means (n = 5); genera selected by raw P < 0.05 ",
          "for at least one trait."
        ),
        x = NULL,
        y = NULL,
        caption = paste0(
          "Both traits are shown for each selected genus. ",
          "* raw P < 0.05; no multiple-testing correction. ",
          "Blue = negative; red = positive."
        )
      ) +
      theme_bw(base_size = 10) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
        plot.subtitle = element_text(hjust = 0.5, size = 9),
        axis.text.x = element_text(
          angle = 0, hjust = 0.5, color = "black", face = "bold"
        ),
        axis.text.y = element_text(color = "black", size = 8),
        panel.grid = element_blank(),
        legend.position = "right",
        plot.caption = element_text(size = 8, hjust = 0)
      )

  } else {

    p_heat <- ggplot() +
      annotate(
        "text",
        x = 0,
        y = 0,
        label = "No genera with raw P < 0.05",
        size = 5
      ) +
      labs(
        title = paste0(
          gsub("^0[1-4]_", "", niche),
          ": significant genus–phenotype associations"
        ),
        subtitle = "Five treatment-group means (n = 5)",
        caption = "No multiple-testing correction applied."
      ) +
      xlim(-1, 1) +
      ylim(-1, 1) +
      theme_void() +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
        plot.subtitle = element_text(hjust = 0.5, size = 9),
        plot.caption = element_text(size = 8, hjust = 0)
      )
  }

  ggsave(
    filename = paste0(
      niche_out, "/07_Spearman_Heatmap_Significant_Genera_RawP.png"
    ),
    plot = p_heat,
    width = 8.5,
    height = plot_height,
    dpi = 600,
    limitsize = FALSE
  )

  ggsave(
    filename = paste0(
      niche_out, "/07_Spearman_Heatmap_Significant_Genera_RawP.pdf"
    ),
    plot = p_heat,
    width = 8.5,
    height = plot_height,
    limitsize = FALSE
  )

  if (!file.exists(paste0(
    niche_out, "/07_Spearman_Heatmap_Significant_Genera_RawP.png"
  )) || !file.exists(paste0(
    niche_out, "/07_Spearman_Heatmap_Significant_Genera_RawP.pdf"
  ))) {
    stop("Significant-genus heatmap file was not created for ", niche)
  }

  cat(
    "\n", niche, ": ", length(significant_genera),
    " genera have raw P < 0.05 for at least one phenotype trait.\n",
    sep = ""
  )

  ############################
  ## 9.5 Export group means used in correlation
  ############################
  write_csv_safe(
    phenotype_group_mean,
    paste0(niche_out, "/08_Phenotype_Group_Means.csv")
  )

  data.frame(
    Niche = niche,
    Number_of_Genera = length(genus_names),
    Number_of_Traits = length(trait_names),
    Number_of_Correlation_Tests = nrow(cor_result),
    Number_rawP_lt_0.05 = sum(
      cor_result$P_value < 0.05,
      na.rm = TRUE
    ),
    Groups_Used = paste(group_levels, collapse = ";"),
    Status = "Completed",
    stringsAsFactors = FALSE
  )
}

############################
## 10. Run four niches independently
############################
summary_list <- vector("list", 4)
names(summary_list) <- niche_info$Niche

for (i in seq_len(4)) {

  niche <- niche_info$Niche[i]

  summary_list[[i]] <- tryCatch(
    analyze_one_niche(i),
    error = function(e) {

      err <- conditionMessage(e)
      cat("\nERROR in ", niche, ": ", err, "\n", sep = "")

      data.frame(
        Niche = niche,
        Number_of_Genera = NA_integer_,
        Number_of_Traits = 2,
        Number_of_Correlation_Tests = NA_integer_,
        Number_rawP_lt_0.05 = NA_integer_,
        Groups_Used = paste(group_levels, collapse = ";"),
        Status = "ERROR",
        Error_Message = err,
        stringsAsFactors = FALSE
      )
    }
  )
}

############################
## 11. Export overall summary and input mapping
############################
overall_summary <- do.call(rbind, summary_list)

write_csv_safe(
  overall_summary,
  paste0(out_dir, "/00_Summary_Four_Niche_Spearman_Analyses.csv")
)

input_mapping <- data.frame(
  Niche = niche_info$Niche,
  Selected_Genus_Relative_Abundance_File = genus_files,
  stringsAsFactors = FALSE
)

write_csv_safe(
  input_mapping,
  paste0(out_dir, "/00_Input_File_Mapping.csv")
)

write_csv_safe(
  phenotype_group_mean,
  paste0(out_dir, "/00_Phenotype_Group_Means_All_Five_Groups.csv")
)

method_notes <- data.frame(
  Item = c(
    "Correlation design",
    "Phenotype replication",
    "Microbiome replication",
    "Statistical sample size",
    "Correlation method",
    "Multiple-testing correction",
    "Correction scope",
    "Heatmap labels",
    "Interpretation"
  ),
  Description = c(
    "Group-level correlation between phenotype means and genus relative-abundance means.",
    "Eight phenotype replicates per treatment group, averaged to one group mean.",
    "Five microbiome replicates per treatment group, averaged to one group mean.",
    "Five matched treatment-group means (n = 5), not 40 or 25 individual matched samples.",
    "Spearman rank correlation, cor.test(exact = FALSE).",
    "None; reported P values are unadjusted.",
    "Not applicable.",
    "Cell labels show Spearman rho and raw P value; * indicates raw P < 0.05.",
    "Ecological group-level association; does not establish causality."
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(
  method_notes,
  paste0(out_dir, "/00_Analysis_Method_Notes.csv")
)

cat("\n")
cat("============================================================\n")
cat("FOUR NICHE GROUP-LEVEL SPEARMAN ANALYSES FINISHED.\n")
cat("Output folder:\n", out_dir, "\n\n")
print(overall_summary)
cat("============================================================\n")

