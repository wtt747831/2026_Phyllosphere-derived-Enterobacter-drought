############################################################
## Four niche-specific shared ASV sets quantified in FIVE groups
##
## Shared sets:
## 1. S7221_Rhizosphere      vs RMS-RS
## 2. S7221_Root_Endosphere  vs REMS-RS
## 3. S7221_Phyllosphere     vs PMS-RS
## 4. S7221_Leaf_Endosphere  vs LEMS-RS
##
## Each shared ASV set is quantified in ALL FIVE groups:
## RMS-RS, REMS-RS, PMS-RS, LEMS-RS, BMS-RS.
##
## Shared ASV rule:
## Raw count > 0 in at least one replicate in EACH of the
## two groups defining that shared set.
##
## No rarefaction.
## Relative abundance denominator = total reads of all ASVs
## in each original sample.
##
## Robustness:
## - All four output folders are created before processing.
## - Each pair is processed independently using tryCatch().
## - A failure in one pair does not prevent the other pairs.
## - A status/summary table is written at the end.
############################################################

rm(list = ls())
options(stringsAsFactors = FALSE)

############################
## 1. Select input files
############################
cat("\nSelect ASV abundance table (tab-delimited text file).\n")
asv_file <- file.choose()

cat("\nSelect sample metadata file (tab-delimited text file).\n")
sample_file <- file.choose()

if (!file.exists(asv_file)) {
  stop("ASV table not found: ", asv_file)
}
if (!file.exists(sample_file)) {
  stop("Sample metadata file not found: ", sample_file)
}

############################
## 2. Read input files
############################
asv_table <- read.delim(
  asv_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE
)

sample_info <- read.delim(
  sample_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE
)

if (!all(c("ASVID", "Taxon") %in% colnames(asv_table))) {
  stop(
    "ASV table must contain columns named ASVID and Taxon.\n",
    "Detected columns: ", paste(colnames(asv_table), collapse = ", ")
  )
}
if (!all(c("SampleID", "Group") %in% colnames(sample_info))) {
  stop(
    "Metadata must contain columns named SampleID and Group.\n",
    "Detected columns: ", paste(colnames(sample_info), collapse = ", ")
  )
}

asv_table$ASVID <- trimws(as.character(asv_table$ASVID))
asv_table$Taxon <- as.character(asv_table$Taxon)
sample_info$SampleID <- trimws(as.character(sample_info$SampleID))
sample_info$Group <- trimws(as.character(sample_info$Group))

if (anyNA(asv_table$ASVID) || any(asv_table$ASVID == "")) {
  stop("ASVID contains missing or empty values.")
}
if (anyDuplicated(asv_table$ASVID)) {
  stop("Duplicated ASVID values were detected.")
}
if (anyDuplicated(sample_info$SampleID)) {
  stop("Duplicated SampleID values were detected in metadata.")
}

############################
## 3. Define four shared-ASV sets
############################
pair_info <- data.frame(
  Pair = c(
    "01_Rhizosphere",
    "02_Root_Endosphere",
    "03_Phyllosphere",
    "04_Leaf_Endosphere"
  ),
  Group1 = c(
    "S7221_Rhizosphere",
    "S7221_Root_Endosphere",
    "S7221_Phyllosphere",
    "S7221_Leaf_Endosphere"
  ),
  Group2 = c(
    "RMS-RS",
    "REMS-RS",
    "PMS-RS",
    "LEMS-RS"
  ),
  stringsAsFactors = FALSE
)

# Every shared-ASV set will be quantified in these five groups.
quant_groups <- c(
  "RMS-RS",
  "REMS-RS",
  "PMS-RS",
  "LEMS-RS",
  "BMS-RS"
)

############################
## 4. Validate metadata and sample columns
############################
required_groups <- unique(c(pair_info$Group1, quant_groups))
missing_groups <- setdiff(required_groups, unique(sample_info$Group))

if (length(missing_groups) > 0) {
  stop(
    "The following required groups are absent from metadata:\n",
    paste(missing_groups, collapse = ", ")
  )
}

missing_samples <- setdiff(sample_info$SampleID, colnames(asv_table))
if (length(missing_samples) > 0) {
  stop(
    "The following metadata samples are missing from ASV table columns:\n",
    paste(missing_samples, collapse = ", ")
  )
}

# Keep only the five quantification groups, in metadata order.
quant_meta <- sample_info[
  sample_info$Group %in% quant_groups,
  c("SampleID", "Group"),
  drop = FALSE
]

# Keep the order of groups as specified above, and sample order as metadata.
quant_meta$Group <- factor(
  quant_meta$Group,
  levels = quant_groups
)
quant_meta <- quant_meta[
  order(quant_meta$Group, match(quant_meta$SampleID, sample_info$SampleID)),
  ,
  drop = FALSE
]
quant_meta$Group <- as.character(quant_meta$Group)

quant_samples <- quant_meta$SampleID

cat("\nSample numbers in the five quantification groups:\n")
print(table(factor(quant_meta$Group, levels = quant_groups)))

############################
## 5. Convert ASV abundances to numeric matrix
############################
all_sample_ids <- sample_info$SampleID

abundance_df <- asv_table[, all_sample_ids, drop = FALSE]
abundance_df[] <- lapply(abundance_df, function(x) {
  suppressWarnings(as.numeric(as.character(x)))
})

abundance_check <- as.matrix(abundance_df)

if (anyNA(abundance_check)) {
  stop(
    "NA or non-numeric values were detected in ASV abundance columns. ",
    "Check the ASV table."
  )
}
if (any(abundance_check < 0)) {
  stop("Negative ASV abundances were detected.")
}

count_mat <- as.matrix(abundance_df)
storage.mode(count_mat) <- "numeric"
rownames(count_mat) <- asv_table$ASVID

# Total reads across ALL ASVs for each sample.
sample_library_size <- colSums(count_mat)

zero_library_samples <- names(sample_library_size)[sample_library_size <= 0]
if (length(zero_library_samples) > 0) {
  stop(
    "Samples with zero total reads:\n",
    paste(zero_library_samples, collapse = ", ")
  )
}

############################
## 6. Select output parent folder
############################
cat("\nSelect an existing local folder for saving results.\n")

if (.Platform$OS.type == "windows") {
  output_parent <- choose.dir(
    default = dirname(asv_file),
    caption = "Select output parent folder"
  )
} else {
  output_parent <- readline("Enter an existing output folder path: ")
}

if (is.null(output_parent) || length(output_parent) != 1 ||
    is.na(output_parent) || !nzchar(output_parent)) {
  stop("No output folder was selected.")
}

output_parent <- normalizePath(
  output_parent,
  winslash = "/",
  mustWork = TRUE
)
output_parent <- sub("/+$", "", output_parent)

out_dir <- paste0(
  output_parent,
  "/Shared_ASV_4sets_in_5groups"
)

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
    dir.create(
      parent_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )
  }

  if (!dir.exists(parent_dir)) {
    stop("Cannot create output directory: ", parent_dir)
  }

  normalized_parent <- normalizePath(
    parent_dir,
    winslash = "/",
    mustWork = TRUE
  )

  filename <- paste0(
    normalized_parent,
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
## 8. Extract genus from Taxon
############################
extract_genus <- function(taxon_string) {

  vapply(
    as.character(taxon_string),
    function(x) {

      if (is.na(x) || !nzchar(trimws(x))) {
        return("Unclassified")
      }

      tax_parts <- trimws(
        unlist(strsplit(x, ";", fixed = TRUE))
      )

      genus_part <- tax_parts[grepl("^g__", tax_parts)]

      if (length(genus_part) == 0) {
        return("Unclassified")
      }

      genus_name <- trimws(
        sub("^g__", "", genus_part[1])
      )

      if (
        is.na(genus_name) ||
        genus_name == "" ||
        tolower(genus_name) %in% c(
          "unclassified", "uncultured", "unknown",
          "unidentified", "na", "norank"
        )
      ) {
        return("Unclassified")
      }

      genus_name
    },
    FUN.VALUE = character(1)
  )
}

############################
## 9. Create ALL four pair folders in advance
############################
pair_dirs <- paste0(out_dir, "/", pair_info$Pair)

for (d in pair_dirs) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  if (!dir.exists(d)) {
    stop("Failed to create pair output directory: ", d)
  }
}

# Test write permission in the main output folder.
test_file <- paste0(out_dir, "/__write_test.tmp")
writeLines("test", con = test_file)
if (!file.exists(test_file)) {
  stop("Cannot write to output directory: ", out_dir)
}
unlink(test_file)

cat("\nAll four pair folders were created:\n")
print(pair_dirs)

############################
## 10. Function to process one pair
############################
process_one_pair <- function(i) {

  pair_name <- pair_info$Pair[i]
  group1 <- pair_info$Group1[i]
  group2 <- pair_info$Group2[i]
  pair_dir <- pair_dirs[i]

  cat("\n")
  cat("====================================================\n")
  cat("Processing: ", group1, " vs ", group2, "\n")
  cat("Quantifying in: ", paste(quant_groups, collapse = ", "), "\n")
  cat("====================================================\n")

  # Samples for the two groups defining the shared-ASV set.
  samples_g1 <- sample_info$SampleID[
    sample_info$Group == group1
  ]
  samples_g2 <- sample_info$SampleID[
    sample_info$Group == group2
  ]

  if (length(samples_g1) == 0 || length(samples_g2) == 0) {
    stop("No samples found for defining group(s): ", group1, " / ", group2)
  }

  # Shared ASV: detected in at least one replicate in BOTH defining groups.
  detected_g1 <- rowSums(
    count_mat[, samples_g1, drop = FALSE] > 0
  ) >= 1

  detected_g2 <- rowSums(
    count_mat[, samples_g2, drop = FALSE] > 0
  ) >= 1

  shared_ids <- rownames(count_mat)[detected_g1 & detected_g2]

  cat("Shared ASV number: ", length(shared_ids), "\n")

  # Save the shared ASV count even if no shared ASV is detected.
  if (length(shared_ids) == 0) {

    write_csv_safe(
      data.frame(
        Pair = pair_name,
        Defining_Group1 = group1,
        Defining_Group2 = group2,
        Shared_ASV_Number = 0,
        Status = "No shared ASVs detected"
      ),
      paste0(pair_dir, "/00_Result_Status.csv")
    )

    return(data.frame(
      Pair = pair_name,
      Defining_Group1 = group1,
      Defining_Group2 = group2,
      Shared_ASV_Number = 0,
      Number_of_Genera = 0,
      Status = "No shared ASVs detected",
      Error_Message = "",
      stringsAsFactors = FALSE
    ))
  }

  ############################
  ## 10.1 Shared ASV taxonomy and prevalence
  ############################
  tax_index <- match(shared_ids, asv_table$ASVID)

  shared_tax <- data.frame(
    ASVID = shared_ids,
    Taxon = asv_table$Taxon[tax_index],
    Genus = extract_genus(asv_table$Taxon[tax_index]),
    Detected_Replicates_Group1 = rowSums(
      count_mat[shared_ids, samples_g1, drop = FALSE] > 0
    ),
    Total_Replicates_Group1 = length(samples_g1),
    Detected_Replicates_Group2 = rowSums(
      count_mat[shared_ids, samples_g2, drop = FALSE] > 0
    ),
    Total_Replicates_Group2 = length(samples_g2),
    stringsAsFactors = FALSE
  )

  write_csv_safe(
    shared_tax,
    paste0(pair_dir, "/01_Shared_ASV_ID_Taxonomy_Prevalence.csv")
  )

  ############################
  ## 10.2 Shared ASV raw abundance in ALL FIVE groups
  ############################
  shared_raw <- count_mat[
    shared_ids,
    quant_samples,
    drop = FALSE
  ]

  shared_raw_df <- data.frame(
    ASVID = shared_ids,
    Taxon = shared_tax$Taxon,
    Genus = shared_tax$Genus,
    shared_raw,
    check.names = FALSE
  )

  write_csv_safe(
    shared_raw_df,
    paste0(pair_dir, "/02_Shared_ASV_Raw_Counts_5_Groups.csv")
  )

  ############################
  ## 10.3 Shared ASV relative abundance in ALL FIVE groups
  ############################
  shared_rel <- sweep(
    shared_raw,
    MARGIN = 2,
    STATS = sample_library_size[quant_samples],
    FUN = "/"
  )

  shared_rel_df <- data.frame(
    ASVID = shared_ids,
    Taxon = shared_tax$Taxon,
    Genus = shared_tax$Genus,
    shared_rel,
    check.names = FALSE
  )

  write_csv_safe(
    shared_rel_df,
    paste0(pair_dir, "/03_Shared_ASV_Relative_Abundance_5_Groups.csv")
  )

  ############################
  ## 10.4 Aggregate shared ASVs to genus raw abundance
  ############################
  genus_raw <- rowsum(
    shared_raw,
    group = shared_tax$Genus,
    reorder = TRUE
  )

  genus_raw_df <- data.frame(
    Genus = rownames(genus_raw),
    genus_raw,
    check.names = FALSE
  )

  write_csv_safe(
    genus_raw_df,
    paste0(pair_dir, "/04_Genus_Raw_Abundance_5_Groups.csv")
  )

  ############################
  ## 10.5 Aggregate shared ASVs to genus relative abundance
  ############################
  genus_rel <- sweep(
    genus_raw,
    MARGIN = 2,
    STATS = sample_library_size[quant_samples],
    FUN = "/"
  )

  genus_rel_df <- data.frame(
    Genus = rownames(genus_rel),
    genus_rel,
    check.names = FALSE
  )

  write_csv_safe(
    genus_rel_df,
    paste0(pair_dir, "/05_Genus_Relative_Abundance_5_Groups.csv")
  )

  ############################
  ## 10.6 Calculate genus mean and SD separately in five groups
  ############################
  group_summary_list <- list()

  for (grp in quant_groups) {

    grp_samples <- quant_meta$SampleID[
      quant_meta$Group == grp
    ]

    if (length(grp_samples) == 0) {
      warning("No quantification samples for group: ", grp)
      next
    }

    grp_mat <- genus_rel[
      ,
      grp_samples,
      drop = FALSE
    ]

    grp_mean <- rowMeans(grp_mat, na.rm = TRUE)

    grp_sd <- apply(
      grp_mat,
      1,
      function(z) {
        if (sum(!is.na(z)) <= 1) {
          return(NA_real_)
        }
        sd(z, na.rm = TRUE)
      }
    )

    one_group_summary <- data.frame(
      Shared_ASV_Set = pair_name,
      Defining_Comparison = paste(group1, "vs", group2),
      Quantification_Group = grp,
      Genus = rownames(grp_mat),
      N_Samples = ncol(grp_mat),
      Mean_Relative_Abundance = as.numeric(grp_mean),
      SD_Relative_Abundance = as.numeric(grp_sd),
      stringsAsFactors = FALSE
    )

    one_group_summary <- one_group_summary[
      order(
        one_group_summary$Mean_Relative_Abundance,
        decreasing = TRUE
      ),
      ,
      drop = FALSE
    ]

    group_summary_list[[grp]] <- one_group_summary
  }

  all_group_summary <- do.call(rbind, group_summary_list)

  write_csv_safe(
    all_group_summary,
    paste0(pair_dir, "/06_Genus_Mean_SD_Within_5_Groups.csv")
  )

  ############################
  ## 10.7 Export a compact group-by-genus mean abundance matrix
  ############################
  mean_wide <- reshape(
    all_group_summary[
      ,
      c("Genus", "Quantification_Group", "Mean_Relative_Abundance"),
      drop = FALSE
    ],
    idvar = "Genus",
    timevar = "Quantification_Group",
    direction = "wide"
  )

  colnames(mean_wide) <- sub(
    "^Mean_Relative_Abundance\\.",
    "MeanRA_",
    colnames(mean_wide)
  )

  write_csv_safe(
    mean_wide,
    paste0(pair_dir, "/07_Genus_Mean_Relative_Abundance_Group_Matrix.csv")
  )

  ############################
  ## 10.8 Pair-level summary
  ############################
  result <- data.frame(
    Pair = pair_name,
    Defining_Group1 = group1,
    Defining_Group2 = group2,
    N_Group1_Samples = length(samples_g1),
    N_Group2_Samples = length(samples_g2),
    Shared_ASV_Number = length(shared_ids),
    Number_of_Genera = nrow(genus_raw),
    Quantification_Groups = paste(quant_groups, collapse = ";"),
    Quantification_Samples = length(quant_samples),
    Status = "Completed",
    Error_Message = "",
    stringsAsFactors = FALSE
  )

  write_csv_safe(
    result,
    paste0(pair_dir, "/00_Result_Status.csv")
  )

  cat("Completed: ", pair_name, "\n")
  cat("Shared ASVs: ", length(shared_ids), "\n")
  cat("Genera: ", nrow(genus_raw), "\n")

  result
}

############################
## 11. Run four pairs independently
############################
result_list <- vector("list", nrow(pair_info))
names(result_list) <- pair_info$Pair

for (i in seq_len(nrow(pair_info))) {

  pair_label <- pair_info$Pair[i]

  result_list[[i]] <- tryCatch(
    process_one_pair(i),
    error = function(e) {

      error_text <- conditionMessage(e)

      cat(
        "\nERROR in ", pair_label, ":\n",
        error_text, "\n",
        sep = ""
      )

      # Write an error log inside the affected pair folder.
      error_df <- data.frame(
        Pair = pair_label,
        Defining_Group1 = pair_info$Group1[i],
        Defining_Group2 = pair_info$Group2[i],
        Status = "ERROR",
        Error_Message = error_text,
        stringsAsFactors = FALSE
      )

      try(
        write_csv_safe(
          error_df,
          paste0(pair_dirs[i], "/00_Result_Status_ERROR.csv")
        ),
        silent = TRUE
      )

      data.frame(
        Pair = pair_label,
        Defining_Group1 = pair_info$Group1[i],
        Defining_Group2 = pair_info$Group2[i],
        N_Group1_Samples = sum(sample_info$Group == pair_info$Group1[i]),
        N_Group2_Samples = sum(sample_info$Group == pair_info$Group2[i]),
        Shared_ASV_Number = NA_integer_,
        Number_of_Genera = NA_integer_,
        Quantification_Groups = paste(quant_groups, collapse = ";"),
        Quantification_Samples = length(quant_samples),
        Status = "ERROR",
        Error_Message = error_text,
        stringsAsFactors = FALSE
      )
    }
  )
}

############################
## 12. Export overall summary
############################
valid_results <- result_list[
  !vapply(result_list, is.null, logical(1))
]

if (length(valid_results) > 0) {

  overall_summary <- do.call(rbind, valid_results)

  write_csv_safe(
    overall_summary,
    paste0(out_dir, "/00_Summary_All_Four_Shared_ASV_Sets.csv")
  )

} else {
  warning("No pair result object was returned.")
}

############################
## 13. Export quantification sample metadata
############################
write_csv_safe(
  quant_meta,
  paste0(out_dir, "/00_Metadata_Five_Quantification_Groups.csv")
)

############################
## 14. Export method notes
############################
method_notes <- data.frame(
  Parameter = c(
    "Shared ASV definition",
    "Presence threshold",
    "Shared ASV sets",
    "Quantification groups",
    "Quantification samples",
    "Rarefaction",
    "ASV relative abundance denominator",
    "Genus aggregation",
    "Genus relative abundance denominator",
    "Group summary"
  ),
  Description = c(
    "An ASV must be present in at least one replicate in BOTH groups defining its pair.",
    "Raw abundance > 0.",
    "Four independent sets: Rhizosphere, Root Endosphere, Phyllosphere, Leaf Endosphere.",
    paste(quant_groups, collapse = "; "),
    "All samples from RMS-RS, REMS-RS, PMS-RS, LEMS-RS and BMS-RS.",
    "No rarefaction performed.",
    "Total reads of all ASVs in each original sample.",
    "Sum raw counts of shared ASVs assigned to the same genus.",
    "Genus shared-ASV reads divided by total reads of all ASVs in that sample.",
    "Mean and SD of genus relative abundance across replicates within each of the five groups."
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(
  method_notes,
  paste0(out_dir, "/00_Analysis_Method_Notes.csv")
)

############################
## 15. Final status report
############################
cat("\n")
cat("============================================================\n")
cat("FOUR-PAIR ANALYSIS FINISHED.\n")
cat("Output directory:\n", out_dir, "\n\n")

if (exists("overall_summary")) {
  print(
    overall_summary[
      ,
      c("Pair", "Shared_ASV_Number", "Number_of_Genera", "Status"),
      drop = FALSE
    ]
  )
}

cat("\nCheck each pair folder for its CSV output tables.\n")
cat("============================================================\n")

