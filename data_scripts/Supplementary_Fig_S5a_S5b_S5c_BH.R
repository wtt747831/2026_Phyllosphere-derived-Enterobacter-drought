# Run in the directory containing Table_S6.csv and S5_layout.pdf.
# Default: reproduce the published layout, updating only S5b labels.
# Optional: --original-panels runs the original individual-panel workflow
# with the same five-test correction. Requires the original TXT inputs.
args <- commandArgs(trailingOnly=TRUE)
if (!interactive() && !("--original-panels" %in% args)) {
  path <- grep("^--file=",commandArgs(),value=TRUE)
  if(length(path)) setwd(dirname(normalizePath(sub("^--file=","",path[1]))))
}
pairs <- list(
  S7221_Phyllosphere=c(paste0("S7221_",1:5,"_P"),paste0("PMS_",1:5)),
  S7221_Rhizosphere=c(paste0("S7221_",1:5,"_RS"),paste0("RMS_",1:5)),
  S7221_Leaf_Endosphere=c(paste0("S7221_",1:5,"_LE"),paste0("LEMS_",1:5)),
  S7221_Root_Endosphere=c(paste0("S7221_",1:5,"_RE"),paste0("REMS_",1:5)),
  YN836_Rhizosphere=c(paste0("YN836_",1:5,"_RS"),paste0("BMS_",1:5)))
analysis5 <- function(mat,dir) {
  stopifnot(all(unlist(pairs) %in% colnames(mat)),!anyDuplicated(colnames(mat)))
  h <- apply(mat,2,function(y){ p <- y[y>0]/sum(y); -sum(p*log(p)) })
  kw <- lapply(pairs,function(ids) kruskal.test(h[ids],rep(1:2,each=5)))
  rawp <- unname(vapply(kw,function(t)t$p.value,numeric(1)))
  res <- data.frame(Group1=names(pairs),Group2=c("PMS-RS","RMS-RS","LEMS-RS","REMS-RS","BMS-RS"),
    H=unname(vapply(kw,function(t)t$statistic,numeric(1))),P_value=rawp,
    P_adjusted=p.adjust(rawp,method="BH",n=5))
  write.csv(res,file.path(dir,"S5b_BH.csv"),row.names=FALSE)
  write.csv(data.frame(Sample=names(h),Shannon=h),file.path(dir,"S5b_Shannon.csv"),row.names=FALSE)
  print(res);res
}
if (!("--original-panels" %in% args)) {
  if(file.exists("Table_S6.csv")){
    d <- read.csv("Table_S6.csv",fileEncoding="UTF-8-BOM",check.names=FALSE)
  } else {
    d <- readxl::read_excel("Suppl_Tables_Finally.xlsx",sheet="Table S6",skip=1)
  }
  d <- d[grepl("^ASV",d[[1]]),]
  x <- as.matrix(d[,3:52]); storage.mode(x) <- "double"
  stopifnot(all(is.finite(x)),all(x>=0),all(x==floor(x)),nrow(x)==5725)
  depth <- min(colSums(x));stopifnot(depth==16343)
  set.seed(123)
  rare <- apply(x,2,function(v) tabulate(sample(rep(seq_along(v),v),depth,replace=FALSE),nbins=length(v)))
  stats5 <- analysis5(rare,".")
  # Layout is for these data only. Do not reuse the original plots for other data.
  # Fixed-width text replacement leaves all vector paths and font resources intact.
  pdf <- readBin("S5_layout.pdf","raw",file.info("S5_layout.pdf")$size)
  pos <- sort(c(grepRaw("(= 0.917)",pdf,fixed=TRUE,all=TRUE),
                grepRaw("(= 0.009)",pdf,fixed=TRUE,all=TRUE)))
  stopifnot(length(pos)==5,sum(grepRaw("(P = 0.009)",pdf,fixed=TRUE,all=TRUE)>0)==5)
  for(i in 1:5) {
    idx <- pos[i]+0:8
    stopifnot(rawToChar(pdf[idx])==sprintf("(= %.3f)",stats5$P_value[i]))
    pdf[idx] <- charToRaw(sprintf("(= %.3f)",stats5$P_adjusted[i]))
  }
  writeBin(pdf,"S5_BH.pdf")
  if(requireNamespace("pdftools",quietly=TRUE)){
    pdftools::pdf_convert("S5_BH.pdf",format="png",dpi=600,filenames="S5_BH.png")
  } else message("PDF and statistics saved. For automatic 600 dpi PNG export install pdftools.")
} else {
# ============================================================
# 16S amplicon analysis: global rarefaction followed by
# Group subset analysis
#
# Input files:
#   ASVs_table.txt      ASV count table; first column = ASVID,
#                       remaining columns = sample IDs
#   Sample.txt          sample metadata; must contain SampleID, Group
#   ASVs_taxonomy.txt   taxonomy table; must contain ASVID, Taxon
#
# Workflow:
#   1. Rarefy ALL samples to the minimum library size
#   2. Extract two target Group levels from rarefied data
#   3. Alpha diversity
#   4. Bray-Curtis / PCoA
#   5. PERMANOVA (single comparison between the two groups)
#   6. Genus composition
#
# IMPORTANT:
#   - Edit setwd() before running.
#   - Rarefaction is performed ONCE on all samples.
#   - No second rarefaction is performed after Group subsetting.
# ============================================================

rm(list = ls())
# ============================================================
# 0. Packages
# ============================================================

required_packages <- c(
  "phyloseq",
  "vegan",
  "ggplot2",
  "dplyr",
  "tidyr",
  "ggrepel",
  "RColorBrewer"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg == "phyloseq" || pkg == "vegan") {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager")
      }
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg)
    }
  }
}

suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ggrepel)
  library(RColorBrewer)
})

set.seed(123)


# ============================================================
# 1. Working directory and output directory
# ============================================================

# IMPORTANT: Change this to the folder containing the three input files.
## Run from the folder with the three TXT files.

out_dir <- "Two_groups_16S_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# ============================================================
# 2. Read input files
# ============================================================

asv_raw <- read.delim(
  "ASVs_table.txt",
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

sample <- read.delim(
  "Sample.txt",
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

tax <- read.delim(
  "ASVs_taxonomy.txt",
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

# Check required columns
if (!"SampleID" %in% colnames(sample)) {
  stop("Sample.txt must contain a column named 'SampleID'.")
}

if (!"Group" %in% colnames(sample)) {
  stop("Sample.txt must contain a column named 'Group'.")
}

if (!"ASVID" %in% colnames(tax)) {
  stop("ASVs_taxonomy.txt must contain a column named 'ASVID'.")
}

if (!"Taxon" %in% colnames(tax)) {
  stop("ASVs_taxonomy.txt must contain a column named 'Taxon'.")
}

if (anyDuplicated(sample$SampleID)) {
  stop("Duplicated SampleID found in Sample.txt.")
}

if (anyDuplicated(tax$ASVID)) {
  stop("Duplicated ASVID found in ASVs_taxonomy.txt.")
}


# ============================================================
# 3. Prepare ASV count matrix
# ============================================================

# First column of ASVs_table.txt is assumed to be ASVID.
asv_id <- as.character(asv_raw[[1]])

if (anyDuplicated(asv_id)) {
  stop("Duplicated ASVID found in ASVs_table.txt.")
}

asv_df <- asv_raw[, -1, drop = FALSE]
rownames(asv_df) <- asv_id

# Convert all abundance columns to numeric
asv_df[] <- lapply(asv_df, function(x) {
  suppressWarnings(as.numeric(as.character(x)))
})

asv <- as.matrix(asv_df)
storage.mode(asv) <- "numeric"

if (anyNA(asv)) {
  stop("NA or non-numeric values found in ASV abundance table.")
}

if (any(asv < 0)) {
  stop("Negative values found in ASV abundance table.")
}

if (any(abs(asv - round(asv)) > 1e-8)) {
  stop("ASV table contains non-integer values; check that this is a raw count table.")
}

asv <- round(asv)
storage.mode(asv) <- "integer"

# Remove ASVs with zero counts across all samples
asv <- asv[rowSums(asv) > 0, , drop = FALSE]

# Remove sample columns with no counts (if any)
asv <- asv[, colSums(asv) > 0, drop = FALSE]

# Match ASV table samples with metadata
common_samples <- colnames(asv)[
  colnames(asv) %in% as.character(sample$SampleID)
]

if (length(common_samples) == 0) {
  stop("No sample IDs in ASVs_table.txt match SampleID in Sample.txt.")
}

if (length(common_samples) < ncol(asv)) {
  warning(
    "Some ASV table sample columns are absent from Sample.txt and will be excluded."
  )
}

# Keep sample order as it appears in ASV table
asv <- asv[, common_samples, drop = FALSE]

sample <- sample[
  match(common_samples, sample$SampleID),
  ,
  drop = FALSE
]

if (!identical(colnames(asv), as.character(sample$SampleID))) {
  stop("Sample matching failed; ASV columns and metadata rows are not aligned.")
}

rownames(sample) <- sample$SampleID

# Export sample matching information
write.csv(
  data.frame(
    SampleID = common_samples,
    Group = sample$Group
  ),
  file.path(out_dir, "All_samples_metadata_matched.csv"),
  row.names = FALSE
)


# ============================================================
# 4. Create phyloseq object and rarefy ALL samples
# ============================================================

ps_all <- phyloseq(
  otu_table(asv, taxa_are_rows = TRUE),
  sample_data(sample)
)

# Rarefaction depth is the minimum library size across ALL matched samples
all_depths <- sample_sums(ps_all)
rarefaction_depth <- min(all_depths)

if (rarefaction_depth <= 0) {
  stop("Minimum sequencing depth is zero; check the ASV table.")
}

cat(
  "\nRarefaction depth across ALL samples:",
  rarefaction_depth,
  "\n"
)

write.csv(
  data.frame(
    SampleID = names(all_depths),
    Original_depth = as.numeric(all_depths)
  ),
  file.path(out_dir, "Sequencing_depth_before_rarefaction.csv"),
  row.names = FALSE
)

# Rarefy once across all samples
ps_rarefied <- rarefy_even_depth(
  ps_all,
  sample.size = rarefaction_depth,
  rngseed = 123,
  replace = FALSE,
  trimOTUs = TRUE,
  verbose = TRUE
)

# Export rarefied ASV table for all samples
otu_rare_all <- as(
  otu_table(ps_rarefied),
  "matrix"
)

if (!taxa_are_rows(ps_rarefied)) {
  otu_rare_all <- t(otu_rare_all)
}

write.csv(
  data.frame(
    ASVID = rownames(otu_rare_all),
    otu_rare_all,
    check.names = FALSE
  ),
  file.path(out_dir, "Rarefied_ASV_all_samples.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    SampleID = names(sample_sums(ps_rarefied)),
    Rarefied_depth = as.numeric(sample_sums(ps_rarefied))
  ),
  file.path(out_dir, "Rarefaction_depth_all_samples.csv"),
  row.names = FALSE
)


# ============================================================
# 5. Extract the two target Group levels AFTER rarefaction
#    (Take S7221_Phyllosphere and PMS-RS as examples)
# ============================================================
out_dir2 <- "Two_groups_16S_results/S7221_Phyllosphere_vs_PMS-RS"
dir.create(out_dir2, showWarnings = FALSE, recursive = TRUE)

target_groups <- c(
  "S7221_Phyllosphere",
  "PMS-RS"
)

# Convert phyloseq sample_data to a plain base-R data.frame.
# as.matrix() removes the special sample_data class that can cause
# dplyr::filter() / vec_slice() errors.
sample_all_rarefied <- as.data.frame(
  as.matrix(sample_data(ps_rarefied)),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

sample_all_rarefied$SampleID <- rownames(sample_all_rarefied)

# Check that all requested groups exist
available_groups <- unique(
  as.character(sample_all_rarefied$Group)
)
missing_groups <- setdiff(target_groups, available_groups)

if (length(target_groups) != 2) {
  stop("Exactly two target groups must be specified in target_groups.")
}

if (length(missing_groups) > 0) {
  stop(
    paste(
      "The following target Group values were not found:",
      paste(missing_groups, collapse = ", ")
    )
  )
}

# Extract target samples using base R (avoids sample_data/vctrs class issues)
sample_sub <- sample_all_rarefied[
  as.character(sample_all_rarefied$Group) %in% target_groups,
  ,
  drop = FALSE
]

sample_sub$Group <- factor(
  as.character(sample_sub$Group),
  levels = target_groups
)

selected_samples <- sample_sub$SampleID

ps_sub <- prune_samples(
  selected_samples,
  ps_rarefied
)

# Remove ASVs absent from all selected samples
ps_sub <- prune_taxa(
  taxa_sums(ps_sub) > 0,
  ps_sub
)

# Explicitly set Group factor order in phyloseq metadata
sd_sub <- as.data.frame(
  as.matrix(sample_data(ps_sub)),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
sd_sub$Group <- factor(
  as.character(sd_sub$Group),
  levels = target_groups
)
rownames(sd_sub) <- sample_names(ps_sub)
sample_data(ps_sub) <- sample_data(sd_sub)

# Metadata in the exact order of phyloseq samples.
# Convert through matrix so meta is an ordinary data.frame for dplyr.
meta <- as.data.frame(
  as.matrix(sample_data(ps_sub)),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
meta$SampleID <- rownames(meta)
meta$Group <- factor(
  as.character(meta$Group),
  levels = target_groups
)

stopifnot(
  is.data.frame(sample_all_rarefied),
  !inherits(sample_all_rarefied, "sample_data"),
  is.data.frame(sample_sub),
  !inherits(sample_sub, "sample_data"),
  is.data.frame(meta),
  !inherits(meta, "sample_data")
)

# Check sample numbers and sample alignment
group_n <- table(meta$Group)
print(group_n)

if (any(group_n == 0)) {
  stop("At least one target group has zero samples after extraction.")
}

if (sum(group_n) != nsamples(ps_sub)) {
  stop("Selected sample number does not match phyloseq object.")
}

# Export selected ASV table
otu_sub <- as(
  otu_table(ps_sub),
  "matrix"
)

if (!taxa_are_rows(ps_sub)) {
  otu_sub <- t(otu_sub)
}

write.csv(
  data.frame(
    ASVID = rownames(otu_sub),
    otu_sub,
    check.names = FALSE
  ),
  file.path(out_dir2, "Selected_2groups_Rarefied_ASV.csv"),
  row.names = FALSE
)

write.csv(
  meta,
  file.path(out_dir2, "Selected_2groups_metadata.csv"),
  row.names = FALSE
)

# Verify all selected samples have the same rarefied depth
print(sample_sums(ps_sub))


# ============================================================
# 6. Alpha diversity: Shannon index only
# ============================================================

# Calculate Shannon diversity only
alpha <- estimate_richness(
  ps_sub,
  measures = "Shannon"
)

alpha$SampleID <- rownames(alpha)

alpha <- alpha %>%
  dplyr::left_join(
    meta %>% dplyr::select(SampleID, Group),
    by = "SampleID"
  )

alpha$Group <- factor(
  alpha$Group,
  levels = target_groups
)

# Export sample-level Shannon values
write.csv(
  alpha,
  file.path(out_dir2, "Shannon_diversity_2groups.csv"),
  row.names = FALSE
)

# Non-parametric comparison: Kruskal-Wallis test
# For two independent groups, this is equivalent in inference

shannon_test <- kruskal.test(
  Shannon ~ Group,
  data = alpha
)

all_mat <- as(otu_table(ps_rarefied),"matrix")
if(!taxa_are_rows(ps_rarefied)) all_mat <- t(all_mat)
stats5 <- analysis5(all_mat,out_dir)
selected <- which(vapply(pairs,function(ids) setequal(ids,alpha$SampleID),logical(1)))
stopifnot(length(selected)==1L,abs(stats5$P_value[selected]-shannon_test$p.value)<1e-10)
shannon_stats <- data.frame(Index="Shannon", Group1=target_groups[1],Group=target_groups[2],
 P_value=unname(shannon_test$p.value),P_adjusted=stats5$P_adjusted[selected],
 Test="Kruskal-Wallis")
write.csv(
  shannon_stats,
  file.path(out_dir2, "Shannon_Kruskal_Wallis_BH.csv"),
  row.names = FALSE
)

print(shannon_stats)

# Shannon boxplot with individual samples and adjusted P-value
group_colors <- c(
  "S7221_Phyllosphere" = "#4DBBD5",
  "PMS-RS" = "#E64B35"
)

p_label <- if (shannon_stats$P_adjusted < 0.001) {
  "BH-adjusted P < 0.001"
} else {
  paste0(
    "BH-adjusted P = ",
    formatC(shannon_stats$P_adjusted, format = "f", digits = 3)
  )
}

y_min <- min(alpha$Shannon, na.rm = TRUE)
y_max <- max(alpha$Shannon, na.rm = TRUE)
y_range <- y_max - y_min

if (!is.finite(y_range) || y_range == 0) {
  y_step <- max(abs(y_max), 1) * 0.15
} else {
  y_step <- y_range * 0.18
}

bracket_y <- y_max + y_step
label_y <- bracket_y + y_step * 0.15

p_shannon <- ggplot(
  alpha,
  aes(
    x = Group,
    y = Shannon,
    fill = Group
  )
) +
  geom_boxplot(
    width = 0.6,
    alpha = 0.75,
    outlier.shape = NA
  ) +
  geom_jitter(
    aes(color = Group),
    width = 0.12,
    size = 2.5
  ) +
  annotate(
    "segment",
    x = 1, xend = 2,
    y = bracket_y, yend = bracket_y,
    linewidth = 0.45
  ) +
  annotate(
    "segment",
    x = 1, xend = 1,
    y = bracket_y - y_step * 0.12,
    yend = bracket_y,
    linewidth = 0.45
  ) +
  annotate(
    "segment",
    x = 2, xend = 2,
    y = bracket_y - y_step * 0.12,
    yend = bracket_y,
    linewidth = 0.45
  ) +
  annotate(
    "text",
    x = 1.5,
    y = label_y,
    label = p_label,
    size = 3.2,
    vjust = 0
  ) +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.22))
  ) +
  labs(
    x = NULL,
    y = "Shannon diversity",
    title = "Shannon diversity between two groups",
    caption = "Kruskal-Wallis test; BH adjustment across all five S5b comparisons."
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 25,
      hjust = 1
    ),
    plot.caption = element_text(
      hjust = 0,
      size = 8
    )
  )

ggsave(
  file.path(out_dir2, "Shannon_diversity_2groups.pdf"),
  p_shannon,
  width = 5.5,
  height = 5
)

ggsave(
  file.path(out_dir2, "Shannon_diversity_2groups.png"),
  p_shannon,
  width = 5.5,
  height = 5,
  dpi = 600
)

print(p_shannon)


# ============================================================
# 7. Beta diversity: Bray-Curtis and PCoA
# ============================================================

# Samples x ASVs
otu_matrix <- t(otu_sub)

# Align metadata to distance matrix sample order
meta <- meta[
  match(rownames(otu_matrix), meta$SampleID),
  ,
  drop = FALSE
]

stopifnot(
  identical(rownames(otu_matrix), meta$SampleID)
)

# Bray-Curtis distance
bray_dist <- vegdist(
  otu_matrix,
  method = "bray"
)

write.csv(
  as.matrix(bray_dist),
  file.path(out_dir2, "Bray_Curtis_distance.csv")
)

# PCoA with Cailliez correction for negative eigenvalues
# In stats::cmdscale(), add must be TRUE/FALSE.
# add = TRUE applies the Cailliez correction.
pcoa_result <- cmdscale(
  bray_dist,
  k = 2,
  eig = TRUE,
  add = TRUE
)

# Record the Cailliez correction constant
cat(
  "Cailliez correction constant:",
  pcoa_result$ac,
  "\n"
)

# Percentage of variance explained:
# denominator = sum of positive eigenvalues
eig <- pcoa_result$eig
positive_total <- sum(eig[eig > 0])

if (positive_total <= 0) {
  stop("PCoA has no positive eigenvalues.")
}

percent <- eig[1:2] / positive_total * 100

cat(
  "PCoA1:", round(percent[1], 2), "%\n",
  "PCoA2:", round(percent[2], 2), "%\n"
)

pcoa_df <- data.frame(
  SampleID = rownames(pcoa_result$points),
  PC1 = pcoa_result$points[, 1],
  PC2 = pcoa_result$points[, 2]
) %>%
  left_join(
    meta %>% select(SampleID, Group),
    by = "SampleID"
  )

pcoa_df$Group <- factor(
  pcoa_df$Group,
  levels = target_groups
)

write.csv(
  pcoa_df,
  file.path(out_dir2, "PCoA_coordinates.csv"),
  row.names = FALSE
)

# Plot points without confidence ellipses:
# with only five replicates per group, ellipses may be unstable.
p_pcoa <- ggplot(
  pcoa_df,
  aes(
    x = PC1,
    y = PC2,
    color = Group
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey80"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey80"
  ) +
  geom_point(size = 4) +
  geom_text_repel(
    aes(label = SampleID),
    size = 3,
    show.legend = FALSE
  ) +
  scale_color_manual(values = group_colors) +
  labs(
    x = paste0("PCoA1 (", round(percent[1], 2), "%)"),
    y = paste0("PCoA2 (", round(percent[2], 2), "%)"),
    color = NULL,
    title = "PCoA based on Bray-Curtis distance"
  ) +
  theme_test(base_size = 14) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    legend.position = "right"
  )

ggsave(
  file.path(out_dir2, "PCoA_Bray_Curtis_2groups.pdf"),
  p_pcoa,
  width = 8,
  height = 7
)

ggsave(
  file.path(out_dir2, "PCoA_Bray_Curtis_2groups.png"),
  p_pcoa,
  width = 8,
  height = 7,
  dpi = 600
)


# ============================================================
# 8. Overall PERMANOVA
# ============================================================

set.seed(123)

adonis_all <- adonis2(
  bray_dist ~ Group,
  data = meta,
  permutations = 999,
  method = "bray"
)

print(adonis_all)

write.csv(
  as.data.frame(adonis_all),
  file.path(out_dir2, "PERMANOVA_overall.csv")
)


# ============================================================
# Add PERMANOVA results to PCoA plot
# ============================================================

# This section is placed AFTER the overall PERMANOVA,
# so adonis_all is already available.

# 1. Extract overall PERMANOVA results
adonis_df <- as.data.frame(adonis_all)

overall_R2 <- adonis_df$R2[1]
overall_F <- adonis_df$F[1]
overall_P <- adonis_df$`Pr(>F)`[1]

# Format P value
format_p <- function(p) {
  if (is.na(p)) {
    return("NA")
  } else if (p < 0.001) {
    return("< 0.001")
  } else {
    return(sprintf("= %.3f", p))
  }
}

# 2. Format overall PERMANOVA
overall_label <- paste0(
  "Overall PERMANOVA\n",
  "R² = ", sprintf("%.3f", overall_R2), "\n",
  "F = ", sprintf("%.2f", overall_F), "\n",
  "P ", format_p(overall_P)
)

# 3. The overall PERMANOVA is the only group comparison because
#    exactly two groups are included in this analysis.
permanova_label <- overall_label

# 5. Add statistical information to PCoA plot
p_pcoa_final <- p_pcoa +
  annotate(
    "label",
    x = Inf,
    y = Inf,
    label = permanova_label,
    hjust = 1.05,
    vjust = 1.05,
    size = 3.2,
    label.size = 0.3,
    fill = "white",
    color = "black",
    alpha = 0.9
  ) +
  coord_cartesian(
    clip = "off"
  ) +
  theme(
    plot.margin = margin(
      10, 20, 10, 10
    )
  )

# 6. Save final PCoA plot
# Use out_dir (the output directory defined in this script).
ggsave(
  file.path(
    out_dir2,
    "PCoA_Bray_Curtis_PERMANOVA.pdf"
  ),
  p_pcoa_final,
  width = 10,
  height = 8
)

ggsave(
  file.path(
    out_dir2,
    "PCoA_Bray_Curtis_PERMANOVA.png"
  ),
  p_pcoa_final,
  width = 10,
  height = 8,
  dpi = 600
)

print(p_pcoa_final)


# ============================================================
# 10. Read and parse taxonomy
# ============================================================

tax$ASVID <- trimws(as.character(tax$ASVID))
tax$Taxon <- as.character(tax$Taxon)

tax_levels <- c(
  "Domain",
  "Phylum",
  "Class",
  "Order",
  "Family",
  "Genus",
  "Species"
)

tax_prefix <- c(
  "d__",
  "p__",
  "c__",
  "o__",
  "f__",
  "g__",
  "s__"
)

tax_list <- strsplit(
  tax$Taxon,
  ";",
  fixed = TRUE
)

tax_matrix <- matrix(
  NA_character_,
  nrow = nrow(tax),
  ncol = length(tax_levels)
)

for (i in seq_along(tax_levels)) {
  
  tax_matrix[, i] <- vapply(
    tax_list,
    function(x) {
      
      x <- trimws(x)
      
      index <- grep(
        paste0("^", tax_prefix[i]),
        x
      )
      
      if (length(index) == 0) {
        return(NA_character_)
      }
      
      value <- sub(
        paste0("^", tax_prefix[i]),
        "",
        x[index[1]]
      )
      
      trimws(value)
    },
    character(1)
  )
}

tax_df <- as.data.frame(
  tax_matrix,
  stringsAsFactors = FALSE
)

colnames(tax_df) <- tax_levels

rownames(tax_df) <- tax$ASVID

# Convert empty or missing taxonomy values to Unclassified
for (r in tax_levels) {
  
  tax_df[[r]] <- trimws(
    as.character(tax_df[[r]])
  )
  
  missing <- is.na(tax_df[[r]]) |
    tax_df[[r]] == "" |
    tax_df[[r]] == "NA"
  
  tax_df[[r]][missing] <- "Unclassified"
}

# Retain ALL ASVs in the selected rarefied table.
# ASVs absent from the taxonomy file are assigned Unclassified.
missing_asv <- setdiff(
  rownames(otu_sub),
  rownames(tax_df)
)

cat(
  "Selected ASVs:", nrow(otu_sub), "\n",
  "ASVs missing from taxonomy file:", length(missing_asv), "\n"
)

if (length(missing_asv) > 0) {
  
  missing_tax <- as.data.frame(
    matrix(
      "Unclassified",
      nrow = length(missing_asv),
      ncol = length(tax_levels)
    ),
    stringsAsFactors = FALSE
  )
  
  colnames(missing_tax) <- tax_levels
  rownames(missing_tax) <- missing_asv
  
  tax_df <- rbind(
    tax_df,
    missing_tax
  )
}

# Match taxonomy strictly by ASVID
otu_tax <- otu_sub

tax_sub <- tax_df[
  rownames(otu_tax),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(otu_tax),
    rownames(tax_sub)
  )
)

write.csv(
  data.frame(
    ASVID = rownames(tax_sub),
    tax_sub,
    check.names = FALSE
  ),
  file.path(out_dir2, "Selected_ASV_taxonomy.csv"),
  row.names = FALSE
)


# ============================================================
# 11. Function to calculate taxonomic relative abundance
# ============================================================

get_taxonomic_abundance <- function(
    otu_matrix,
    taxonomy,
    tax_rank
) {
  
  if (!is.character(tax_rank) || length(tax_rank) != 1) {
    stop("tax_rank must be one character string.")
  }
  
  if (!tax_rank %in% colnames(taxonomy)) {
    stop(paste("Taxonomic rank not found:", tax_rank))
  }
  
  # Do not silently drop ASVs
  if (!identical(rownames(otu_matrix), rownames(taxonomy))) {
    stop("ASV IDs or row order do not match between abundance and taxonomy.")
  }
  
  tax_name <- as.character(
    taxonomy[[tax_rank]]
  )
  
  tax_name[
    is.na(tax_name) | trimws(tax_name) == ""
  ] <- "Unclassified"
  
  # Normalize spelling/case so all unclassified entries are combined
  tax_name[
    tolower(trimws(tax_name)) == "unclassified"
  ] <- "Unclassified"
  
  # Aggregate counts at the selected taxonomic rank
  abundance <- rowsum(
    otu_matrix,
    group = tax_name,
    reorder = FALSE
  )
  
  # Relative abundance (%); denominator includes all ASVs
  sample_totals <- colSums(otu_matrix)
  
  relative_abundance <- sweep(
    abundance,
    2,
    sample_totals,
    "/"
  ) * 100
  
  return(relative_abundance)
}


# ============================================================
# 12. Plot group-mean taxonomic composition
# ============================================================

plot_group_mean <- function(
    tax_rank = "Genus",
    top_n = 10
) {
  
  abundance <- get_taxonomic_abundance(
    otu_matrix = otu_tax,
    taxonomy = tax_sub,
    tax_rank = tax_rank
  )
  
  df <- as.data.frame(
    t(abundance),
    check.names = FALSE
  )
  
  df$SampleID <- rownames(df)
  
  df <- df %>%
    pivot_longer(
      cols = -SampleID,
      names_to = "Taxa",
      values_to = "Abundance"
    ) %>%
    left_join(
      meta %>% select(SampleID, Group),
      by = "SampleID"
    )
  
  # Mean abundance for each taxon in each group
  group_mean <- df %>%
    group_by(Group, Taxa) %>%
    summarise(
      Mean_abundance = mean(Abundance),
      .groups = "drop"
    )
  
  # Select Top N based on mean abundance across the two groups,
  # excluding Unclassified so it is always included in Others.
  top_taxa <- group_mean %>%
    filter(Taxa != "Unclassified") %>%
    group_by(Taxa) %>%
    summarise(
      Overall_mean = mean(Mean_abundance),
      .groups = "drop"
    ) %>%
    arrange(desc(Overall_mean)) %>%
    slice_head(n = top_n) %>%
    pull(Taxa)
  
  # Combine all non-Top-N taxa, including Unclassified, into Others.
  group_mean <- group_mean %>%
    mutate(
      Taxa = ifelse(
        Taxa %in% top_taxa,
        Taxa,
        "Others"
      )
    ) %>%
    group_by(Group, Taxa) %>%
    summarise(
      Mean_abundance = sum(Mean_abundance),
      .groups = "drop"
    )
  
  tax_order <- c(
    top_taxa,
    "Others"
  )
  
  tax_order <- unique(
    tax_order[tax_order %in% group_mean$Taxa]
  )
  
  group_mean$Taxa <- factor(
    group_mean$Taxa,
    levels = rev(tax_order)
  )
  
  group_mean$Group <- factor(
    group_mean$Group,
    levels = target_groups
  )
  
  colors <- colorRampPalette(
    brewer.pal(8, "Set2")
  )(length(tax_order))
  
  names(colors) <- tax_order
  
  p <- ggplot(
    group_mean,
    aes(
      x = Group,
      y = Mean_abundance,
      fill = Taxa
    )
  ) +
    geom_col(
      width = 0.65,
      color = "white",
      linewidth = 0.2
    ) +
    scale_fill_manual(
      values = colors
    ) +
    scale_y_continuous(
      limits = c(0, 100),
      expand = c(0, 0)
    ) +
    labs(
      x = NULL,
      y = "Mean relative abundance (%)",
      fill = tax_rank,
      title = paste(
        tax_rank,
        "composition between two groups"
      )
    ) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      axis.text.x = element_text(
        angle = 20,
        hjust = 1
      ),
      legend.title = element_text(face = "bold")
    )
  
  ggsave(
    file.path(
      out_dir2,
      paste0(tax_rank, "_Group_mean_composition.pdf")
    ),
    p,
    width = 8,
    height = 6
  )
  
  ggsave(
    file.path(
      out_dir2,
      paste0(tax_rank, "_Group_mean_composition.png")
    ),
    p,
    width = 8,
    height = 6,
    dpi = 600
  )
  
  write.csv(
    group_mean,
    file.path(
      out_dir2,
      paste0(tax_rank, "_Group_mean_abundance.csv")
    ),
    row.names = FALSE
  )
  
  return(p)
}


# ============================================================
# 15. Generate Genus composition plot only
# ============================================================

p_genus <- plot_group_mean(tax_rank = "Genus", top_n = 10)

print(p_genus)


cat(
  "\n============================================================\n",
  "Analysis completed.\n",
  "Results saved in: ",
  normalizePath(out_dir2),
  "\n============================================================\n",
  sep = ""
)


}

