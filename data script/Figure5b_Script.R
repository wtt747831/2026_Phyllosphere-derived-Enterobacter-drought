library(pheatmap)
library(readxl)

# Create data frame
setwd("/data_script/sup_figs/Figure_5b")
data <- read_excel("Figure_5b.xlsx")
# Convert data to matrix
data1 <- as.matrix(data)

# Perform Z-score normalization for each row (gene)
data_z <- t(scale(t(data1)))  # Transpose, normalize, then transpose back

# Create heatmap color palette
heatmap_colors <- colorRampPalette(c("#a8cae8", "#d1eff4", "#f2fafc", "#fbb46f", "#F58383"))(100)

# Plot heatmap
pheatmap(data_z,
         show_rownames = TRUE,
         show_colnames = TRUE,
         fontsize_col = 10,
         fontsize_row = 10,
         cluster_cols = FALSE,
         cluster_rows = TRUE,
         main = "Heatmap with Z-score Normalized Data",
         color = heatmap_colors,
         filename = "Figure_5b.pdf")