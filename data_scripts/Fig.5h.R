# install.packages(c("ggplot2", "dplyr", "tidyr"))

library(ggplot2)
library(dplyr)
library(tidyr)

# ============================================================
# 1. 读取数据
# ============================================================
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

cells <- source_data_read("Source_Data_Fig.xlsx", "Fig.5h", "A2:B81")
sample_id <- cells[[1]]
pattern <- "^(.+)-(Mock|CK|SynCom C)-?([0-9]+)$"
stopifnot(all(grepl(pattern, sample_id)))
treatment <- sub(pattern, "\\2", sample_id)
dat <- data.frame(
  Genotype = sub(pattern, "\\1", sample_id),
  Treatment = ifelse(treatment == "Mock", "CK", treatment),
  Replicate = as.integer(sub(pattern, "\\3", sample_id)),
  Value = source_data_num(cells, 2L)
)

required <- c("Genotype", "Treatment", "Replicate", "Value")
stopifnot(all(required %in% names(dat)))

if (!is.numeric(dat$Value) || any(!is.finite(dat$Value))) {
  stop("Value必须为数值，且不能含缺失值或无穷值。")
}

if (any(dat$Value < 0)) {
  stop("该环形柱状图适用于非负表型值。")
}

treatments <- c("CK", "SynCom C")
if (!setequal(unique(dat$Treatment), treatments)) {
  stop("Treatment必须包含且仅包含CK和SynCom C。")
}

# 基因型顺序：默认按CSV中首次出现的顺序
genotypes <- unique(dat$Genotype)

# 也可以手动指定：
# genotypes <- c("IR2", "IR31", "IR35", "XN9871", "LH3",
#                "LM23", "ZM28", "TM298", "JM91", "IR70")

dat <- dat %>%
  mutate(
    Genotype = factor(Genotype, levels = genotypes),
    Treatment = factor(Treatment, levels = treatments)
  )

counts <- dat %>%
  count(Genotype, Treatment, .drop = FALSE)

if (any(counts$n != 4)) {
  stop("每个Genotype × Treatment组合必须有4个独立重复。")
}

if (anyDuplicated(dat[c("Genotype", "Treatment", "Replicate")])) {
  stop("存在重复的Genotype × Treatment × Replicate编号。")
}

# ============================================================
# 2. 各基因型内ANOVA和Fisher's LSD比较
#    LSD使用ANOVA模型的合并残差方差和残差自由度
# ============================================================
stats <- bind_rows(lapply(genotypes, function(g) {

  d <- droplevels(filter(dat, Genotype == g))
  fit <- aov(Value ~ Treatment, data = d)
  tab <- anova(fit)

  mse <- tab["Residuals", "Mean Sq"]
  df_error <- df.residual(fit)

  if (!is.finite(mse) || mse <= 0) {
    stop(paste("基因型", g, "的模型残差方差为零，无法检验。"))
  }

  means <- tapply(d$Value, d$Treatment, mean)
  n <- table(d$Treatment)

  # 正值表示SynCom C高于CK
  difference <- means["SynCom C"] - means["CK"]

  se_difference <- sqrt(
    mse * (1 / n["CK"] + 1 / n["SynCom C"])
  )

  t_value <- difference / se_difference
  p_lsd <- 2 * pt(-abs(t_value), df = df_error)

  data.frame(
    Genotype = g,
    ANOVA_P = tab["Treatment", "Pr(>F)"],
    Difference = unname(difference),
    LSD_t = unname(t_value),
    df = df_error,
    LSD_P = unname(p_lsd)
  )
}))

# 对本张图所有基因型的CK vs SynCom C比较统一校正
stats <- stats %>%
  mutate(
    P_adj = p.adjust(LSD_P, method = "BH"),
    Significance = case_when(
      P_adj < 0.001 ~ "***",
      P_adj < 0.01  ~ "**",
      P_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

write.csv(stats, "ANOVA_LSD_BH_results.csv", row.names = FALSE)
print(stats)

# ============================================================
# 3. 均值和标准误
# ============================================================
summary_dat <- dat %>%
  group_by(Genotype, Treatment) %>%
  summarise(
    n = n(),
    Mean = mean(Value),
    SEM = sd(Value) / sqrt(n()),
    .groups = "drop"
  )

# 每个扇区使用独立的原始数值刻度
# 仅绘图坐标归一化，统计分析始终使用原始数据
scales_dat <- bind_rows(lapply(genotypes, function(g) {

  raw_max <- max(dat$Value[dat$Genotype == g])

  s <- filter(summary_dat, Genotype == g)
  upper <- max(raw_max, s$Mean + s$SEM)

  if (upper <= 0) stop(paste(g, "的数值全部为零。"))

  # 留出显著性标注空间，并选择便于阅读的最大刻度
  axis_max <- max(pretty(c(0, upper * 1.30), n = 4))

  data.frame(
    Genotype = g,
    AxisMax = axis_max,
    Index = match(g, genotypes)
  )
}))

# ============================================================
# 4. 环形布局参数
# ============================================================
G <- length(genotypes)

inner_radius <- 0.30
sector_half_width <- 0.44
bar_offset <- 0.12
bar_half_width <- 0.095

summary_dat <- summary_dat %>%
  mutate(Genotype = as.character(Genotype)) %>%
  left_join(scales_dat, by = "Genotype") %>%
  mutate(
    x = Index + if_else(Treatment == "CK", -bar_offset, bar_offset),
    y = inner_radius + Mean / AxisMax,
    ymin = inner_radius + pmax(Mean - SEM, 0) / AxisMax,
    ymax = inner_radius + (Mean + SEM) / AxisMax
  )

set.seed(123)

points_dat <- dat %>%
  mutate(Genotype = as.character(Genotype)) %>%
  left_join(scales_dat, by = "Genotype") %>%
  mutate(
    x = Index +
      if_else(Treatment == "CK", -bar_offset, bar_offset) +
      runif(n(), -0.055, 0.055),
    y = inner_radius + Value / AxisMax
  )

# 扇区背景配色
sector_colors <- setNames(
  grDevices::hcl.colors(G, palette = "Pastel 1"),
  genotypes
)

background_dat <- scales_dat %>%
  mutate(
    xmin = Index - sector_half_width,
    xmax = Index + sector_half_width
  )

# 扇区内刻度和虚线
grid_dat <- crossing(
  Genotype = genotypes,
  Fraction = c(0.25, 0.50, 0.75, 1)
) %>%
  left_join(scales_dat, by = "Genotype") %>%
  mutate(
    y = inner_radius + Fraction,
    Label = formatC(
      Fraction * AxisMax,
      format = "fg",
      digits = 3
    )
  )

zero_dat <- scales_dat %>%
  mutate(y = inner_radius, Label = "0")

# 外圈基因型标签角度
label_dat <- scales_dat %>%
  mutate(
    Angle = -360 * (Index - 0.5) / G,
    Angle = if_else(
      Angle < -90 & Angle > -270,
      Angle + 180,
      Angle
    )
  )

# 显著性括号位置：高于数据点和误差线
bracket_dat <- points_dat %>%
  group_by(Genotype) %>%
  summarise(PointMax = max(y), .groups = "drop") %>%
  left_join(
    summary_dat %>%
      group_by(Genotype) %>%
      summarise(ErrorMax = max(ymax), .groups = "drop"),
    by = "Genotype"
  ) %>%
  left_join(stats, by = "Genotype") %>%
  left_join(scales_dat, by = "Genotype") %>%
  mutate(
    y = pmax(PointMax, ErrorMax) + 0.045,
    xleft = Index - bar_offset,
    xright = Index + bar_offset
  )

# ============================================================
# 5. 绘图
# ============================================================
p <- ggplot() +

  # 背景扇区
  geom_rect(
    data = background_dat,
    aes(
      xmin = xmin, xmax = xmax,
      ymin = inner_radius, ymax = inner_radius + 1,
      fill = Genotype
    ),
    alpha = 0.35,
    color = NA
  ) +

  # 外圈标签色带
  geom_rect(
    data = background_dat,
    aes(
      xmin = xmin, xmax = xmax,
      ymin = inner_radius + 1.035,
      ymax = inner_radius + 1.12,
      fill = Genotype
    ),
    color = "black",
    linewidth = 0.45
  ) +

  scale_fill_manual(values = sector_colors, guide = "none") +

  # 独立刻度虚线
  geom_segment(
    data = grid_dat,
    aes(
      x = Index - sector_half_width,
      xend = Index + sector_half_width,
      y = y, yend = y
    ),
    color = "grey65",
    linetype = "dashed",
    linewidth = 0.35
  ) +

  # CK与SynCom C柱子
  # 使用color映射生成图例，填充色直接指定
  geom_rect(
    data = summary_dat,
    aes(
      xmin = x - bar_half_width,
      xmax = x + bar_half_width,
      ymin = inner_radius,
      ymax = y,
      color = Treatment
    ),
    fill = rep(
      c("#C9DDED", "#F0DCE6"),
      length.out = nrow(summary_dat)
    ),
    linewidth = 0.5
  ) +

  # 标准误
  geom_errorbar(
    data = summary_dat,
    aes(x = x, ymin = ymin, ymax = ymax),
    width = 0.065,
    linewidth = 0.45
  ) +

  # 每株独立数据点
  geom_point(
    data = points_dat,
    aes(x = x, y = y),
    shape = 21,
    fill = "white",
    color = "black",
    size = 1.55,
    stroke = 0.4,
    alpha = 0.9
  ) +

  # 显著性括号
  geom_segment(
    data = bracket_dat,
    aes(x = xleft, xend = xright, y = y, yend = y),
    linewidth = 0.45
  ) +
  geom_segment(
    data = bracket_dat,
    aes(x = xleft, xend = xleft, y = y, yend = y - 0.025),
    linewidth = 0.45
  ) +
  geom_segment(
    data = bracket_dat,
    aes(x = xright, xend = xright, y = y, yend = y - 0.025),
    linewidth = 0.45
  ) +
  geom_text(
    data = bracket_dat,
    aes(x = Index, y = y + 0.04, label = Significance),
    size = 3.5
  ) +

  # 原始数值刻度
  geom_text(
    data = grid_dat,
    aes(
      x = Index - sector_half_width,
      y = y,
      label = Label
    ),
    size = 2.4,
    hjust = 1.05
  ) +
  geom_text(
    data = zero_dat,
    aes(
      x = Index - sector_half_width,
      y = y,
      label = Label
    ),
    size = 2.4,
    hjust = 1.05
  ) +

  # 外圈基因型名称
  geom_text(
    data = label_dat,
    aes(
      x = Index,
      y = inner_radius + 1.075,
      label = Genotype,
      angle = Angle
    ),
    size = 3.8
  ) +

  scale_color_manual(
    name = NULL,
    values = c("CK" = "black", "SynCom C" = "black"),
    breaks = treatments,
    guide = guide_legend(
      override.aes = list(
        fill = c("#C9DDED", "#F0DCE6"),
        color = "black",
        linewidth = 0.5
      )
    )
  ) +

  scale_x_continuous(
    limits = c(0.5, G + 0.5),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(0, inner_radius + 1.16),
    expand = c(0, 0)
  ) +

  coord_polar(theta = "x", clip = "off") +

  # 按实际表型修改标题和单位
  labs(
    title = "Shoot fresh weight under drought stress",
    subtitle = "Values in g per seedling; sector-specific scales"
  ) +

  theme_void(base_family = "sans") +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 12),
    plot.title = element_text(
      size = 14, face = "bold", hjust = 0.5
    ),
    plot.subtitle = element_text(size = 10, hjust = 0.5),
    plot.margin = margin(20, 25, 20, 25)
  )

print(p)

# ============================================================
# 6. 保存
# ============================================================
ggsave(
  "Circular_barplot.pdf",
  plot = p,
  width = 11, height = 11,
  bg = "white"
)

ggsave(
  "Circular_barplot.png",
  plot = p,
  width = 11, height = 11,
  dpi = 600,
  bg = "white"
)

