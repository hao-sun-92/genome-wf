# ============================================================ #
# 属级系统发育树 —— 参数化循环五属（风格与总图统一）
# · 无高亮色块，海草 MAG 仅用 星号+加粗 标记
# · 字体惯例与总图一致：全斜体 + MAG 加粗 *
# · tip 标签格式（★本版更新）：
#     属名(全名) + 种加词/sp编号 + Revised strain ID
#     海草 MAG 追加 " *" 并加粗
#     例：Photobacterium ganghwense JCM 12487T
#         GCA-2746365 rhizosphaerae CA1bin6 *
# · 属名缩写开关 genus_abbr（默认 NULL = 全名；
#   全名太挤时启用，如 Sva-25 树含多个 S 开头属时消歧）
# · 图例：右侧竖排（面板外，不压树）
# · xlim 自动拟合、画布尺寸随 tip 数自适应
# 使用前核对 ★ 标注的两处
# ============================================================ #

library(treeio)
library(ggtree)
library(ggplot2)
library(ape)

# ---------- 0. 自动拟合 xlim（与 main_tree.R 相同函数） ---------- #
# 注意：fig_width 必须与 ggsave 的 width 一致！
fit_xlim <- function(p, labels, geom_size = 2.4, fig_width = 8, extra = 0.06) {
  d  <- max(p$data$x, na.rm = TRUE)
  pt <- geom_size * 2.845
  pdf(NULL, width = fig_width, height = 8, pointsize = 12)
  w_in <- max(strwidth(labels, units = "inches", cex = pt / 12))
  dev.off()
  panel_in <- fig_width - 1.0 - fig_width * 0.08   # 画布 − 图例 − 页边距
  total  <- d / (1 - w_in / panel_in)
  total + extra
}

meta <- read.delim("metadata.tsv", stringsAsFactors = FALSE, check.names = FALSE)
names(meta)[names(meta) == "Species name"]       <- "Species_name"
names(meta)[names(meta) == "Revised strain ID"]  <- "Revised_strain_ID"
names(meta)[names(meta) == "Env class"]          <- "Env_class"

# ---------- 0.5 tip 标签构造（★本版核心改动） ---------- #
# 默认属名全称；如需缩写，取消注释下行（仅消歧用，其他属不受影响）
genus_abbr <- NULL
# genus_abbr <- c("Sva-25" = "Sva", "Shewanella" = "She", "Sedimenticola" = "Sed")

make_figlabel <- function(df, abbr = NULL) {
  gn <- if (!is.null(abbr) && df$Genus %in% names(abbr)) {
    unname(abbr[df$Genus])
  } else {
    df$Genus
  }
  sp <- sub("^\\S+\\s+", "", df$Species_name)   # 种加词 或 sp 编号
  paste0(gn, " ", sp, " ", df$Revised_strain_ID)
}

# 环境分类顺序与配色（与总图完全一致）
env_levels <- c("plant-associated", "sediment", "seawater",
                "extreme", "host-associated", "other")
env_cols   <- c("#E69F00", "#56B4E9", "#009E73",
                "#CC79A7", "#999999", "#F0E442")
names(env_cols) <- env_levels

# ★ 1. 实际 treefile 文件名
genus_files <- c(
  Photobacterium = "Photobacterium_partitions.nex.treefile",
  `GCA-2746365`  = "GCA-2746365_partitions.nex.treefile",
  JABDPF01       = "JABDPF01_partitions.nex.treefile",
  `Sva-25`       = "Sva-25_partitions.nex.treefile",
  `SZUA-186`     = "SZUA-186_partitions.nex.treefile")

# ★ 2. 各属外群（与 mcmctree 定根一致）
outgroups <- c(
  Photobacterium = "S_onei",  # Shewanella oneidensis
  `GCA-2746365`  = "P_aeru",  # Pseudomonas aeruginosa
  JABDPF01       = "P_aeru",
  `Sva-25`       = "P_aeru",
  `SZUA-186`     = "P_aeru")

# 画布宽度（ggsave 与 fit_xlim 共用；右侧图例占约 1 英寸）
fig_w <- 8

for (g in names(genus_files)) {
  tree <- read.tree(genus_files[g])
  og   <- outgroups[g]
  
  if (og %in% tree$tip.label) {
    tree <- root(tree, outgroup = og, resolve.root = TRUE, edgelabel = TRUE)   # ★修复1
  } else {
    # 占位定根（防报错）——若触发此分支说明树里没有外群，根不可靠！
    warning(g, ": 外群 ", og, " 不在树中，已用占位定根，请回比对重建含外群的属树！")
    tree <- root(tree, outgroup = tree$tip.label[1], resolve.root = TRUE, edgelabel = TRUE)   # ★修复1
  }
  tree <- ladderize(tree)
  tree$node.label <- suppressWarnings(as.numeric(tree$node.label))
  
  sub_meta <- meta[match(tree$tip.label, meta$Abbreviation), ]
  stopifnot(!any(is.na(sub_meta$Abbreviation)))
  
  sub_meta <- sub_meta[, !names(sub_meta) %in% "label"]
  sub_meta <- sub_meta[, c("Abbreviation", setdiff(names(sub_meta), "Abbreviation"))]
  sub_meta$Env_class <- factor(sub_meta$Env_class, levels = env_levels)
  
  # tip 标签：属名 + 种加词 + 菌株号；海草 MAG 追加星号（加粗在 aes 里做）
  sub_meta$FigLabel <- make_figlabel(sub_meta, genus_abbr)
  stopifnot(!any(duplicated(sub_meta$FigLabel)))   # 标签唯一性保险
  
  ntip <- length(tree$tip.label)
  p <- ggtree(tree, linewidth = 0.7, color = "grey25") %<+% sub_meta
  
  # ★修复2：数值型 bootstrap 列
  # ggtree 的 label 是字符型，"100" >= "95" 为字典序比较（FALSE），
  # 导致所有 100 被过滤。后续判断一律用 bootstrap 数值列。
  p$data$bootstrap <- suppressWarnings(as.numeric(p$data$label))
  
  # ---------- 动态参数（必须在 + 链外定义） ---------- #
  max_x <- max(p$data$x, na.rm = TRUE)
  sb_y  <- ntip + 1.6
  sb_x0 <- 0; sb_x1 <- 0.05 * max_x
  
  # xlim 自动拟合（fig_width 与 ggsave 一致）；标签按实际 FigLabel 测宽
  labs_all <- ifelse(sub_meta$Group == "seagrass MAG",
                     paste0(sub_meta$FigLabel, " *"),
                     sub_meta$FigLabel)
  xlim_end <- fit_xlim(p, labs_all, geom_size = 2.4, fig_width = fig_w)
  
  # 画布高度随 tip 数自适应
  fig_h <- max(3, ntip * 0.28)
  
  pg <- p +
    # tip 标签：全斜体 + 海草 MAG 追加星号并加粗
    geom_tiplab(aes(label = ifelse(Group == "seagrass MAG",
                                   paste0(FigLabel, " *"),
                                   FigLabel),
                    fontface = ifelse(Group == "seagrass MAG", "bold", "italic")),
                size = 2.4, align = TRUE, linesize = 0.15, offset = 0.005) +
    # tip 点按环境分类着色（同总图）
    geom_tippoint(aes(color = Env_class), size = 1.8, alpha = 0.9) +
    scale_color_manual(values = env_cols, name = "Environment") +
    # bootstrap：≥95 黑色加粗；70–95 灰色（同总图）
    # ★修复2：subset 改用数值列 bootstrap，不再用字符 label 比较
    geom_text2(aes(subset = !isTip & !is.na(bootstrap) & bootstrap >= 95,
                   label = label),
               hjust = -0.15, size = 2.2, color = "black") +
    geom_text2(aes(subset = !isTip & !is.na(bootstrap) & bootstrap >= 70 &
                     bootstrap < 95, label = label),
               hjust = -0.15, size = 2.2, color = "black") +
    # ---------- 比例尺（左上角：光杆线 + 两端竖线，坐标动态） ---------- #
    annotate("segment", x = sb_x0, xend = sb_x1, y = sb_y, yend = sb_y,
             linewidth = 0.4, color = "black") +
    annotate("segment", x = sb_x0, xend = sb_x0, y = sb_y - 0.25, yend = sb_y + 0.25,
             linewidth = 0.4, color = "black") +
    annotate("segment", x = sb_x1, xend = sb_x1, y = sb_y - 0.25, yend = sb_y + 0.25,
             linewidth = 0.4, color = "black") +
    annotate("text", x = (sb_x0 + sb_x1) / 2, y = sb_y + 1.0,
             label = sprintf("%.2f substitutions/site", sb_x1 - sb_x0),
             size = 2.3, color = "black") +
    theme_tree() +
    theme(legend.position = "right",           # 图例：右侧竖排，面板外
          legend.direction = "vertical",
          legend.background = element_blank(),
          legend.title = element_text(size = 9),
          legend.text  = element_text(size = 8)) +
    xlim_tree(xlim_end)    # ← 自动拟合
  
  fn <- paste0("Fig_genus_", gsub("[^A-Za-z0-9]", "", g), "_tree")
  ggsave(paste0(fn, ".pdf"), pg, width = fig_w, height = fig_h, useDingbats = FALSE)
  ggsave(paste0(fn, ".png"), pg, width = fig_w, height = fig_h, dpi = 300)
  cat("Done:", fn, sprintf("(%d tips, %.1fx%.1f in, max label %d chars, bootstrap>=95: %d)\n",
                           ntip, fig_w, fig_h,
                           max(nchar(labs_all)),
                           sum(p$data$bootstrap >= 95, na.rm = TRUE)))   # ★新增对账计数
}

# ★修复2 说明：<70 的节点当前不显示（脚本只有两档）。
# 如需显示第三档，在两个 geom_text2 后追加：
#   geom_text2(aes(subset = !isTip & !is.na(bootstrap) & bootstrap < 70,
#                  label = label),
#              hjust = -0.15, size = 1.8, color = "grey70") +
