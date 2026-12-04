# ============================================================ #
# 全局系统发育树（27 genomes）—— ggtree 出版级出图（终稿）
# · 图例：右侧竖排（面板外，不压树）
# · xlim 自动拟合：树+标签刚好填满绘图区
# · tip 标签格式（★本版更新，与属图统一）：
#     属名(全名) + 种加词/sp编号 + Revised strain ID
#     海草 MAG 追加 " *" 并加粗
#     全局树覆盖多属，属名保留全称，不启用缩写
# ============================================================ #

library(treeio)
library(ggtree)
library(ggplot2)
library(ape)

# ---------- 0. 自动拟合 xlim 的辅助函数 ---------- #
# 思路：在隐形设备上实测标签物理宽度(英寸)，反推树+标签
# 刚好填满绘图区所需的坐标总长。
# 注意：fig_width 必须与 ggsave 的 width 一致！
# panel_in 已扣除右侧图例（约 1 英寸）和页边距
fit_xlim <- function(p, labels, geom_size = 2.8, fig_width = 8, extra = 0.06) {
  d  <- max(p$data$x, na.rm = TRUE)
  pt <- geom_size * 2.845
  pdf(NULL, width = fig_width, height = 8, pointsize = 12)
  w_in <- max(strwidth(labels, units = "inches", cex = pt / 12))
  dev.off()
  panel_in <- fig_width - 1.0 - fig_width * 0.08
  total  <- d / (1 - w_in / panel_in)
  total + extra
}

# ---------- 0.5 tip 标签构造（★与 genus_tree.R 完全一致） ---------- #
# 全局树覆盖多属 → 属名一律全称，abbr 保持 NULL
genus_abbr <- NULL

make_figlabel <- function(df, abbr = NULL) {
  gn <- if (!is.null(abbr) && df$Genus %in% names(abbr)) {
    unname(abbr[df$Genus])
  } else {
    df$Genus
  }
  sp <- sub("^\\S+\\s+", "", df$Species_name)
  paste0(gn, " ", sp, " ", df$Revised_strain_ID)
}

# ---------- 1. 读入数据 ---------- #
meta <- read.delim("metadata.tsv", stringsAsFactors = FALSE, check.names = FALSE)
tree <- read.tree("Global_partitions.nex.treefile")

# 列名标准化
names(meta)[names(meta) == "Species name"]      <- "Species_name"
names(meta)[names(meta) == "Revised strain ID"] <- "Revised_strain_ID"
names(meta)[names(meta) == "Env class"]         <- "Env_class"
names(meta)[names(meta) == "Isolation source"]  <- "Isolation_source"

# 以外群定根 + 梯化
tree <- root(tree, outgroup = "S_onei", resolve.root = TRUE)
tree <- ladderize(tree)

# 清洗内部节点 label：转数值（bootstrap），非数值 → NA
tree$node.label <- suppressWarnings(as.numeric(tree$node.label))

# ---------- 2. 准备注释数据 ---------- #
sub_meta <- meta[match(tree$tip.label, meta$Abbreviation), ]
stopifnot(!any(is.na(sub_meta$Abbreviation)))

# 【关键】%<+% 按第一列做连接键 → Abbreviation 必须是第一列
sub_meta <- sub_meta[, !names(sub_meta) %in% "label"]
sub_meta <- sub_meta[, c("Abbreviation", setdiff(names(sub_meta), "Abbreviation"))]

# 环境分类顺序与配色
env_levels <- c("plant-associated", "sediment", "seawater",
                "extreme", "host-associated", "other")
env_cols   <- c("#E69F00", "#56B4E9", "#009E73",
                "#CC79A7", "#999999", "#F0E442")
names(env_cols) <- env_levels
sub_meta$Env_class <- factor(sub_meta$Env_class, levels = env_levels)

# ★ tip 标签：属名 + 种加词 + 菌株号；海草 MAG 追加星号
sub_meta$FigLabel <- make_figlabel(sub_meta, genus_abbr)
stopifnot(!any(duplicated(sub_meta$FigLabel)))   # 标签唯一性保险

# ---------- 3. 基础树对象 + 动态参数（必须在 + 链外定义） ---------- #
p <- ggtree(tree, linewidth = 0.7, color = "grey25") %<+% sub_meta

# ★修复2（与属图一致）：数值型 bootstrap 列
# ggtree 的 label 是字符型，"100" >= "95" 为字典序比较（FALSE），
# 导致所有 100 被过滤。后续判断一律用 bootstrap 数值列。
p$data$bootstrap <- suppressWarnings(as.numeric(p$data$label))

root_node <- length(tree$tip.label) + 1
genus_nodes <- list(
  Photobacterium = ape::getMRCA(tree, c("SA4bin29", "SA2bin9", "P_atra", "P_mari", "P_swin")),
  `GCA-2746365`  = ape::getMRCA(tree, c("CA1bin6", "GCA_7795", "GCA_1745", "GCA_7625")),
  JABDPF01       = ape::getMRCA(tree, c("JAB_1055", "JAB_2915", "NB1bin22", "JAB_4065")),
  `Sva-25`       = ape::getMRCA(tree, c("S_5685", "S_4335", "NA4bin24", "S_4995")),
  `SZUA-186`     = ape::getMRCA(tree, c("NB3bin31", "SZU_2135", "SZU_4155", "SZU_4335"))
)
# 自查：某属 MRCA = 根节点则罩全树，需收窄 tip 集合
sapply(genus_nodes, function(n) if (n == root_node) "!! IS ROOT — 收窄" else "ok")

# 比例尺参数（动态：树顶上方）
ntip <- length(tree$tip.label)
sb_y  <- ntip + 1.6
sb_x0 <- 0; sb_x1 <- 0.5

# 画布宽度（ggsave 与 fit_xlim 共用）
fig_w <- 8

# xlim 自动拟合（★用带星号的新标签 FigLabel 测算，否则会溢出）
labs_all <- ifelse(sub_meta$Group == "seagrass MAG",
                   paste0(sub_meta$FigLabel, " *"),
                   sub_meta$FigLabel)
xlim_end <- fit_xlim(p, labs_all, geom_size = 2.8, fig_width = fig_w)

# ★属级高亮块右端：跟随新 xlim_end 对齐（标签变长后树区右边界后移）
hl_end <- xlim_end * 0.98   # 或改回 max(p$data$x) + 0.08，见下方说明

# ---------- 4. 出图 ---------- #
pg <- p +
  # 属级背景高亮（五个块右端对齐）
  geom_hilight(data = data.frame(node = unlist(genus_nodes),
                                 GenusName = names(genus_nodes)),
               aes(node = node, fill = GenusName),
               alpha = 0.18, extendto = hl_end) +
  scale_fill_manual(values = c(Photobacterium = "#E69F00",
                               `GCA-2746365`  = "#56B4E9",
                               JABDPF01       = "#009E73",
                               `Sva-25`       = "#CC79A7",
                               `SZUA-186`     = "#8B7355"),
                    guide = "none") +
  # tip 标签：属名+种名+菌株号；海草 MAG 追加星号并加粗
  geom_tiplab(aes(label = ifelse(Group == "seagrass MAG",
                                 paste0(FigLabel, " *"),
                                 FigLabel),
                  fontface = ifelse(Group == "seagrass MAG", "bold", "italic")),
              size = 2.8, align = TRUE, linesize = 0.15, offset = 0.008) +
  # tip 点按环境分类着色
  geom_tippoint(aes(color = Env_class), size = 1.9, alpha = 0.9) +
  scale_color_manual(values = env_cols, name = "Environment") +
  # bootstrap：≥95 黑色加粗；70–95 灰色（与属图统一）
  # ★修复2：subset 改用数值列 bootstrap，不再用字符 label 比较
  geom_text2(aes(subset = !isTip & !is.na(bootstrap) & bootstrap >= 95,
                 label = label),
             hjust = -0.15, size = 2.2, show.legend = FALSE,
             color = "black", fontface = "bold") +
  geom_text2(aes(subset = !isTip & !is.na(bootstrap) & bootstrap >= 70 &
                   bootstrap < 95, label = label),
             hjust = -0.15, size = 2.2, show.legend = FALSE, color = "grey45") +
  # ---------- 比例尺（左上角：光杆线 + 两端竖线） ---------- #
  annotate("segment", x = sb_x0, xend = sb_x1, y = sb_y, yend = sb_y,
           linewidth = 0.4, color = "black") +
  annotate("segment", x = sb_x0, xend = sb_x0, y = sb_y - 0.25, yend = sb_y + 0.25,
           linewidth = 0.4, color = "black") +
  annotate("segment", x = sb_x1, xend = sb_x1, y = sb_y - 0.25, yend = sb_y + 0.25,
           linewidth = 0.4, color = "black") +
  annotate("text", x = (sb_x0 + sb_x1) / 2, y = sb_y + 1.0,
           label = "0.5 substitutions/site",
           size = 2.3, color = "black") +
  theme_tree() +
  theme(legend.position = "right",
        legend.direction = "vertical",
        legend.background = element_blank(),
        legend.title = element_text(size = 9),
        legend.text  = element_text(size = 8)) +
  xlim_tree(xlim_end)

pg
ggsave("Fig_global_tree.pdf", pg, width = fig_w, height = 7.6, useDingbats = FALSE)
ggsave("Fig_global_tree.png", pg, width = fig_w, height = 7.6, dpi = 300)

cat("Done: Fig_global_tree (27 tips, max label",
    max(nchar(labs_all)), "chars, bootstrap>=95:",
    sum(p$data$bootstrap >= 95, na.rm = TRUE), ")\n")
