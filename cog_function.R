# ============================================================
# Fig_COG_genus_panels.R — 五属 COG 相对丰度堆积柱状图（focal 版）
# · 每属一个 panel，x 轴按树序（01_、02_…，文件内已是树序）
# · 仅保留 focal 基因组（按 metadata 的 Group role 过滤，剔除全部外群/分子钟）
# · 列统一为字母序（自动兼容 Photobacterium 的 eggNOG 列序）
# · 海草 MAG 标签加星号并加粗（修复了之前前缀不匹配的 bug）
# · facet 宽度按样本数自适应（space = "free_x"）
# ============================================================

suppressMessages({
  library(ggplot2); library(dplyr); library(tidyr)
})

# ★ 按实际路径修改
files <- c(
  Photobacterium = "Photobacterium_COG_Category_Statistics.csv",
  `GCA-2746365`  = "GCA-2746365_COG_Category_Statistics.csv",
  JABDPF01       = "JABDPF01_COG_Category_Statistics.csv",
  `Sva-25`       = "Sva-25_COG_Category_Statistics.csv",
  `SZUA-186`     = "SZUA-186_COG_Category_Statistics.csv"
)

# ★ metadata 路径（包含 Abbreviation 与 Group role 两列）
meta_file <- "metadata.tsv"

# ---- focal 名单（与 CAZy 部分共用同一过滤逻辑）----
meta <- read.delim(meta_file, check.names = FALSE)
focal <- meta$Abbreviation[meta$role == "focal"]

# 海草 MAG 简写（与 metadata 一致），用于加星标
seagrass_mags <- c("SA2bin9", "SA4bin29", "NB1bin22", "NA4bin24",
                   "CA1bin6", "NB3bin31")

# COG 类别说明（图例用）
cog_desc <- c(
  J = "Translation",
  K = "Transcription",
  L = "Replication & repair",
  E = "Amino acid metabolism",
  G = "Carbohydrate metabolism",
  C = "Energy production",
  M = "Cell wall/membrane",
  T = "Signal transduction",
  P = "Inorganic ion transport",
  S = "Function unknown",
  O = "Posttranslational modification",
  F = "Nucleotide metabolism",
  U = "Intracellular trafficking",
  V = "Defense mechanisms",
  H = "Coenzyme metabolism",
  I = "Lipid metabolism",
  N = "Cell motility",
  D = "Cell cycle control",
  Q = "Secondary metabolites",
  R = "General function prediction",
  A = "RNA processing",
  B = "Chromatin",
  W = "Extracellular structures",
  Z = "Cytoskeleton",
  Y = "Nuclear structure",
  X = "Mobilome"
)

# ---- 读入并统一列序 ----
df_list <- lapply(names(files), function(g) {
  d <- read.csv(files[[g]], check.names = FALSE, row.names = 1)
  cols <- sort(names(d))                # 字母序列（自动兼容各文件列序差异）
  d <- d[, cols, drop = FALSE]
  d <- sweep(d, 1, rowSums(d), "/") * 100   # → 相对丰度 %
  d$Genome <- rownames(d)
  d$Genus  <- g
  d
})
df_all <- bind_rows(df_list)

# ---- focal 过滤（先去前缀再匹配 metadata 缩写）----
df_all <- df_all %>%
  mutate(Abbrev = sub("^[0-9]+_", "", Genome)) %>%
  filter(Abbrev %in% focal) %>%
  select(-Abbrev)

# ---- 长表 ----
df_long <- df_all %>%
  pivot_longer(-c(Genome, Genus), names_to = "COG", values_to = "Pct") %>%
  mutate(
    Genome   = factor(Genome, levels = df_all$Genome),   # 保持树序
    Abbrev   = sub("^[0-9]+_", "", as.character(Genome)),
    COG      = factor(COG, levels = sort(unique(COG))),
    Seagrass = Abbrev %in% seagrass_mags
  )

# ---- COG 配色（26 类，按字母序自动分配高区分度色板）----
n_cog <- nlevels(df_long$COG)
cog_cols <- setNames(
  c("#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4",
    "#91D1C2","#DC0000","#7E6148","#B09C85","#8B5CF6","#FEC44F",
    "#FB9A99","#A6D854","#FFD92F","#E78AC3","#666666","#B3B3B3",
    "#1B9E77","#D95F02","#7570B3","#E7298A","#66A61E","#E6AB02",
    "#66C2A5","#FC8D62")[seq_len(n_cog)],
  levels(df_long$COG)
)

# ---- x 轴标签：海草 MAG 加星号（先去前缀匹配，再对原始标签加星）----
lab <- levels(df_long$Genome)
names(lab) <- lab
is_sg <- sub("^[0-9]+_", "", lab) %in% seagrass_mags
lab[is_sg] <- paste0(lab[is_sg], " *")

# ---- 绘图 ----
p <- ggplot(df_long, aes(x = Genome, y = Pct, fill = COG)) +
  geom_col(width = 0.85, color = "white", linewidth = 0.15) +
  facet_wrap(~ Genus, scales = "free_x", space = "free_x", nrow = 1) +
  scale_fill_manual(values = cog_cols,
                    labels = function(x) paste0(x, ": ", cog_desc[x])) +
  scale_x_discrete(labels = lab) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Relative abundance (%)",
       fill = "COG category") +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6.5),
    strip.text  = element_text(face = "bold.italic", size = 11),
    strip.background = element_blank(),
    legend.text = element_text(size = 6.5),
    legend.title = element_text(size = 8),
    legend.key.size = unit(0.28, "cm")
  )

ggsave("Fig_COG_genus_panels.pdf", p, width = 12, height = 5.5,
       useDingbats = FALSE)
ggsave("Fig_COG_genus_panels.png", p, width = 12, height = 5.5, dpi = 300)

# ---- 合并五份 COG 表为一张 Supplementary Table（focal only，字母序列）----
merge_cog_table <- function(files, focal) {
  df_list <- lapply(names(files), function(g) {
    d <- read.csv(files[[g]], check.names = FALSE, row.names = 1)
    d$Genus  <- g
    d$Genome <- rownames(d)
    d
  })
  out <- bind_rows(df_list)
  
  # 去前缀 + focal 过滤
  out <- out %>%
    mutate(Abbrev = sub("^[0-9]+_", "", Genome)) %>%
    filter(Abbrev %in% focal) %>%
    select(-Abbrev)
  
  # 统一列结构：补齐缺失类别列为 0
  all_cog <- sort(setdiff(names(out), c("Genome", "Genus")))
  for (cc in setdiff(all_cog, names(out))) out[[cc]] <- 0
  out[, c("Genome", "Genus", all_cog)]
}

cog_table <- merge_cog_table(files, focal)
write.csv(cog_table, "SuppTable_COG_counts_focal.csv", row.names = FALSE)

# ---- （可选）打印 focal 数目核对 ----
cat("Focal genomes per genus:\n")
print(table(df_all$Genus))
