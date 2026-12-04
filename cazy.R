############################################################
## Comparative CAZy analysis: figures + article table (focal only)
## Input : *_CAZy_Summary_Statistics.csv  (5 files)
##         *_CAZy_Family_Count_Matrix.csv (5 files)
##         metadata.tsv                   (需含 Abbreviation / role 列)
## Output: Fig1A_gene_family_counts.pdf
##         Fig1B_GH_vs_GT.pdf
##         Fig1_Combined.pdf              (A + B, 合并版)
##         Fig2_CAZy_family_heatmap.pdf
##         Table1_CAZy_combined.csv       (focal only, n = 75)
## Deps  : tidyverse, pheatmap, ggrepel, patchwork
############################################################

library(tidyverse)
library(pheatmap)
library(ggrepel)
library(patchwork)

# ----------------------------------------------------------
# 0. Focal list from metadata
#    role = focal 的全库白名单（148 个超集）；
#    实际筛选在后续 %in% 匹配时发生——白名单里不在
#    5 份 CSV 中的基因组自然被排除，外群被白名单挡住
# ----------------------------------------------------------
meta  <- read.delim("metadata.tsv", check.names = FALSE)
focal <- meta$Abbreviation[meta$role == "focal"]

cat("Focal whitelist n =", length(focal), "\n")   # 预期 148，正常

# 去前缀工具（CSV 行名形如 01_P_gang）
strip_prefix <- function(x) sub("^[0-9]+_", "", x)

# ----------------------------------------------------------
# 1. Load & merge summary tables (focal only)
# ----------------------------------------------------------
sum_files <- c(
  "Photobacterium" = "Photobacterium_CAZy_Summary_Statistics.csv",
  "GCA-2746365"    = "GCA-2746365_CAZy_Summary_Statistics.csv",
  "Sva-25"         = "Sva-25_CAZy_Summary_Statistics.csv",
  "JABDPF01"       = "JABDPF01_CAZy_Summary_Statistics.csv",
  "SZUA-186"       = "SZUA-186_CAZy_Summary_Statistics.csv")

summary_all <- imap_dfr(sum_files,
                        ~read_csv(.x, show_col_types = FALSE) |>
                          mutate(dataset = .y)) |>
  mutate(dataset = factor(dataset, names(sum_files)),
         Abbrev  = strip_prefix(Genome)) |>
  filter(Abbrev %in% focal) |>            # ★ focal 过滤
  select(-Abbrev) |>
  arrange(dataset, Genome)

# 自检：各属样本数（关键核对点）
stopifnot(nrow(summary_all) == 75)
cat("\nGenomes per dataset (预期 31/24/9/5/6):\n")
print(table(summary_all$dataset))

# ----------------------------------------------------------
# 2. Load & merge family count matrices (focal only)
#    ★ 过滤必须在构建矩阵前完成，否则跨数据集外群重名
#      会导致 pivot_wider 隐式合并
# ----------------------------------------------------------
fam_files <- c(
  "Photobacterium" = "Photobacterium_CAZy_Family_Count_Matrix.csv",
  "GCA-2746365"    = "GCA-2746365_CAZy_Family_Count_Matrix.csv",
  "Sva-25"         = "Sva-25_CAZy_Family_Count_Matrix.csv",
  "JABDPF01"       = "JABDPF01_CAZy_Family_Count_Matrix.csv",
  "SZUA-186"       = "SZUA-186_CAZy_Family_Count_Matrix.csv")

fam_all <- imap_dfr(fam_files,
                    ~read_csv(.x, show_col_types = FALSE) |>
                      rename(Genome = 1) |>
                      pivot_longer(-Genome, names_to = "Family",
                                   values_to = "Count") |>
                      mutate(dataset = .y,
                             Abbrev  = strip_prefix(Genome))) |>
  filter(Abbrev %in% focal) |>            # ★ focal 过滤
  select(-Abbrev)

# 自检：确认无跨数据集重名行
stopifnot(!any(duplicated(unique(fam_all$Genome))))

fam_mat <- fam_all |>
  pivot_wider(names_from = Family, values_from = Count,
              values_fill = 0) |>
  column_to_rownames("Genome")

# ----------------------------------------------------------
# 3. Figure 1A — CAZy genes & families per genome
# ----------------------------------------------------------
p1a <- summary_all |>
  ggplot(aes(reorder(Genome, -CAZy_Annotated_Genes),
             CAZy_Annotated_Genes, fill = dataset)) +
  geom_col(width = .75) +
  geom_point(aes(y = CAZy_Families), shape = 17, size = 1.8) +
  scale_fill_brewer(palette = "Set2", name = "Dataset") +
  labs(x = NULL,
       y = "CAZy annotated genes (bar) / families (triangle)") +
  theme_classic(12) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1,
                                   vjust = .5, size = 6))

ggsave("Fig1A_gene_family_counts.pdf", p1a,
       width = 11, height = 5)

# ----------------------------------------------------------
# 4. Figure 1B — GH vs GT scatter (two strategies)
#    标签名单已剔除外群 E_sedi，并补充属内关键菌株
# ----------------------------------------------------------
label_ids <- c("JAB_4065", "GCA_7625", "P_phos", "P_9205",
               "P_aqui", "P_kish", "JAB_1055")

p1b <- summary_all |>
  ggplot(aes(Class_GT, Class_GH, color = dataset)) +
  geom_point(size = 2.6, alpha = .85) +
  geom_abline(slope = 1, linetype = "dashed", color = "grey50") +
  geom_text_repel(aes(label = Genome),
                  size = 2.5,
                  data = ~filter(.x, CAZy_Annotated_Genes > 50 |
                                   strip_prefix(Genome) %in% label_ids),
                  max.overlaps = 20,
                  show.legend = FALSE) +
  scale_color_brewer(palette = "Set2", name = "Dataset") +
  scale_x_continuous(limits = c(0, 45), breaks = seq(0, 45, 10)) +
  scale_y_continuous(limits = c(0, 45), breaks = seq(0, 45, 10)) +
  labs(x = "GT genes", y = "GH genes") +
  theme_classic(12) +
  coord_fixed(ratio = 1)

ggsave("Fig1B_GH_vs_GT.pdf", p1b, width = 6, height = 7)

# ----------------------------------------------------------
# 4b. Figure 1 合并版 = A + B
#     共享 dataset 图例；A/B 角标由 patchwork 自动添加
# ----------------------------------------------------------
p1 <- (p1a + p1b) +
  plot_layout(guides = "collect",     # 两图图例合并为一个
              widths  = c(2.2, 1)) +  # A 图 75 个基因组较宽
  plot_annotation(tag_levels = "a")   # 自动角标 A / B

ggsave("Fig1_Combined.pdf", p1,
       width = 13, height = 5.5)
ggsave("Fig1_Combined.png", p1,
       width = 13, height = 5.5, dpi = 300)

# ----------------------------------------------------------
# 5. Figure 2 — heatmap of top 25 families (focal only)
# ----------------------------------------------------------
ord  <- summary_all$Genome
keep <- fam_all |> filter(Count > 0) |> count(Family) |>
  slice_max(order_by = n, n = 25) |> pull(Family)

anno_row <- summary_all |> distinct(Genome, dataset) |>
  column_to_rownames("Genome")

pheatmap(fam_mat[ord, keep],
         cluster_rows = FALSE, cluster_cols = TRUE,
         annotation_row = anno_row,
         color = colorRampPalette(c("white", "steelblue", "navy"))(50),
         border_color = "grey85",
         fontsize_row = 6.5, main = "Top 25 CAZy families",
         filename = "Fig2_CAZy_family_heatmap.pdf",
         width = 8, height = 10)

# ----------------------------------------------------------
# 6. Table 1 — combined article table (focal only, CSV export)
#    ★ GH:GT 为池化比值 sum(GH)/sum(GT)
#      （逐基因组均值 mean(GH/GT) 对 GT 小的基因组不稳定）
# ----------------------------------------------------------
key_fams <- c("GH13", "CBM48", "GH31", "AA10", "GH18", "GH20",
              "CBM73", "GH3", "GH5", "GH51", "PL8", "PL13")

# ---- Section B: family presence / copy range per dataset ----
fam_tab <- fam_all |>
  filter(Family %in% key_fams) |>
  group_by(dataset, Family) |>
  summarise(n_genomes  = sum(Count > 0),
            copy_range = ifelse(any(Count > 0),
                                paste0(min(Count[Count > 0]), "-",
                                       max(Count)), "0"),
            .groups = "drop") |>
  mutate(B = paste0(n_genomes, " / ", copy_range)) |>
  select(dataset, Family, B) |>
  pivot_wider(names_from = dataset, values_from = B)

# ---- Section A: genome-level summary per dataset ----
sum_tab <- summary_all |>
  group_by(dataset) |>
  summarise(
    `n`              = n(),
    `Mean ± SD`      = sprintf("%.1f ± %.1f",
                               mean(CAZy_Annotated_Genes),
                               sd(CAZy_Annotated_Genes)),
    `Median (range)` = sprintf("%d (%d-%d)",
                               median(CAZy_Annotated_Genes),
                               min(CAZy_Annotated_Genes),
                               max(CAZy_Annotated_Genes)),
    `GH:GT ratio`    = sprintf("%.2f",
                               sum(Class_GH) / sum(Class_GT)),  # ★ 池化
    .groups = "drop") |>
  mutate(across(-dataset, as.character)) |>      # ★ 统一为字符型
  pivot_longer(-dataset, names_to = "Family", values_to = "value") |>
  pivot_wider(names_from = dataset, values_from = value) |>
  rename(B = Family)          # 与 fam_tab 对齐列名

table1 <- bind_rows(sum_tab, fam_tab)
write_csv(table1, "Table1_CAZy_combined.csv")

# ----------------------------------------------------------
# 7. 终端核对输出（与正文数值对照用）
# ----------------------------------------------------------
cat("\n=== Pooled GH:GT ratio per dataset\n    (预期 1.34 / 0.53 / 0.56 / 1.44 / 0.44) ===\n")
summary_all |>
  group_by(dataset) |>
  summarise(ratio = round(sum(Class_GH) / sum(Class_GT), 2)) |>
  print()

cat("\n=== Chitin module (AA10 + GH18 共有基因组数)\n    (预期 23/31, 0/24, 0/9, 0/5, 0/6) ===\n")
summary_all |>
  select(Genome, dataset) |>
  left_join(
    fam_all |>
      filter(Family %in% c("AA10", "GH18")) |>
      group_by(Genome, Family) |>
      summarise(cnt = sum(Count), .groups = "drop") |>
      pivot_wider(names_from = Family, values_from = cnt,
                  values_fill = 0),
    by = "Genome") |>
  mutate(across(c(AA10, GH18), ~replace_na(.x, 0)),
         both = AA10 > 0 & GH18 > 0) |>
  group_by(dataset) |>
  summarise(n = sum(both), N = n()) |>
  print()
