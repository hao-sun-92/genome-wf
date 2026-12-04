############################################################
## Comparative CAZy analysis: figures + article table (focal only)
## Input : *_CAZy_Summary_Statistics.csv  (5 files)
##         *_CAZy_Family_Count_Matrix.csv (5 files)
##         metadata.tsv                   (must contain the Abbreviation / role columns)
## Output: Fig1A_gene_family_counts.pdf
##         Fig1B_GH_vs_GT.pdf
##         Fig1_Combined.pdf              (A + B, merged version)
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
#    The role = focal whitelist over the full set (148-genome superset);
#    actual filtering happens in later %in% matching — genomes in the whitelist
#    absent from the 5 CSVs are naturally excluded; outgroups blocked by the whitelist
# ----------------------------------------------------------
meta  <- read.delim("metadata.tsv", check.names = FALSE)
focal <- meta$Abbreviation[meta$role == "focal"]

cat("Focal whitelist n =", length(focal), "\n")   # expected 148, normal

# Prefix-stripping utility (CSV row names look like 01_P_gang)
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
  filter(Abbrev %in% focal) |>            # ★ focal filtering
  select(-Abbrev) |>
  arrange(dataset, Genome)

# Self-check: sample count per genus (key checkpoint)
stopifnot(nrow(summary_all) == 75)
cat("\nGenomes per dataset (expected 31/24/9/5/6):\n")
print(table(summary_all$dataset))

# ----------------------------------------------------------
# 2. Load & merge family count matrices (focal only)
#    ★ Filtering must be done before building the matrix, otherwise duplicate
#      outgroup names across datasets would cause implicit merging in pivot_wider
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
  filter(Abbrev %in% focal) |>            # ★ focal filtering
  select(-Abbrev)

# Self-check: confirm no duplicate names across datasets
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
#    The label list excludes the outgroup E_sedi and adds key strains within genera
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
# 4b. Figure 1 merged version = A + B
#     Shared dataset legend; A/B tags added automatically by patchwork
# ----------------------------------------------------------
p1 <- (p1a + p1b) +
  plot_layout(guides = "collect",     # merge the legends of the two plots into one
              widths  = c(2.2, 1)) +  # plot A with 75 genomes is wider
  plot_annotation(tag_levels = "a")   # automatic A / B tags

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
#    ★ GH:GT is the pooled ratio sum(GH)/sum(GT)
#      (the per-genome mean mean(GH/GT) is unstable for genomes with small GT)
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
                               sum(Class_GH) / sum(Class_GT)),  # ★ pooled
    .groups = "drop") |>
  mutate(across(-dataset, as.character)) |>      # ★ unify to character type
  pivot_longer(-dataset, names_to = "Family", values_to = "value") |>
  pivot_wider(names_from = dataset, values_from = value) |>
  rename(B = Family)          # align column names with fam_tab

table1 <- bind_rows(sum_tab, fam_tab)
write_csv(table1, "Table1_CAZy_combined.csv")

# ----------------------------------------------------------
# 7. Terminal cross-check output (for comparison with main-text numbers)
# ----------------------------------------------------------
cat("\n=== Pooled GH:GT ratio per dataset\n    (expected 1.34 / 0.53 / 0.56 / 1.44 / 0.44) ===\n")
summary_all |>
  group_by(dataset) |>
  summarise(ratio = round(sum(Class_GH) / sum(Class_GT), 2)) |>
  print()

cat("\n=== Chitin module (number of genomes with both AA10 + GH18)\n    (expected 23/31, 0/24, 0/9, 0/5, 0/6) ===\n")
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
