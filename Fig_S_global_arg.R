# ============================================================
# Fig. S — global ARG copy-number heatmap (all genomes/genes)
# ============================================================
library(pheatmap); library(dplyr); library(tidyr)

save_ph <- function(ph, filename, width, height) {
  if (grepl("\\.png$", filename)) {
    png(filename, width = width, height = height, units = "in", res = 300)
  } else {
    pdf(filename, width = width, height = height)
  }
  grid::grid.newpage(); grid::grid.draw(ph$gtable); dev.off()
}

seagrass_mags <- c("CA1bin6","NA4bin24","NB1bin22","NB3bin31",
                   "SA2bin9","SA4bin29")
core_genes <- c("adeF","qacG","CRP","rsmA","vanT gene in vanG cluster")

genus_of <- function(x) {
  case_when(
    x %in% c("SA2bin9","SA4bin29","P_atra","P_mari","P_swin") ~ "Photobacterium",
    x == "CA1bin6" | grepl("^GCA_", x) ~ "GCA-2746365",
    x %in% c("NA4bin24","S_4335","S_4995","S_5685") ~ "Sva-25",
    x == "NB3bin31" | grepl("^SZU_", x) ~ "SZUA-186",
    x == "NB1bin22" | grepl("^JAB_", x) ~ "JABDPF01",
    x %in% c("V_chol","S_onei","P_aeru") ~ "Outgroup",
    TRUE ~ "Other relatives")
}

## ---------- Matrix ----------
m     <- read.csv("ARG_combined_matrix.csv", check.names = FALSE)
genes <- setdiff(names(m), "Genome")

long <- m %>%
  pivot_longer(all_of(genes), names_to = "gene", values_to = "copy") %>%
  mutate(copy = as.numeric(copy))

keep_genes <- long %>% group_by(gene) %>%
  summarise(s = sum(copy), .groups = "drop") %>% filter(s > 0) %>% pull(gene)

mat_wide <- long %>%
  filter(gene %in% keep_genes) %>%
  pivot_wider(names_from = gene, values_from = copy, values_fill = 0)

genome_ids <- mat_wide$Genome
mat <- as.matrix(mat_wide[, keep_genes])
rownames(mat) <- genome_ids
mat[is.na(mat)] <- 0
colnames(mat) <- substr(colnames(mat), 1, 30)   # truncate overly long column names

stopifnot(nrow(mat) > 50, ncol(mat) > 50, sum(mat) > 0)   # self-check

## ---------- Annotation ----------
ann_row <- data.frame(
  MAG   = factor(ifelse(rownames(mat) %in% seagrass_mags,
                        "Seagrass MAG","Other"),
                 levels = c("Seagrass MAG","Other")),
  Genus = factor(genus_of(rownames(mat))),
  row.names = rownames(mat))
ann_col <- data.frame(
  Set = factor(ifelse(colnames(mat) %in% substr(core_genes,1,30),
                      "Core ARG","Other hit"),
               levels = c("Core ARG","Other hit")),
  row.names = colnames(mat))

mk_cols <- function(lv, pal) setNames(colorRampPalette(pal)(max(length(lv),2)), lv)
ann_colors <- list(
  MAG = c("Seagrass MAG" = "#d6604d", Other = "grey65"),
  Genus = mk_cols(levels(ann_row$Genus),
                  c("#12c4de","#053061","pink","black",
                    "#f4a582","#4323c3","#8166ac")),
  Set = c("Core ARG" = "red", "Other hit" = "grey90"))

## ---------- Plot ----------
ph <- pheatmap(
  mat,
  color = colorRampPalette(c("grey95","#2166ac"))(50),
  breaks = seq(0, max(mat), length.out = 51),
  border_color = "grey80",
  cluster_rows = TRUE, cluster_cols = TRUE,
  clustering_method = "ward.D2",
  annotation_row = ann_row, annotation_col = ann_col,
  annotation_colors = ann_colors,
  fontsize_row = 6, fontsize_col = 6,
  legend = TRUE,
  main = "Strict-level ARG copy numbers (RGI)",
  silent = TRUE)

save_ph(ph, "figS_global_ARG.pdf", 14, 10)
save_ph(ph, "figS_global_ARG.png", 14, 10)
