# ============================================================
# Fig. 5A main text — 6 seagrass MAGs × 5 core ARGs (copy number)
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

seagrass_mags <- c("SA2bin9","SA4bin29",          # Photobacterium first
                   "CA1bin6","NA4bin24",
                   "NB1bin22","NB3bin31")
core_genes <- c("adeF", "qacG", "CRP", "rsmA", "vanT gene in vanG cluster")
mech_of <- c(adeF = "Efflux pump", qacG = "Efflux pump",
             CRP  = "Efflux regulator", rsmA = "Efflux regulator",
             vanT = "Target alteration")   # <-- key name synced to "vanT"
genus_of <- c(SA2bin9 = "Photobacterium", SA4bin29 = "Photobacterium",
              CA1bin6 = "GCA-2746365",    NA4bin24 = "Sva-25",
              NB1bin22 = "JABDPF01",      NB3bin31 = "SZUA-186")

## ---------- Sub-matrix ----------
m     <- read.csv("ARG_combined_matrix.csv", check.names = FALSE)
genes <- setdiff(names(m), "Genome")

long <- m %>%
  pivot_longer(all_of(genes), names_to = "gene", values_to = "copy") %>%
  mutate(copy = as.numeric(copy)) %>%          # safeguard: force numeric
  filter(Genome %in% seagrass_mags, gene %in% core_genes)

mat_wide <- long %>%
  pivot_wider(names_from = gene, values_from = copy, values_fill = 0)

genome_ids <- mat_wide$Genome
mat <- as.matrix(mat_wide[, core_genes])
rownames(mat) <- genome_ids
mat[is.na(mat)] <- 0
mat <- mat[seagrass_mags, , drop = FALSE]      # fix row order
colnames(mat) <- c("adeF","qacG","CRP","rsmA","vanT")

## ---------- Self-check: confirm the data is non-empty ----------
stopifnot(nrow(mat) == 6, ncol(mat) == 5, sum(mat) > 0)

## ---------- Annotation ----------
ann_row <- data.frame(
  Genus = factor(unname(genus_of[rownames(mat)])),
  row.names = rownames(mat))
ann_col <- data.frame(
  Mechanism = factor(unname(mech_of[colnames(mat)]),
                     levels = c("Efflux pump","Efflux regulator",
                                "Target alteration")),
  row.names = colnames(mat))
ann_colors <- list(
  Genus = c(Photobacterium="#f4a582", "GCA-2746365"="#12c4de",
            "Sva-25"="#4323c3", "SZUA-186"="#8166ac", JABDPF01="#053061"),
  Mechanism = c("Efflux pump"="#7fc97f", "Efflux regulator"="#eeaed4",
                "Target alteration"="#afc016"))

## ---------- Plot ----------
ph <- pheatmap(
  mat,
  color         = colorRampPalette(c("white","lightblue"))(50),
  breaks        = seq(0, max(mat), length.out = 51),
  border_color  = "gray80",
  cluster_rows  = FALSE,
  cluster_cols  = FALSE,
  annotation_row = ann_row, annotation_col = ann_col,
  annotation_colors = ann_colors,
  display_numbers = TRUE, number_format = "%.0f", fontsize_number = 11,
  fontsize_row = 9, fontsize_col = 10,
  legend = TRUE,
  main = "Strict-level ARGs in seagrass MAGs",
  silent = TRUE)

save_ph(ph, "fig5A_seagrass_core.pdf", 5.5, 4)
save_ph(ph, "fig5A_seagrass_core.png", 5.5, 4)   # PNG for quick visual confirmation
