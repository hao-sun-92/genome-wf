#!/usr/bin/env Rscript
# fig_assemble.R — Read the figure objects saved by each script and assemble them into vectors with patchwork
suppressMessages({library(patchwork); library(ggplot2)})

outdir <- "E:/Linux_wf/1.2026/mcmctree_cafe_BAMM"
rdobj <- function(f) readRDS(file.path(outdir, f))

gens <- c("Photobacterium", "GCA", "Sva", "SZUA", "JAB")

## ---------- Fig. 2: CAFE5 (A scatter + B–F five-genus heatmaps) ----------
fig2 <- (wrap_elements(full = rdobj("plotobj_scatter.rds")) |
           wrap_elements(full = rdobj(paste0("plotobj_hm_Photobacterium.rds"))) |
           wrap_elements(full = rdobj(paste0("plotobj_hm_GCA.rds")))) /
  (wrap_elements(full = rdobj(paste0("plotobj_hm_Sva.rds"))) |
     wrap_elements(full = rdobj(paste0("plotobj_hm_SZUA.rds"))) |
     wrap_elements(full = rdobj(paste0("plotobj_hm_JAB.rds")))) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))
ggsave(file.path(outdir, "Fig2_CAFE5_combined.pdf"), fig2,
       width = 30, height = 14, limitsize = FALSE)

## ---------- Fig. 3: Robustness (A–E ρ sensitivity / F–J rate-vs-duration) ----------
sens <- lapply(gens, function(g) rdobj(paste0("plotobj_sens_", g, ".rds")))
rate <- lapply(gens, function(g) rdobj(paste0("plotobj_rate_", g, ".rds")))
fig3 <- (wrap_plots(sens, nrow = 1) / wrap_plots(rate, nrow = 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))
ggsave(file.path(outdir, "Fig3_robustness_combined.pdf"), fig3,
       width = 20, height = 9, limitsize = FALSE)

message("✔ Fig2_CAFE5_combined.pdf / Fig3_robustness_combined.pdf output (vector)")
