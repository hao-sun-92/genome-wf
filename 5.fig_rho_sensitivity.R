#!/usr/bin/env Rscript
# fig_rho_sensitivity.R — One per genus: posterior mean ± 95% HPD of node ages under different ρ
#   + node-age summary table (Ma units, including maximum difference across ρ)
suppressMessages({library(ggplot2); library(dplyr)})

base   <- "E:/Linux_wf/1.2026"
outdir <- "E:/Linux_wf/1.2026/mcmctree_cafe_BAMM"
rhos   <- c("0.01", "0.05", "0.1", "0.3")

dirs <- c(Photobacterium = "0.Photobacterium/P_round2_results",
          GCA  = "2.GCA-2746365/GCA_round2_results",
          Sva  = "1.Sva-25/S_round2_results",
          SZUA = "4.SZUA-186/SZU_round2_results",
          JAB  = "3.JABDPF01/JAB_round2_results")

for (g in names(dirs)) {
  f <- Sys.glob(file.path(base, dirs[[g]], "09_mcmctree",
                          "sensitivity", "sensitivity_wide.csv"))[1]
  if (is.na(f)) { message(g, ": sensitivity_wide.csv does not exist, skipping"); next }
  w <- read.csv(f, check.names = FALSE)
  
  ## Wide table -> long table (×100 converted to Ma)
  long <- do.call(rbind, lapply(rhos, function(r) {
    data.frame(Node = w$Node, rho = r,
               Mean = w[[paste0("Mean_", r)]] * 100,
               Low  = w[[paste0("Lower95HPD_", r)]] * 100,
               Up   = w[[paste0("Upper95HPD_", r)]] * 100)
  }))
  long$Node <- factor(long$Node, levels = rev(unique(long$Node)))
  
  ## ---------- Node-age summary table ----------
  tab <- long %>%
    select(Node, rho, Mean, Low, Up) %>%
    tidyr::pivot_wider(names_from = rho,
                       values_from = c(Mean, Low, Up),
                       names_glue = "{.value}_rho{rho}") %>%
    mutate(
      ## Sensitivity magnitude: range of posterior means across ρ / median of the means
      mean_range_Ma   = apply(across(starts_with("Mean_")), 1, max) -
        apply(across(starts_with("Mean_")), 1, min),
      mean_range_pct  = mean_range_Ma / apply(across(starts_with("Mean_")), 1, median),
      CI_width_min_Ma = apply(across(starts_with("Low_")), 1, min) * 0 +
        (apply(across(starts_with("Up_")), 1, median) -
           apply(across(starts_with("Low_")), 1, median)))
  tab <- tab[order(as.numeric(sub("\\D+", "", tab$Node))), ]
  write.csv(tab, file.path(outdir, paste0("node_age_summary_", g, ".csv")),
            row.names = FALSE)
  cat(g, ": node-age summary table output, ",
      "median of the mean range across rho =",
      round(median(tab$mean_range_Ma), 1), "Ma\n")
  
  ## ---------- Plot (points and error bars share a unified dodge) ----------
  pos <- position_dodge(width = 0.6)
  p <- ggplot(long, aes(Mean, Node, color = rho)) +
    geom_errorbarh(aes(xmin = Low, xmax = Up), height = 0.25,
                   alpha = 0.6, position = pos, linewidth = 0.3) +
    geom_point(size = 1.6, position = pos) +
    labs(x = "Node age (Ma)", y = NULL,
         title = paste(g, "— sensitivity to rho (proportion of neutral sites)"),
         color = expression(rho)) +
    theme_bw(base_size = 10)
  saveRDS(p, file.path(outdir, paste0("plotobj_sens_", g, ".rds")))
  ggsave(file.path(outdir, paste0("fig_rho_sens_", g, ".pdf")),
         p, width = 8, height = max(4, 0.25 * length(unique(long$Node))))
}
