#!/usr/bin/env Rscript
# fig_rate_vs_time.R — Per genus: branch duration vs substitution rate
#   + Spearman correlation annotation + root branch flagged + branch-rate table (branch_rates_all_genera.csv)
suppressMessages({library(ggplot2); library(dplyr); library(patchwork)})

base   <- "E:/Linux_wf/1.2026"
outdir <- "E:/Linux_wf/1.2026/mcmctree_cafe_BAMM"

dirs <- c(Photobacterium = "0.Photobacterium/P_round2_results",
          GCA  = "2.GCA-2746365/GCA_round2_results",
          Sva  = "1.Sva-25/S_round2_results",
          SZUA = "4.SZUA-186/SZU_round2_results",
          JAB  = "3.JABDPF01/JAB_round2_results")

all_tab <- list()
pl <- lapply(names(dirs), function(g) {
  f <- Sys.glob(file.path(base, dirs[[g]], "09_mcmctree",
                          "branch_rates_tmp.csv"))[1]
  d <- read.csv(f)
  
  ## Root branch = the branch with the longest duration, marked with a hollow triangle
  d$is_root <- d$time_myr == max(d$time_myr)
  
  ## ---------- Spearman correlation (for trend description only; do not report lm p-values) ----------
  sp <- suppressWarnings(cor.test(d$time_myr, d$rate, method = "spearman"))
  
  ## ---------- Branch-rate table ----------
  tab <- data.frame(
    genus            = g,
    parent_node      = d$parent,
    child_node       = d$child,
    duration_Myr     = d$time_myr,
    subst            = d$subst,
    rate_sub_per_Myr = d$rate,
    is_root_branch   = d$is_root)
  all_tab[[g]] <<- tab[order(-tab$duration_Myr), ]
  cat(g, ": Spearman rho =", sprintf("%.2f", sp$estimate),
      "(p =", format.pval(sp$p.value, digits = 2), "), n =", nrow(d), "\n")
  
  ggplot(d, aes(time_myr, rate)) +
    geom_smooth(method = "lm", se = TRUE, color = "#E64B35",
                linewidth = 0.5, alpha = 0.15) +
    geom_point(aes(shape = is_root), size = 2, alpha = 0.75,
               color = "#3C5488") +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 2), guide = "none") +
    annotate("text", x = max(d$time_myr) * 0.65, y = max(d$rate) * 0.92,
             label = sprintf("rho[s] == %.2f", sp$estimate),
             parse = TRUE, size = 3, hjust = 0) +
    labs(x = "Branch duration (Myr)", y = "Substitution rate (subst/Myr)",
         title = g) +
    theme_bw(base_size = 10)
})
names(pl) <- names(dirs)
## Export the combined branch-rate table for all genera
bind_rows(all_tab) %>%
  write.csv(file.path(outdir, "branch_rates_all_genera.csv"), row.names = FALSE)

for (g in names(dirs)) saveRDS(pl[[g]],
                               file.path(outdir, paste0("plotobj_rate_", g, ".rds")))

## Combined figure output
p_all <- wrap_plots(pl, nrow = 1)
print(p_all)
ggsave(file.path(outdir, "fig_rate_vs_time.pdf"), p_all,
       width = 16, height = 4)
