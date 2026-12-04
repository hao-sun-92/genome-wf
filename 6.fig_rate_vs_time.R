#!/usr/bin/env Rscript
# fig_rate_vs_time.R — 各属分支时长 vs 替代速率
#   + Spearman 相关系数标注 + 根枝标出 + 分支速率表（branch_rates_all_genera.csv）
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
  
  ## 根枝 = 时长最长的分支，用空心三角标出
  d$is_root <- d$time_myr == max(d$time_myr)
  
  ## ---------- Spearman 相关（趋势描述用，勿报 lm p 值）----------
  sp <- suppressWarnings(cor.test(d$time_myr, d$rate, method = "spearman"))
  
  ## ---------- 分支速率表 ----------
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
## 合并导出所有属的分支速率表
bind_rows(all_tab) %>%
  write.csv(file.path(outdir, "branch_rates_all_genera.csv"), row.names = FALSE)

for (g in names(dirs)) saveRDS(pl[[g]],
                               file.path(outdir, paste0("plotobj_rate_", g, ".rds")))

## 合图输出
p_all <- wrap_plots(pl, nrow = 1)
print(p_all)
ggsave(file.path(outdir, "fig_rate_vs_time.pdf"), p_all,
       width = 16, height = 4)
