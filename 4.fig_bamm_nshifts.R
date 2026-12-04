#!/usr/bin/env Rscript
# fig_bamm_nshifts.R —— BAMM shift 数后验分布 + 诊断表（最终版 v3）
# v2→v3：
#   1. ESS 改用 coda::effectiveSize（BAMMtools 无 effectiveSampleSize 导出，
#      v1/v2 的 ESS 一直是 NA 假通过）
#   2. ess_ok 判据硬性拒绝 NA
#   3. Poisson 先验虚线加 group=1（修复"每组只有一个观测"警告）
#   4. P0/直方图保持 getEventData(burnin=0.25) 管线，与 Table S14 同源
suppressMessages({library(ggplot2); library(patchwork); library(BAMMtools)
  library(ape); library(coda)})

base   <- "E:/Linux_wf/1.2026"
dirs   <- c(Photobacterium = "0.Photobacterium/P_round2_results",
            GCA            = "1.GCA-2746365/GCA_round2_results",
            JAB            = "2.JABDPF01/JAB_round2_results",
            Sva            = "3.Sva-25/S_round2_results",
            SZUA           = "4.SZUA-186/SZU_round2_results")
OUTDIR <- file.path(base, "mcmctree_cafe_BAMM")
PRIOR  <- 1.0        # control 文件里的 poissonRatePrior（请核对实际值）
BURNIN <- 0.25       # 与合并表/正文统一

## ---------- 工具函数：取第一个存在的文件，找不到就报错并列出目录 ----------
first_file <- function(bdd, pats) {
  for (p in pats) {
    hit <- Sys.glob(file.path(bdd, p))
    if (length(hit)) return(hit[1])
  }
  stop("在 ", bdd, " 下找不到以下任一文件:\n  ",
       paste(pats, collapse = "\n  "), "\n目录内容:\n",
       paste("  ", list.files(bdd), collapse = "\n"))
}

## ---------- 1. 逐属：ESS（coda）+ 后验 P(N=0)（getEventData 管线）+ 直方图 ----------
pl <- list(); diag <- list()
for (g in names(dirs)) {
  bdd <- file.path(base, dirs[[g]], "11_bamm")
  
  ## (a) ESS 检查 —— coda::effectiveSize（mcmc_out.txt，burn-in 后）
  f  <- first_file(bdd, c("mcmc_out.txt", "mcmc_out*.txt"))
  m  <- read.csv(f, comment.char = "#")
  nb <- floor(nrow(m) * BURNIN); m <- m[(nb + 1):nrow(m), ]
  e  <- tryCatch(
    data.frame(logLik   = effectiveSize(m$logLik),
               N_shifts = effectiveSize(m$N_shifts)),
    error = function(err) {
      cat("  [ESS失败]", g, ":", conditionMessage(err), "\n"); NULL })
  
  ## (b) P0 + shift 数分布 —— 与 cafe5_bamm_table.R 完全同源（含树文件优先级）
  tf <- c("bamm_tree_with_labels.nwk","bamm_tree_rep.nwk",
          "tree.txt","tree.nwk","tree.newick","tree")
  tf <- tf[file.exists(file.path(bdd, tf))]
  if (!length(tf)) stop("未找到BAMM树文件: ", bdd)
  tr <- read.tree(file.path(bdd, tf[1]))
  ev <- getEventData(tr,
                     eventdata = first_file(bdd, "event_data.txt"),
                     burnin    = BURNIN)
  ns <- sapply(ev$eventData, nrow) - 1        ## 每个后验样本的 shift 数
  P0 <- mean(ns == 0)
  
  cat(g, ": n_samples =", length(ns), ", P0 =", sprintf("%.4f", P0),
      ", ESS_logLik =",
      if (!is.null(e)) sprintf("%.0f", e[["logLik"]])   else "NA",
      ", ESS_Nshifts =",
      if (!is.null(e)) sprintf("%.0f", e[["N_shifts"]]) else "NA", "\n")
  
  diag[[g]] <- data.frame(Genus = g,
                          N_samples   = length(ns),
                          ESS_logLik  = if (!is.null(e)) e[["logLik"]]   else NA,
                          ESS_Nshifts = if (!is.null(e)) e[["N_shifts"]] else NA,
                          P0          = round(P0, 3),
                          N1          = mean(ns == 1),
                          stringsAsFactors = FALSE)
  
  ## (c) 直方图 —— 只用 ev 管线的 ns，与 P0 严格同源
  stopifnot(!anyNA(ns), all(ns >= 0))          ## 数据不干净直接报错，不画脏图
  kmax <- max(ns)
  lv  <- as.character(0:kmax)                  ## 两层数据共用同一套水平
  
  df <- as.data.frame(prop.table(
    table(N_shifts = factor(ns, levels = lv))))
  prior_df <- data.frame(N_shifts = factor(0:kmax, levels = lv),
                         prob = dpois(0:kmax, lambda = PRIOR))
  
  pl[[g]] <- ggplot(df, aes(N_shifts, Freq)) +
    geom_col(fill = "#4393C3", color = "white", width = 0.85) +
    geom_line(data = prior_df,
              aes(x = N_shifts, y = prob, group = 1),
              linetype = "dashed", color = "grey30", linewidth = 0.4,
              inherit.aes = FALSE) +
    scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1.02)) +       ## 五面板 y 轴统一到 100%，跨面板可比
    labs(x = "Number of rate shifts", y = "Posterior proportion", title = g) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank())
}

## ---------- 2. 诊断表：导出 + 验收（硬性拒绝 NA） ----------
diag_tab <- do.call(rbind, diag); print(diag_tab)
write.csv(diag_tab, file.path(OUTDIR, "bamm_diagnostics.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

ess_ok <- !anyNA(diag_tab$ESS_logLik, diag_tab$ESS_Nshifts) &&
  all(diag_tab$ESS_logLik > 200, diag_tab$ESS_Nshifts > 200)
cat("\nESS>200 全部通过:", ess_ok, "\n")
if (!ess_ok) warning("ESS 检查未通过（含 NA 或 ≤200）：BAMM 链可能未收敛，P0 暂勿引用！")

## 验收：P0 应与 Table S14 逐属相等 (0.863/0.748/0.945/0.944/0.834)

## ---------- 3. 合图输出 ----------
fig <- wrap_plots(pl, nrow = 1) + plot_annotation(tag_levels = "A")
saveRDS(fig, file.path(OUTDIR, "plotobj_nshifts.rds"))
ggsave(file.path(OUTDIR, "fig_bamm_nshifts.pdf"), fig, width = 16, height = 3.5)

message("✔ fig_bamm_nshifts.pdf 已输出（P0 与 Table S14 同源，ESS=coda）")
