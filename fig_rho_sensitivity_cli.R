#!/usr/bin/env Rscript
# fig_rho_sensitivity_cli.R — 参数化单目录版（移植自 5.fig_rho_sensitivity.R）
# 每属一张：节点年龄在不同 rho 下的后验均值 ± 95% HPD + 节点年代汇总表（Ma，含各 rho 间极差）
# 依赖：ggplot2（dplyr/tidyr 逻辑已用 base R 复刻，列序与原版一致）
#
# 用法：
#   Rscript fig_rho_sensitivity_cli.R --results <*_round2_results 目录> \
#       [--genus <属名标签，默认取 results 目录名>] \
#       [--outdir <输出目录，默认 <results>/90_analysis/rho_sensitivity>] \
#       [--rhos "0.01,0.05,0.1,0.3"] [--width 8] [--height <自动>]
suppressMessages(library(ggplot2))

## ---------- 字节级 UTF-8 CSV 写出（对 locale 免疫，语义与 write.csv 一致） ----------
csv_field <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  paste0('"', gsub('"', '""', x), '"')
}
write_csv_utf8 <- function(tab, path) {
  header <- paste0(csv_field(names(tab)), collapse = ",")
  body <- vapply(seq_len(nrow(tab)), function(i)
    paste0(csv_field(lapply(tab, function(col) col[i])), collapse = ","), "")
  txt <- paste0(c(header, body), collapse = "\n")
  writeBin(charToRaw(paste0(txt, "\n")), path)
}

## ---------- 参数解析 ----------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (!is.na(i) && i < length(args)) return(args[i + 1])
  m <- args[grepl(paste0("^", flag, "="), args)]
  if (length(m)) return(sub(paste0("^", flag, "="), "", m[1]))
  default
}
OPT <- list(
  results = get_arg("--results"),
  genus   = get_arg("--genus"),
  outdir  = get_arg("--outdir"),
  rhos    = get_arg("--rhos", "0.01,0.05,0.1,0.3"),
  width   = as.numeric(get_arg("--width", "8")),
  height  = as.numeric(get_arg("--height", NA))
)
if (is.null(OPT$results) || !dir.exists(OPT$results)) {
  stop("需要 --results 指向流水线 results 目录（含 09_mcmctree/sensitivity/sensitivity_wide.csv）")
}
if (is.null(OPT$genus)) OPT$genus <- basename(normalizePath(OPT$results))
outdir <- if (is.null(OPT$outdir)) file.path(OPT$results, "90_analysis", "rho_sensitivity") else OPT$outdir
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
rhos <- strsplit(OPT$rhos, ",\\s*")[[1]]

## ---------- 读入宽表 ----------
f <- Sys.glob(file.path(OPT$results, "09_mcmctree", "sensitivity", "sensitivity_wide.csv"))[1]
if (is.na(f)) stop("sensitivity_wide.csv 不存在于 ", file.path(OPT$results, "09_mcmctree", "sensitivity"))

w <- read.csv(f, check.names = FALSE)
miss <- unlist(lapply(rhos, function(r) c(paste0("Mean_", r), paste0("Lower95HPD_", r), paste0("Upper95HPD_", r))))
miss <- miss[!miss %in% names(w)]
if (length(miss)) stop("宽表缺少列：", paste(miss, collapse = ", "))

## ---------- 宽表 → 长表（×100 换算成 Ma） ----------
long <- do.call(rbind, lapply(rhos, function(r) {
  data.frame(Node = w$Node, rho = r,
             Mean = w[[paste0("Mean_", r)]] * 100,
             Low  = w[[paste0("Lower95HPD_", r)]] * 100,
             Up   = w[[paste0("Upper95HPD_", r)]] * 100)
}))
long$Node <- factor(long$Node, levels = rev(unique(long$Node)))

## ---------- 节点年代汇总表（base R 复刻 pivot_wider + mutate，列序一致） ----------
tab <- data.frame(Node = w$Node, stringsAsFactors = FALSE)
for (r in rhos) {
  tab[[paste0("Mean_rho", r)]] <- w[[paste0("Mean_", r)]] * 100
}
for (r in rhos) {
  tab[[paste0("Low_rho", r)]] <- w[[paste0("Lower95HPD_", r)]] * 100
}
for (r in rhos) {
  tab[[paste0("Up_rho", r)]] <- w[[paste0("Upper95HPD_", r)]] * 100
}
mm <- as.matrix(tab[, grep("^Mean_rho", names(tab), value = TRUE), drop = FALSE])
lm_ <- as.matrix(tab[, grep("^Low_rho", names(tab), value = TRUE), drop = FALSE])
um <- as.matrix(tab[, grep("^Up_rho", names(tab), value = TRUE), drop = FALSE])
tab$mean_range_Ma   <- apply(mm, 1, max) - apply(mm, 1, min)
tab$mean_range_pct  <- tab$mean_range_Ma / apply(mm, 1, median)
tab$CI_width_min_Ma <- apply(um, 1, median) - apply(lm_, 1, median)
tab <- tab[order(as.numeric(sub("\\D+", "", tab$Node))), ]
out_csv <- file.path(outdir, paste0("node_age_summary_", OPT$genus, ".csv"))
write_csv_utf8(tab, out_csv)
message(OPT$genus, ": 节点年代汇总表已输出，", "rho 间均值极差中位数 = ",
        round(median(tab$mean_range_Ma), 1), " Ma")

## ---------- 图（点与误差棒统一 dodge） ----------
pos <- position_dodge(width = 0.6)
p <- ggplot(long, aes(Mean, Node, color = rho)) +
  geom_errorbarh(aes(xmin = Low, xmax = Up), height = 0.25,
                 alpha = 0.6, position = pos, linewidth = 0.3) +
  geom_point(size = 1.6, position = pos) +
  labs(x = "Node age (Ma)", y = NULL,
       title = paste(OPT$genus, "- sensitivity to rho (proportion of neutral sites)"),
       color = expression(rho)) +
  theme_bw(base_size = 10)
saveRDS(p, file.path(outdir, paste0("plotobj_sens_", OPT$genus, ".rds")))
h <- if (is.na(OPT$height)) max(4, 0.25 * length(unique(long$Node))) else OPT$height
ggsave(file.path(outdir, paste0("fig_rho_sens_", OPT$genus, ".pdf")),
       p, width = OPT$width, height = h)
if (get_arg("--png", "1") == "1")
  ggsave(file.path(outdir, paste0("fig_rho_sens_", OPT$genus, ".png")),
         p, width = OPT$width, height = h, dpi = 150)
message("OK: fig_rho_sens_", OPT$genus, ".pdf / node_age_summary_", OPT$genus, ".csv -> ", outdir)
