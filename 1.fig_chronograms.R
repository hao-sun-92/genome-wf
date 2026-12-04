#!/usr/bin/env Rscript
# fig_chronograms.R (v7) — 五属 MCMCtree 定年树拼板
# · 面板标题 = 属名全称
# · 时间轴：树上方手动比例尺（只在 0→root_age 范围内，不侵入 tip 标签区），单位 (Ma) 只标一次
# · tip 标签：属名 + 种加词/sp编号 + Revised strain ID，MAG 加粗 + " *"
suppressMessages({library(ggtree); library(ggplot2); library(patchwork); library(ape)})

base   <- "E:/Linux_wf/1.2026"
dirs   <- c(Photobacterium = "0.Photobacterium/P_round2_results",   # ← 键 = 属名全称
            `GCA-2746365`  = "2.GCA-2746365/GCA_round2_results",
            `Sva-25`       = "1.Sva-25/S_round2_results",
            `SZUA-186`     = "4.SZUA-186/SZU_round2_results",
            JABDPF01       = "3.JABDPF01/JAB_round2_results")
OUTDIR <- "E:/Linux_wf/1.2026/mcmctree_cafe_BAMM"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

## ---------- metadata（与 genus_tree.R 同源） ----------
meta <- read.delim(file.path(base, "metadata.tsv"), stringsAsFactors = FALSE,
                   check.names = FALSE, quote = "\"")
names(meta)[names(meta) == "Species name"]      <- "Species_name"
names(meta)[names(meta) == "Revised strain ID"] <- "Revised_strain_ID"
names(meta)[names(meta) == "Env class"]         <- "Env_class"

make_figlabel <- function(df) {
  sp <- sub("^\\S+\\s+", "", df$Species_name)
  paste0(df$Genus, " ", sp, " ", df$Revised_strain_ID)
}

## ---------- 自动拟合 xlim（移植自 genus_tree.R） ----------
fit_xlim_t <- function(p, labels, geom_size = 2.4, panel_width = 4, extra = 0.04) {
  d  <- max(p$data$x, na.rm = TRUE)
  pt <- geom_size * 2.845
  grDevices::pdf(NULL, width = panel_width, height = 8, pointsize = 12)
  w_in <- max(graphics::strwidth(labels, units = "inches", cex = pt / 12))
  grDevices::dev.off()
  panel_in <- panel_width - 0.35
  d / (1 - min(w_in / panel_in, 0.9)) + d * extra
}

## ---------- MCMCtree FigTree.tre 解析 ----------
read_mcmctree_fig <- function(f) {
  txt <- paste(readLines(f, warn = FALSE), collapse = "")
  i1 <- regexpr("\\(", txt); t1 <- substr(txt, i1, nchar(txt))
  i2 <- regexpr(";", t1);    s  <- gsub("[[:space:]]", "", substr(t1, 1, i2))
  blocks <- regmatches(s, gregexpr("\\[&[^\\]]*\\]", s, perl = TRUE))[[1]]
  stopifnot(length(blocks) > 0)
  info <- lapply(blocks, function(b) {
    lo <- hi <- hgt <- NA_real_
    m <- regmatches(b, regexpr("95%HPD=\\{([-0-9.eE+]+),([-0-9.eE+]+)\\}", b))
    if (length(m) == 1) {
      lo <- as.numeric(sub(".*\\{([-0-9.eE+]+),.*",  "\\1", m))
      hi <- as.numeric(sub(".*,([-0-9.eE+]+)\\}\\]?$", "\\1", m))
    }
    h <- regmatches(b, regexpr("height=([-0-9.eE+]+)", b))
    if (length(h) == 1) hgt <- as.numeric(sub("height=", "", h))
    age <- if (!is.na(hgt)) hgt else if (!is.na(lo)) (lo + hi) / 2 else NA_real_
    list(age = age, lo = lo, hi = hi)
  })
  for (k in seq_along(blocks)) s <- sub("\\[&[^\\]]*\\]", paste0("HPD", k), s, perl = TRUE)
  tr <- read.tree(text = s); if (!inherits(tr, "phylo")) tr <- tr[[1]]
  nt <- Ntip(tr)
  nl <- if (is.null(tr$node.label)) rep(NA_character_, tr$Nnode) else tr$node.label
  age <- c(rep(0, nt), rep(NA_real_, tr$Nnode))
  hpd_lo <- rep(NA_real_, nt + tr$Nnode); hpd_hi <- hpd_lo
  for (i in seq_len(tr$Nnode)) {
    lab <- nl[i]
    if (!is.na(lab) && grepl("^HPD", lab)) {
      k <- as.integer(sub("^HPD", "", lab)); nid <- nt + i
      age[nid]    <- info[[k]]$age * 100
      hpd_lo[nid] <- info[[k]]$lo  * 100
      hpd_hi[nid] <- info[[k]]$hi  * 100
    }
  }
  root_age <- max(age, na.rm = TRUE)
  tr$edge.length <- pmax(age[tr$edge[, 1]] - age[tr$edge[, 2]], 1e-6)
  hpd <- data.frame(node = which(!is.na(hpd_lo)),
                    hpd_lo = hpd_lo[!is.na(hpd_lo)],
                    hpd_hi = hpd_hi[!is.na(hpd_hi)])
  list(tree = tr, hpd = hpd, root_age = root_age)
}

## ---------- 逐属作图 ----------
fig_w <- 20; panel_w <- fig_w / 5
plts <- list(); ntip_max <- 0

for (g in names(dirs)) {
  f   <- Sys.glob(file.path(base, dirs[[g]], "09_mcmctree", "FigTree.tre"))[1]
  obj <- read_mcmctree_fig(f)
  tr  <- obj$tree
  nt  <- Ntip(tr)
  cat(sprintf("  %-15s tips=%2d  HPD节点=%2d  根龄≈%.1f Ma\n",
              g, nt, nrow(obj$hpd), obj$root_age))
  ntip_max <- max(ntip_max, nt)
  
  ## metadata 匹配
  sub_meta <- meta[match(tr$tip.label, meta$Abbreviation), ]
  stopifnot(!any(is.na(sub_meta$Abbreviation)))
  sub_meta <- sub_meta[, c("Abbreviation", setdiff(names(sub_meta), "Abbreviation"))]
  sub_meta$FigLabel <- make_figlabel(sub_meta)
  stopifnot(!any(duplicated(sub_meta$FigLabel)))
  sub_meta$is_mag <- sub_meta$Group == "seagrass MAG"
  
  p <- ggtree(tr, size = 0.6, ladderize = FALSE) %<+% sub_meta
  
  ## HPD 条 → 树坐标系（节点画在 x = root_age − age）
  idx <- match(p$data$node, obj$hpd$node)
  p$data$hpd_xmin <- obj$root_age - obj$hpd$hpd_hi[idx]
  p$data$hpd_xmax <- obj$root_age - obj$hpd$hpd_lo[idx]
  
  labs_all <- ifelse(sub_meta$is_mag, paste0(sub_meta$FigLabel, " *"), sub_meta$FigLabel)
  xlim_end <- fit_xlim_t(p, labs_all, geom_size = 2.4, panel_width = panel_w)
  
  ## ---------- 时间比例尺（底部；y 范围按比例锁定，五面板位置一致） ----------
  tb <- scales::pretty_breaks(n = 4)(c(0, obj$root_age))
  tb <- tb[tb >= 0 & tb <= obj$root_age]
  y_span <- nt + 6                                   # 统一的 y 坐标预算
  by_y   <- -y_span * 0.025                          # 比例尺：树底下方 4.5% 处
  tick_h <- y_span * 0.005
  lab_hj <- rep(0.5, length(tb))
  lab_hj[1] <- 0; lab_hj[length(lab_hj)] <- 1
  
  p <- p +
    geom_errorbarh(aes(xmin = hpd_xmin, xmax = hpd_xmax), height = 0,
                   color = "darkblue", linewidth = 1.1, alpha = 0.6, na.rm = TRUE) +
    geom_tiplab(aes(label = ifelse(is_mag, paste0(FigLabel, " *"), FigLabel),
                    fontface = ifelse(is_mag, "bold", "italic")),
                size = 2.4, align = TRUE, linesize = 0.15,
                offset = obj$root_age * 0.006) +
    ## 比例尺主干：x=0(根/最老) → x=root_age(现在)，与树左右边缘严格对齐
    annotate("segment", x = 0, xend = obj$root_age, y = by_y, yend = by_y,
             linewidth = 0.4, color = "black") +
    annotate("segment", x = tb, xend = tb, y = by_y, yend = by_y + tick_h,
             linewidth = 0.4, color = "black") +
    annotate("text", x = tb, y = by_y - tick_h * 3,
             label = as.character(round(obj$root_age - tb)),
             hjust = lab_hj, size = 2.2, color = "black") +
    annotate("text", x = obj$root_age + obj$root_age * 0.01, y = by_y - tick_h * 3,
             label = "(Ma)", hjust = 0, size = 2.4, color = "black") +
    scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "black"),
                       guide = "none") +
    scale_x_continuous(limits = c(0, xlim_end), expand = c(0, 0)) +
    ## ★ 关键：y 范围锁定为固定比例，比例尺位置不再随 tip 数漂移
    scale_y_continuous(limits = c(by_y - tick_h * 9, nt + 2), expand = c(0, 0)) +
    theme_tree() +
    ggtitle(g)
  
  ## 海草 MAG 的 MRCA 红菱形
  mag_tips <- tr$tip.label[sub_meta$is_mag]
  plts[[g]] <- p
}

wrap_plots(plts, nrow = 1) + plot_annotation(tag_levels = "A")
fig_h <- max(4.5, ntip_max * 0.28) + 1.2
ggsave(file.path(OUTDIR, "fig_chronograms.pdf"),
       width = fig_w, height = fig_h, limitsize = FALSE)
message("✔ fig_chronograms.pdf 已保存至 ", OUTDIR)
