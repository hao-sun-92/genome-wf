#!/usr/bin/env Rscript
# extract_node_ages.R — 附表最终版
# 权威口径（已经诊断验证，与 Table 1 逐字一致）：
#   · 年龄  = mcmc.txt 各 t_ 列的后验均值
#   · 95%HPD = mcmc.txt 各 t_ 列的最短区间 HPD（非等尾分位数！）
#   · FigTree.tre 仅用于：拓扑 + 95%HPD 锚点；其 height= 字段不可信，禁止使用
#   · 节点→mcmc.txt 列映射：最短区间 HPD 配对（max|ΔHPD| ≤ 0.2 Ma）
suppressMessages({library(ape)})

base   <- "E:/Linux_wf/1.2026"
dirs   <- c(Photobacterium = "0.Photobacterium/P_round2_results",
            `GCA-2746365`  = "2.GCA-2746365/GCA_round2_results",
            `Sva-25`       = "1.Sva-25/S_round2_results",
            `SZUA-186`     = "4.SZUA-186/SZU_round2_results",
            JABDPF01       = "3.JABDPF01/JAB_round2_results")
OUTDIR <- "E:/Linux_wf/1.2026/mcmctree_cafe_BAMM"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

outgroup_pat <- c(Photobacterium = "^Shewanella |^Vibrio ",
                  `GCA-2746365`  = "^Pseudomonas |^Allochromatium |^Marichromatium |^CBDULX01 ",
                  `Sva-25`       = "^Pseudomonas |^Allochromatium |^Marichromatium |^Sedimenticola ",
                  `SZUA-186`     = "^Pseudomonas |^Allochromatium |^Marichromatium |^CAMYJZ01 ",
                  JABDPF01       = "^Pseudomonas |^Allochromatium |^Marichromatium |^Elongatibacter ")

meta <- read.delim(file.path(base, "metadata.tsv"), stringsAsFactors = FALSE,
                   check.names = FALSE, quote = "\"")
names(meta)[names(meta) == "Species name"]      <- "Species_name"
names(meta)[names(meta) == "Revised strain ID"] <- "Revised_strain_ID"
make_figlabel <- function(df) {
  sp <- sub("^\\S+\\s+", "", df$Species_name)
  paste0(df$Genus, " ", sp, " ", df$Revised_strain_ID)
}

## ---- FigTree.tre 解析：拓扑 + 各内部节点 95%HPD（height 弃用） ----
read_mcmctree_fig <- function(f) {
  txt <- paste(readLines(f, warn = FALSE), collapse = "")
  i1 <- regexpr("\\(", txt); t1 <- substr(txt, i1, nchar(txt))
  i2 <- regexpr(";", t1);    s  <- gsub("[[:space:]]", "", substr(t1, 1, i2))
  blocks <- regmatches(s, gregexpr("\\[&[^\\]]*\\]", s, perl = TRUE))[[1]]
  stopifnot(length(blocks) > 0)
  info <- lapply(blocks, function(b) {
    lo <- hi <- NA_real_
    m <- regmatches(b, regexpr("95%HPD=\\{([-0-9.eE+]+),([-0-9.eE+]+)\\}", b))
    if (length(m) == 1) {
      lo <- as.numeric(sub(".*\\{([-0-9.eE+]+),.*",  "\\1", m))
      hi <- as.numeric(sub(".*,([-0-9.eE+]+)\\}\\]?$", "\\1", m))
    }
    list(lo = lo, hi = hi)
  })
  for (k in seq_along(blocks)) s <- sub("\\[&[^\\]]*\\]", paste0("HPD", k), s, perl = TRUE)
  tr <- read.tree(text = s); if (!inherits(tr, "phylo")) tr <- tr[[1]]
  nt <- Ntip(tr)
  nl <- if (is.null(tr$node.label)) rep(NA_character_, tr$Nnode) else tr$node.label
  hpd_lo <- rep(NA_real_, nt + tr$Nnode); hpd_hi <- hpd_lo
  for (i in seq_len(tr$Nnode)) {
    lab <- nl[i]
    if (!is.na(lab) && grepl("^HPD", lab)) {
      k <- as.integer(sub("^HPD", "", lab)); nid <- nt + i
      hpd_lo[nid] <- info[[k]]$lo * 100
      hpd_hi[nid] <- info[[k]]$hi * 100
    }
  }
  list(tree = tr, hpd_lo = hpd_lo, hpd_hi = hpd_hi)
}

## ---- mcmc.txt：全部 t_ 列（单位 100 Myr） ----
read_mcmc <- function(f) {
  x <- read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
  tc <- grep("^t_", names(x))
  stopifnot(length(tc) > 0)
  x[, tc, drop = FALSE]
}

## ---- 最短区间 HPD（与 MCMCtree/FigTree 同口径；已验证与 Table 1 逐字一致） ----
hpd_short <- function(x, p = 0.95) {
  x <- sort(x); n <- length(x); k <- floor(n * p)
  i <- which.min(x[(k + 1):n] - x[1:(n - k)])
  c(x[i], x[i + k])
}

## ---- 节点→列 映射：最短区间 HPD 配对 ----
map_nodes_to_cols <- function(fig_lo, fig_hi, mcm, tol = 0.2) {
  q <- lapply(seq_len(ncol(mcm)), function(j) hpd_short(mcm[, j]) * 100)
  qlo <- sapply(q, `[`, 1); qhi <- sapply(q, `[`, 2)
  n   <- length(fig_lo)
  stopifnot(length(qlo) == n)
  D     <- pmax(abs(outer(fig_lo, qlo, "-")), abs(outer(fig_hi, qhi, "-")))
  pairs <- which(D <= tol, arr.ind = TRUE)
  if (nrow(pairs) < n) {
    worst <- apply(D, 1, min)
    stop("仅 ", nrow(pairs), "/", n, " 个节点能在 ±", tol,
         " Ma 内按最短HPD配对；残差(Ma)：\n",
         paste(sprintf("  node[%d] %.2f", which(worst > tol), worst[worst > tol]),
               collapse = "\n"))
  }
  pairs <- pairs[order(D[pairs]), , drop = FALSE]
  col_of <- integer(n); used_r <- logical(n); used_c <- logical(n)
  for (k in seq_len(nrow(pairs))) {
    i <- pairs[k, 1]; j <- pairs[k, 2]
    if (!used_r[i] && !used_c[j]) { col_of[i] <- j; used_r[i] <- TRUE; used_c[j] <- TRUE }
  }
  if (!all(used_r)) stop("存在未分配节点——请把诊断输出发我看")
  cat(sprintf("    最短HPD配对完成：max|ΔHPD|=%.2f Ma\n",
              max(D[cbind(seq_len(n), col_of)])))
  col_of
}

## ---- 拓扑辅助 ----
tips_in_clade <- function(tr, node) {
  ed <- which(tr$edge[, 1] == node)
  if (length(ed) == 0) return(tr$tip.label[node])
  unlist(lapply(ed, function(i) tips_in_clade(tr, tr$edge[i, 2])))
}
clade_desc <- function(tr, node, lab_map, n_rep = 2) {
  tips <- tips_in_clade(tr, node)
  if (length(tips) == 1) return(unname(lab_map[tips]))
  reps <- head(tips, n_rep)
  more <- if (length(tips) > n_rep) paste0(" … (+", length(tips) - n_rep, ")") else ""
  paste0("clade (n=", length(tips), "): ",
         paste0(lab_map[reps], collapse = " + "), more)
}

## ---- 主循环 ----
out <- list()
for (g in names(dirs)) {
  f   <- Sys.glob(file.path(base, dirs[[g]], "09_mcmctree", "FigTree.tre"))[1]
  fm  <- Sys.glob(file.path(base, dirs[[g]], "09_mcmctree", "mcmc.txt"))[1]
  obj <- read_mcmctree_fig(f); tr <- obj$tree; nt <- Ntip(tr)
  mcm <- read_mcmc(fm)
  
  nd_ids  <- nt + seq_len(tr$Nnode)
  col_of  <- map_nodes_to_cols(obj$hpd_lo[nd_ids], obj$hpd_hi[nd_ids], mcm)
  mean_ma <- colMeans(mcm)[col_of] * 100   # ★ 年龄 = 后验均值（与 Table 1 同口径）
  
  cat(sprintf("  %-15s tips=%2d  内部节点=%d\n", g, nt, tr$Nnode))
  
  sub_meta <- meta[match(tr$tip.label, meta$Abbreviation), ]
  stopifnot(!any(is.na(sub_meta$Abbreviation)))
  sub_meta <- sub_meta[, c("Abbreviation", setdiff(names(sub_meta), "Abbreviation"))]
  sub_meta$FigLabel <- make_figlabel(sub_meta)
  sub_meta$is_mag   <- sub_meta$Group == "seagrass MAG"
  lab_map <- setNames(sub_meta$FigLabel, tr$tip.label)
  mag_set <- tr$tip.label[sub_meta$is_mag]
  
  kids     <- split(tr$edge[, 2], tr$edge[, 1])
  root     <- nt + 1L
  ingroup  <- tr$tip.label[!grepl(outgroup_pat[[g]], sub_meta$FigLabel)]
  crown_nd <- getMRCA(tr, ingroup)
  stem_nd  <- tr$edge[which(tr$edge[, 2] == crown_nd), 1]
  
  for (nd in nd_ids) {
    ch <- kids[[as.character(nd)]]
    d1 <- clade_desc(tr, ch[1], lab_map)
    d2 <- clade_desc(tr, ch[2], lab_map)
    ct <- tips_in_clade(tr, nd)
    n_mag <- sum(ct %in% mag_set)
    flag <- character(0)
    if (nd == root)     flag <- c(flag, "root (incl. outgroups)")
    if (nd == crown_nd) flag <- c(flag, "genus crown")
    if (nd == stem_nd)  flag <- c(flag, "genus stem (divergence from closest outgroup genus)")
    if (n_mag > 0 && nd != root)
      flag <- c(flag, paste0("contains seagrass MAGs (n=", n_mag, ")"))
    hp <- hpd_short(mcm[, col_of[nd - nt]]) * 100
    out[[length(out) + 1]] <- data.frame(
      Genus = g, Node = nd,
      `Diverging lineages` = paste0(d1, "  vs  ", d2),
      `Age (Ma)` = round(mean_ma[nd - nt], 1),
      `95% HPD`  = paste0(round(hp[1], 1), "–", round(hp[2], 1)),
      Flags = paste(flag, collapse = "; "),
      check.names = FALSE, stringsAsFactors = FALSE)
  }
  
  hp_cr <- hpd_short(mcm[, col_of[crown_nd - nt]]) * 100
  cat(sprintf("    root=%.1f  stem=%.1f  crown=%.1f (HPD %.1f–%.1f)\n",
              mean_ma[root - nt], mean_ma[stem_nd - nt], mean_ma[crown_nd - nt],
              hp_cr[1], hp_cr[2]))
}

## ---- 汇总输出：属原序 + 属内年龄从老到新 ----
tab <- do.call(rbind, out)
tab <- tab[order(match(tab$Genus, names(dirs)), -tab[["Age (Ma)"]]), ]
rownames(tab) <- NULL
write.csv(tab, file.path(OUTDIR, "node_ages_all.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
message("✔ 已输出 ", nrow(tab), " 行 → ", file.path(OUTDIR, "node_ages_all.csv"))
