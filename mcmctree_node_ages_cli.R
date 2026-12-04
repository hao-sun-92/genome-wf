#!/usr/bin/env Rscript
# ============================================================================
# mcmctree_node_ages_cli.R — 单结果目录参数化版节点年龄附表生成器
#
# 源自 mcmctree_table_node_ages.R（多属项目版），计算口径逐字保留：
#   · 年龄    = mcmc.txt 各 t_ 列的后验均值
#   · 95%HPD  = mcmc.txt 各 t_ 列的最短区间 HPD（非等尾分位数）
#   · FigTree.tre 仅用于拓扑 + 95%HPD 锚点；其 height= 字段不可信，禁止使用
#   · 节点→mcmc.txt 列映射：最短区间 HPD 配对（max|ΔHPD| ≤ 0.2 Ma）
#
# 用法：
#   Rscript mcmctree_node_ages_cli.R --results <genome_wf结果目录> [选项]
#   Rscript mcmctree_node_ages_cli.R --help
#
# 选项：
#   --results DIR     必填，genome_wf 结果目录（内含 09_mcmctree/FigTree.tre 与 mcmc.txt）
#   --meta FILE       可选，metadata.tsv（需含 Abbreviation / Species name /
#                     Revised strain ID / Group 列；提供后输出 FigLabel 并标记 MAG）
#   --outgroup REGEX  可选，外群 FigLabel 正则（如 "^Pseudomonas |^Vibrio "）；
#                     提供后输出 genus crown / genus stem 标记
#   --project NAME    可选，Genus 列取值（默认取 results 目录名）
#   --outdir DIR      可选，输出目录（默认 <results>/90_analysis）
#
# 依赖：R (>= 4.0) + ape
# ============================================================================
suppressMessages({library(ape)})

## ---- 参数解析 ----
parse_args <- function(argv) {
  out <- list(results = NULL, meta = "", outgroup = "", project = "", outdir = "")
  i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (a %in% c("-h", "--help")) {
      cat(readLines(self_file())[grep("^#", readLines(self_file()))], sep = "\n")
      quit(status = 0)
    } else if (a == "--results")   { out$results <- argv[i + 1]; i <- i + 2
    } else if (a == "--meta")      { out$meta <- argv[i + 1]; i <- i + 2
    } else if (a == "--outgroup")  { out$outgroup <- argv[i + 1]; i <- i + 2
    } else if (a == "--project")   { out$project <- argv[i + 1]; i <- i + 2
    } else if (a == "--outdir")    { out$outdir <- argv[i + 1]; i <- i + 2
    } else { cat("未知参数:", a, "\n"); quit(status = 1) }
  }
  if (is.null(out$results) || !dir.exists(out$results)) {
    cat("错误: --results 必须为已存在的目录\n"); quit(status = 1)
  }
  out$results <- normalizePath(out$results, winslash = "/")
  if (nzchar(out$meta) && !file.exists(out$meta)) {
    cat("错误: --meta 文件不存在:", out$meta, "\n"); quit(status = 1)
  }
  if (!nzchar(out$project)) out$project <- basename(out$results)
  if (!nzchar(out$outdir)) out$outdir <- file.path(out$results, "90_analysis")
  out
}
self_file <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", a, value = TRUE)
  if (length(fa)) sub("^--file=", "", fa[1]) else "mcmctree_node_ages_cli.R"
}
OPT <- parse_args(commandArgs(trailingOnly = TRUE))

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

## ---- 最短区间 HPD（与 MCMCtree/FigTree 同口径） ----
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
  if (!all(used_r)) stop("存在未分配节点——请检查 FigTree.tre 与 mcmc.txt 是否同源")
  cat(sprintf("    最短HPD配对完成：max|ΔHPD|=%.2f Ma\n",
              max(D[cbind(seq_len(n), col_of)])))
  col_of
}

## ---- 字节级 UTF-8 CSV 写出（免疫 Windows locale 转码损坏） ----
## 背景：部分 Windows R 配置下 write.csv/writeLines 会对非 ASCII 字符做
## 7 位截断或 <U+XXXX> 替换；charToRaw + writeBin 可保证逐字节输出。
csv_field <- function(x) {
  x <- as.character(x)   # 不做 trim：保留 metadata 标签中的原有空格（与原脚本输出一致）
  x[is.na(x)] <- ""
  paste0('"', gsub('"', '""', x), '"')
}
write_csv_utf8 <- function(tab, path) {
  # 按列转换（与 write.csv 的 as.character 数值格式一致：107 而非 107.0）
  cols <- lapply(tab, function(col) {
    if (is.numeric(col)) trimws(as.character(col)) else as.character(col)
  })
  header <- paste0(csv_field(names(tab)), collapse = ",")
  rows <- do.call(paste, c(lapply(cols, csv_field), sep = ","))
  txt <- paste0(c(header, rows), collapse = "\n")
  writeBin(charToRaw(paste0(txt, "\n")), path)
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
  more <- if (length(tips) > n_rep) paste0(" \u2026 (+", length(tips) - n_rep, ")") else ""
  paste0("clade (n=", length(tips), "): ",
         paste0(lab_map[reps], collapse = " + "), more)
}

## ---- 主流程（单结果目录） ----
g       <- OPT$project
f_tre   <- file.path(OPT$results, "09_mcmctree", "FigTree.tre")
f_mcmc  <- file.path(OPT$results, "09_mcmctree", "mcmc.txt")
for (f in c(f_tre, f_mcmc)) {
  if (!file.exists(f)) { cat("错误: 缺少文件", f, "\n"); quit(status = 1) }
}
dir.create(OPT$outdir, showWarnings = FALSE, recursive = TRUE)

## 元数据（可选）：提供且列齐全则构建 FigLabel / MAG 集合
has_meta <- nzchar(OPT$meta)
if (has_meta) {
  meta <- read.delim(OPT$meta, stringsAsFactors = FALSE, check.names = FALSE, quote = "\"")
  names(meta)[names(meta) == "Species name"]      <- "Species_name"
  names(meta)[names(meta) == "Revised strain ID"] <- "Revised_strain_ID"
  need_cols <- c("Abbreviation", "Species_name", "Revised_strain_ID", "Group")
  if (!all(need_cols %in% names(meta))) {
    cat("警告: metadata 缺少列（", paste(setdiff(need_cols, names(meta)), collapse = ", "),
        "），改用 tip 原名且不标记 MAG\n")
    has_meta <- FALSE
  }
}

obj <- read_mcmctree_fig(f_tre); tr <- obj$tree; nt <- Ntip(tr)
mcm <- read_mcmc(f_mcmc)

nd_ids  <- nt + seq_len(tr$Nnode)
col_of  <- map_nodes_to_cols(obj$hpd_lo[nd_ids], obj$hpd_hi[nd_ids], mcm)
mean_ma <- colMeans(mcm)[col_of] * 100   # 年龄 = 后验均值

cat(sprintf("  %-15s tips=%2d  内部节点=%d\n", g, nt, tr$Nnode))

if (has_meta) {
  sub_meta <- meta[match(tr$tip.label, meta$Abbreviation), ]
  if (any(is.na(sub_meta$Abbreviation))) {
    bad <- tr$tip.label[is.na(sub_meta$Abbreviation)]
    cat("警告: 以下 tip 在 metadata 中无 Abbreviation 匹配，改用 tip 原名:",
        paste(bad, collapse = ", "), "\n")
    has_meta <- FALSE
  }
}
if (has_meta) {
  sub_meta <- sub_meta[, c("Abbreviation", setdiff(names(sub_meta), "Abbreviation"))]
  sp <- sub("^\\S+\\s+", "", sub_meta$Species_name)
  sub_meta$FigLabel <- paste0(sub_meta$Genus, " ", sp, " ", sub_meta$Revised_strain_ID)
  lab_map <- setNames(sub_meta$FigLabel, tr$tip.label)
  mag_set <- tr$tip.label[sub_meta$Group == "seagrass MAG"]
} else {
  lab_map <- setNames(tr$tip.label, tr$tip.label)
  mag_set <- character(0)
}

## crown / stem 标记（仅当提供外群正则时计算）
kids     <- split(tr$edge[, 2], tr$edge[, 1])
root     <- nt + 1L
crown_nd <- NA_integer_; stem_nd <- NA_integer_
if (nzchar(OPT$outgroup)) {
  ingroup  <- tr$tip.label[!grepl(OPT$outgroup, lab_map[tr$tip.label])]
  if (length(ingroup) >= 2) {
    crown_nd <- getMRCA(tr, ingroup)
    stem_nd  <- tr$edge[which(tr$edge[, 2] == crown_nd), 1]
    ## crown 即根节点时无父边，结果为长度 0 向量，统一归为 NA
    if (length(stem_nd) == 0) stem_nd <- NA_integer_
  } else {
    cat("警告: 外群正则过滤后 ingroup < 2，跳过 crown/stem 标记\n")
  }
}

out <- list()
for (nd in nd_ids) {
  ch <- kids[[as.character(nd)]]
  d1 <- clade_desc(tr, ch[1], lab_map)
  d2 <- clade_desc(tr, ch[2], lab_map)
  ct <- tips_in_clade(tr, nd)
  n_mag <- sum(ct %in% mag_set)
  flag <- character(0)
  if (nd == root)     flag <- c(flag, "root (incl. outgroups)")
  if (!is.na(crown_nd) && nd == crown_nd) flag <- c(flag, "genus crown")
  if (!is.na(stem_nd)  && nd == stem_nd)  flag <- c(flag, "genus stem (divergence from closest outgroup genus)")
  if (n_mag > 0 && nd != root)
    flag <- c(flag, paste0("contains seagrass MAGs (n=", n_mag, ")"))
  hp <- hpd_short(mcm[, col_of[nd - nt]]) * 100
  out[[length(out) + 1]] <- data.frame(
    Genus = g, Node = nd,
    `Diverging lineages` = paste0(d1, "  vs  ", d2),
    `Age (Ma)` = round(mean_ma[nd - nt], 1),
    `95% HPD`  = paste0(round(hp[1], 1), "\u2013", round(hp[2], 1)),
    Flags = paste(flag, collapse = "; "),
    check.names = FALSE, stringsAsFactors = FALSE)
}

tab <- do.call(rbind, out)
tab <- tab[order(-tab[["Age (Ma)"]]), ]
rownames(tab) <- NULL
out_csv <- file.path(OPT$outdir, "node_ages.csv")
write_csv_utf8(tab, out_csv)
message("OK: output ", nrow(tab), " rows -> ", out_csv)
