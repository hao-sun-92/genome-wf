#!/usr/bin/env Rscript
# fig_cafe_sig_heatmap.R — 每属 top 显著家族变化热图
#   + MAG 家族汇总表 + 图中 OG 的完整功能对照表
suppressMessages({library(pheatmap); library(dplyr)})

base      <- "E:/Linux_wf/1.2026"
outdir    <- "E:/Linux_wf/1.2026/mcmctree_cafe_BAMM"
topn_col  <- 30   # 列：除 MAG 外，变化总量最大的分支数
topn_row  <- 50   # 行：展示的家族数
col_thr   <- 3    # 列筛选阈值：分支总变化量 < 此值则剔除（MAG 列除外）
mag_min   <- 2    # MAG 汇总表：|变化| >= 此值的家族入选
lab_len   <- 38   # 热图行名截断长度（表格里始终给完整版）

dirs <- c(Photobacterium = "0.Photobacterium/P_round2_results",
          GCA  = "2.GCA-2746365/GCA_round2_results",
          Sva  = "1.Sva-25/S_round2_results",
          SZUA = "4.SZUA-186/SZU_round2_results",
          JAB  = "3.JABDPF01/JAB_round2_results")

## 海草 MAG 名（按属匹配列名用）
mag_names <- list(Photobacterium = "SA4bin29|SA2bin9",
                  GCA  = "CA1bin6",
                  Sva  = "NA4bin24",
                  SZUA = "NB3bin31",
                  JAB  = "NB1bin22")

## metadata（与 fig_chronograms.R 同源，用于列名补全）
meta <- read.delim(file.path(base, "metadata.tsv"), stringsAsFactors = FALSE,
                   check.names = FALSE, quote = "\"")
names(meta)[names(meta) == "Species name"] <- "Species_name"
names(meta)[names(meta) == "Revised strain ID"] <- "Revised_strain_ID"
meta$FigLabel <- paste0(meta$Genus, " ",
                        sub("^\\S+\\s+", "", meta$Species_name), " ",
                        meta$Revised_strain_ID)

## ---------- eggNOG / Orthogroups 辅助函数 ----------
read_emapper <- function(f) {
  ln  <- readLines(f, warn = FALSE)
  ln  <- ln[!startsWith(ln, "##")]
  hdr <- sub("^#", "", ln[startsWith(ln, "#")][1])
  txt <- c(hdr, ln[!startsWith(ln, "#")])
  read.delim(textConnection(txt), quote = "", fill = TRUE, stringsAsFactors = FALSE)
}

og2func <- function(orthogroups_file, eggnog_dir) {
  ## OG -> 成员基因（基因是【空格】分隔，token 形如 "P_dams|1"）
  ln    <- readLines(orthogroups_file, warn = FALSE); ln <- ln[nzchar(ln)]
  og    <- sub(":.*", "", ln)
  genes <- strsplit(sub("^[^:]*:\\s*", "", ln), "\\s+")
  
  ## 读 eggNOG；query 已含 "基因组|编号" 前缀，直接与 Orthogroups token 对应
  emfiles <- list.files(eggnog_dir, "\\.emapper\\.annotations$", full.names = TRUE)
  ann <- do.call(rbind, lapply(emfiles, function(f) {
    d <- read_emapper(f)
    colof <- function(cands) {
      hit <- intersect(cands, names(d))
      if (length(hit)) hit[1] else stop("缺列 ", cands[1], " in ", f)
    }
    data.frame(query = as.character(d[[colof(c("query", "query_name"))]]),
               COG   = as.character(d[[colof(c("COG_category", "COGFunDesc"))]]),
               Desc  = as.character(d[[colof(c("Description", "eggNOG_desc"))]]),
               Pref  = as.character(d[[colof(c("Preferred_name", "preferred_name"))]]),
               stringsAsFactors = FALSE)
  }))
  ann$Desc <- ifelse(ann$Desc %in% c("", "-"), NA, ann$Desc)
  ann$Pref <- ifelse(ann$Pref %in% c("", "-"), NA, ann$Pref)
  
  ## token 直接对 query 查表（无需拆前缀）
  toks <- unique(unlist(genes))
  hit  <- toks %in% ann$query
  cat("  基因 token 总数 =", length(toks),
      "| 匹配到 eggNOG =", sum(hit), sprintf("(%.0f%%)\n", 100 * mean(hit)))
  if (mean(hit) < 0.5)
    warning("eggNOG 匹配率低，示例未匹配 token: ", paste(head(toks[!hit]), collapse = ", "))
  
  tok2pref <- setNames(ann$Pref, ann$query)
  tok2desc <- setNames(ann$Desc, ann$query)
  tok2cog  <- setNames(ann$COG,  ann$query)
  
  ## 每个 OG 多数投票选代表功能
  out <- do.call(rbind, lapply(seq_along(og), function(i) {
    tk <- genes[[i]]
    d  <- na.omit(tok2desc[tk]); p <- na.omit(tok2pref[tk]); c_ <- na.omit(tok2cog[tk])
    desc <- if (length(d))  names(sort(table(d),  decreasing = TRUE))[1] else NA
    pref <- if (length(p))  names(sort(table(p),  decreasing = TRUE))[1] else NA
    cog  <- if (length(c_)) substr(names(sort(table(c_), decreasing = TRUE))[1], 1, 1) else NA
    data.frame(FamilyID = og[i], Pref = pref, Desc = desc, COG = cog,
               stringsAsFactors = FALSE)
  }))
  rownames(out) <- out$FamilyID
  out
}

cog_colors <- c("J"="#E41A1C","K"="#FF7F00","L"="#FFD700","G"="#4DAF4A","E"="#00CED1",
                "F"="#377EB8","H"="#00008B","I"="#984EA3","P"="#F781BF","Q"="#A65628",
                "C"="#66C2A5","M"="#8DD3C7","N"="#BEBADA","O"="#FB8072","T"="#80B1D3",
                "U"="#FDB462","V"="#B3DE69","D"="#FCCDE5","S"="grey60","R"="grey80",
                "A"="#BC80BD","B"="#CCEBC5","Z"="#FFFFB3","X"="grey40","-"="white")

short_label <- function(x, n = 38) {
  x <- ifelse(!is.na(x$Pref), x$Pref, x$Desc)
  x <- ifelse(is.na(x) | x == "", "NA", x)
  ifelse(nchar(x) > n, paste0(substr(x, 1, n), "..."), x)
}

## ---------- 主循环 ----------
for (g in names(dirs)) {
  mag_pattern <- mag_names[[g]]
  rd <- file.path(base, dirs[[g]], "10_cafe5", "results")
  
  fam <- read.delim(file.path(rd, "Base_family_results.txt"))
  chg <- read.delim(file.path(rd, "Base_change.tab"),
                    row.names = 1, check.names = FALSE)
  
  names(fam)[1] <- "FamilyID"
  sig <- fam$FamilyID[fam$Significant.at.0.05 == "y"]
  sig <- intersect(sig, rownames(chg))
  cat(g, ": 显著家族数 =", length(sig), "\n")
  if (length(sig) == 0) { message(g, ": 没有显著家族，跳过"); next }
  
  m <- chg[sig, , drop = FALSE]
  
  ## 过滤零/弱变化列（MAG 列即使全零也保留）
  m <- m[, apply(abs(m), 2, sum) >= col_thr |
           grepl(mag_pattern, colnames(m)), drop = FALSE]
  
  ## 列命名：tip 用 FigLabel 全名（MAG 加 " *"，与图1一致）；内部枝 nodeNN
  is_tip0 <- grepl("^\\d+_", colnames(m))
  abr <- sub("<\\d+>$", "", colnames(m))
  abr[is_tip0] <- sub("^\\d+_", "", abr[is_tip0])
  cn <- abr
  cn[is_tip0] <- meta$FigLabel[match(abr[is_tip0], meta$Abbreviation)]
  stopifnot(!any(is.na(cn[is_tip0])))          # 缩写必须在 metadata 里全部命中
  cn[!is_tip0] <- paste0("node", gsub("\\D", "", colnames(m)[!is_tip0]))
  cn[grepl(mag_pattern, cn)] <- paste0(cn[grepl(mag_pattern, cn)], " *")
  colnames(m) <- cn
  
  ## 选列：MAG 列无条件保留且排最前，其余按 |总变化| 补足到 top N
  mag_cols  <- grep(mag_pattern, colnames(m))
  other     <- setdiff(seq_len(ncol(m)), mag_cols)
  o         <- other[order(-apply(abs(m[, other, drop = FALSE]), 2, sum))]
  keep_cols <- c(mag_cols, head(o, max(0, topn_col - length(mag_cols))))
  m <- m[, keep_cols, drop = FALSE]
  
  ## 选行：优先海草 MAG 分支上变化大的家族，再按方差补足
  mag_cols2 <- grep(mag_pattern, colnames(m))
  if (length(mag_cols2) > 0) {
    mag_score <- apply(abs(m[, mag_cols2, drop = FALSE]), 1, max)
  } else mag_score <- rep(0, nrow(m))
  var_score <- apply(m, 1, var)
  keep_rows <- names(sort(mag_score * 3 + var_score,
                          decreasing = TRUE))[1:min(topn_row, nrow(m))]
  m <- m[keep_rows, , drop = FALSE]
  
  ## ---------- eggNOG 功能映射 ----------
  odir   <- file.path(base, dirs[[g]], "06_orthofinder")
  odir   <- sort(list.dirs(odir, recursive = FALSE), decreasing = TRUE)[1]  # 最新 Results_*
  ogfile <- list.files(odir, "^Orthogroups\\.txt$", recursive = TRUE, full.names = TRUE)[1]
  if (is.na(ogfile)) stop(g, ": 找不到 Orthogroups.txt，请检查 ", odir)
  fmap <- og2func(ogfile, file.path(base, dirs[[g]], "04_eggnog"))
  fmap <- fmap[rownames(m), , drop = FALSE]     # 与热图行对齐
  
  rownames(m) <- paste0(rownames(m), " ", short_label(fmap, lab_len))
  
  ## ---------- ★ 图中 OG 的完整功能对照表（不截断）----------
  funtab <- data.frame(
    FamilyID      = sub(" .*", "", rownames(m)),              # OG0000002
    Figure_label  = rownames(m),                              # 图中显示的（截断）标签
    Preferred_name= fmap$Pref,                                # 完整基因名
    Description   = fmap$Desc,                                # 完整功能描述
    COG_category  = ifelse(is.na(fmap$COG), "-", fmap$COG),
    check.names = FALSE)
  write.csv(funtab, file.path(outdir, paste0("og_function_table_", g, ".csv")),
            row.names = FALSE)
  
  ## ---------- MAG 分支家族汇总表（|变化| >= mag_min）----------
  magtab <- m[, mag_cols2, drop = FALSE]
  sel    <- apply(abs(magtab), 1, max) >= mag_min
  if (any(sel)) {
    tab <- data.frame(
      FamilyID = sub(" .*", "", rownames(m)[sel]),
      Function = sub("^\\S+\\s+", "", rownames(m)[sel]),
      COG      = ifelse(is.na(fmap$COG[sel]), "-", fmap$COG[sel]),
      MAG_change = apply(magtab[sel, , drop = FALSE], 1,
                         function(x) x[which.max(abs(x))]),
      check.names = FALSE)
    tab <- tab[order(-abs(tab$MAG_change)), ]
    write.csv(tab, file.path(outdir, paste0("mag_family_table_", g, ".csv")),
              row.names = FALSE)
    cat("  MAG 汇总表:", nrow(tab), "个家族 (|变化| >=", mag_min, ")\n")
  } else cat("  MAG 分支上没有 |变化| >=", mag_min, "的显著家族\n")
  
  ## ---------- 注释（COG 图例只保留实际出现的类别）----------
  row_ann <- data.frame(COG = ifelse(is.na(fmap$COG), "-", fmap$COG),
                        row.names = rownames(m))
  cog_use <- cog_colors[names(cog_colors) %in% unique(row_ann$COG)]
  
  ann <- data.frame(MAG = ifelse(grepl(mag_pattern, colnames(m)),
                                 "Seagrass MAG", "Other"),
                    row.names = colnames(m))
  
  ## 色阶截断在 ±5，超出饱和
  brk <- seq(-5, 5, length.out = 101)

ph <- pheatmap(m,
               color        = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
               breaks       = brk,
               border_color = "grey85",
               cluster_rows = TRUE, cluster_cols = FALSE,
               annotation_col    = ann,
               annotation_row    = row_ann,
               annotation_colors = list(MAG = c("Seagrass MAG" = "#D7301F", "Other" = "grey90"),
                                        COG = cog_use),
               fontsize = 7, fontsize_row = 6, fontsize_col = 7, angle_col = 45,
               main = paste0(g, " — top significant families (n=", length(sig), ")"))

pdf(file.path(outdir, paste0("fig_cafe_sig_", g, ".pdf")), width = 10, height = 7)
grid::grid.newpage(); grid::grid.draw(ph$gtable); dev.off()
saveRDS(ph$gtable, file.path(outdir, paste0("plotobj_hm_", g, ".rds")))
}
