#!/usr/bin/env Rscript
# fig_cafe_sig_heatmap.R — Per-genus heatmap of the top significant family changes
#   + MAG family summary table + full functional lookup table for the OGs shown in the figure
suppressMessages({library(pheatmap); library(dplyr)})

base      <- "E:/Linux_wf/1.2026"
outdir    <- "E:/Linux_wf/1.2026/mcmctree_cafe_BAMM"
topn_col  <- 30   # columns: number of branches with the largest total change, excluding MAGs
topn_row  <- 50   # rows: number of families displayed
col_thr   <- 3    # column filter threshold: branches with total change below this are dropped (MAG columns excepted)
mag_min   <- 2    # MAG summary table: families with |change| >= this value are included
lab_len   <- 38   # heatmap row-name truncation length (the table always shows the full version)

dirs <- c(Photobacterium = "0.Photobacterium/P_round2_results",
          GCA  = "2.GCA-2746365/GCA_round2_results",
          Sva  = "1.Sva-25/S_round2_results",
          SZUA = "4.SZUA-186/SZU_round2_results",
          JAB  = "3.JABDPF01/JAB_round2_results")

## Seagrass MAG names (used for matching column names by genus)
mag_names <- list(Photobacterium = "SA4bin29|SA2bin9",
                  GCA  = "CA1bin6",
                  Sva  = "NA4bin24",
                  SZUA = "NB3bin31",
                  JAB  = "NB1bin22")

## metadata (same source as fig_chronograms.R, used for completing column names)
meta <- read.delim(file.path(base, "metadata.tsv"), stringsAsFactors = FALSE,
                   check.names = FALSE, quote = "\"")
names(meta)[names(meta) == "Species name"] <- "Species_name"
names(meta)[names(meta) == "Revised strain ID"] <- "Revised_strain_ID"
meta$FigLabel <- paste0(meta$Genus, " ",
                        sub("^\\S+\\s+", "", meta$Species_name), " ",
                        meta$Revised_strain_ID)

## ---------- eggNOG / Orthogroups helper functions ----------
read_emapper <- function(f) {
  ln  <- readLines(f, warn = FALSE)
  ln  <- ln[!startsWith(ln, "##")]
  hdr <- sub("^#", "", ln[startsWith(ln, "#")][1])
  txt <- c(hdr, ln[!startsWith(ln, "#")])
  read.delim(textConnection(txt), quote = "", fill = TRUE, stringsAsFactors = FALSE)
}

og2func <- function(orthogroups_file, eggnog_dir) {
  ## OG -> member genes (genes are [space]-separated, tokens like "P_dams|1")
  ln    <- readLines(orthogroups_file, warn = FALSE); ln <- ln[nzchar(ln)]
  og    <- sub(":.*", "", ln)
  genes <- strsplit(sub("^[^:]*:\\s*", "", ln), "\\s+")
  
  ## Read eggNOG; query already contains the "genome|id" prefix and maps directly to Orthogroups tokens
  emfiles <- list.files(eggnog_dir, "\\.emapper\\.annotations$", full.names = TRUE)
  ann <- do.call(rbind, lapply(emfiles, function(f) {
    d <- read_emapper(f)
    colof <- function(cands) {
      hit <- intersect(cands, names(d))
      if (length(hit)) hit[1] else stop("Missing column ", cands[1], " in ", f)
    }
    data.frame(query = as.character(d[[colof(c("query", "query_name"))]]),
               COG   = as.character(d[[colof(c("COG_category", "COGFunDesc"))]]),
               Desc  = as.character(d[[colof(c("Description", "eggNOG_desc"))]]),
               Pref  = as.character(d[[colof(c("Preferred_name", "preferred_name"))]]),
               stringsAsFactors = FALSE)
  }))
  ann$Desc <- ifelse(ann$Desc %in% c("", "-"), NA, ann$Desc)
  ann$Pref <- ifelse(ann$Pref %in% c("", "-"), NA, ann$Pref)
  
  ## Look up tokens directly in query (no need to split prefixes)
  toks <- unique(unlist(genes))
  hit  <- toks %in% ann$query
  cat("  Total gene tokens =", length(toks),
      "| matched to eggNOG =", sum(hit), sprintf("(%.0f%%)\n", 100 * mean(hit)))
  if (mean(hit) < 0.5)
    warning("Low eggNOG match rate; example unmatched tokens: ", paste(head(toks[!hit]), collapse = ", "))
  
  tok2pref <- setNames(ann$Pref, ann$query)
  tok2desc <- setNames(ann$Desc, ann$query)
  tok2cog  <- setNames(ann$COG,  ann$query)
  
  ## Majority vote per OG to pick a representative function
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

## ---------- Main loop ----------
for (g in names(dirs)) {
  mag_pattern <- mag_names[[g]]
  rd <- file.path(base, dirs[[g]], "10_cafe5", "results")
  
  fam <- read.delim(file.path(rd, "Base_family_results.txt"))
  chg <- read.delim(file.path(rd, "Base_change.tab"),
                    row.names = 1, check.names = FALSE)
  
  names(fam)[1] <- "FamilyID"
  sig <- fam$FamilyID[fam$Significant.at.0.05 == "y"]
  sig <- intersect(sig, rownames(chg))
  cat(g, ": number of significant families =", length(sig), "\n")
  if (length(sig) == 0) { message(g, ": no significant families, skipping"); next }
  
  m <- chg[sig, , drop = FALSE]
  
  ## Filter zero/weak-change columns (MAG columns are kept even if all-zero)
  m <- m[, apply(abs(m), 2, sum) >= col_thr |
           grepl(mag_pattern, colnames(m)), drop = FALSE]
  
  ## Column naming: tips use the full FigLabel (MAGs get " *", consistent with Figure 1); internal branches use nodeNN
  is_tip0 <- grepl("^\\d+_", colnames(m))
  abr <- sub("<\\d+>$", "", colnames(m))
  abr[is_tip0] <- sub("^\\d+_", "", abr[is_tip0])
  cn <- abr
  cn[is_tip0] <- meta$FigLabel[match(abr[is_tip0], meta$Abbreviation)]
  stopifnot(!any(is.na(cn[is_tip0])))          # all abbreviations must be found in metadata
  cn[!is_tip0] <- paste0("node", gsub("\\D", "", colnames(m)[!is_tip0]))
  cn[grepl(mag_pattern, cn)] <- paste0(cn[grepl(mag_pattern, cn)], " *")
  colnames(m) <- cn
  
  ## Column selection: MAG columns are kept unconditionally and placed first; the rest are topped up to top N by |total change|
  mag_cols  <- grep(mag_pattern, colnames(m))
  other     <- setdiff(seq_len(ncol(m)), mag_cols)
  o         <- other[order(-apply(abs(m[, other, drop = FALSE]), 2, sum))]
  keep_cols <- c(mag_cols, head(o, max(0, topn_col - length(mag_cols))))
  m <- m[, keep_cols, drop = FALSE]
  
  ## Row selection: prioritize families with large changes on seagrass MAG branches, then top up by variance
  mag_cols2 <- grep(mag_pattern, colnames(m))
  if (length(mag_cols2) > 0) {
    mag_score <- apply(abs(m[, mag_cols2, drop = FALSE]), 1, max)
  } else mag_score <- rep(0, nrow(m))
  var_score <- apply(m, 1, var)
  keep_rows <- names(sort(mag_score * 3 + var_score,
                          decreasing = TRUE))[1:min(topn_row, nrow(m))]
  m <- m[keep_rows, , drop = FALSE]
  
  ## ---------- eggNOG functional mapping ----------
  odir   <- file.path(base, dirs[[g]], "06_orthofinder")
  odir   <- sort(list.dirs(odir, recursive = FALSE), decreasing = TRUE)[1]  # newest Results_*
  ogfile <- list.files(odir, "^Orthogroups\\.txt$", recursive = TRUE, full.names = TRUE)[1]
  if (is.na(ogfile)) stop(g, ": Orthogroups.txt not found, please check ", odir)
  fmap <- og2func(ogfile, file.path(base, dirs[[g]], "04_eggnog"))
  fmap <- fmap[rownames(m), , drop = FALSE]     # align with heatmap rows
  
  rownames(m) <- paste0(rownames(m), " ", short_label(fmap, lab_len))
  
  ## ---------- ★ Full functional lookup table for the OGs shown in the figure (not truncated) ----------
  funtab <- data.frame(
    FamilyID      = sub(" .*", "", rownames(m)),              # OG0000002
    Figure_label  = rownames(m),                              # (truncated) label shown in the figure
    Preferred_name= fmap$Pref,                                # full gene name
    Description   = fmap$Desc,                                # full functional description
    COG_category  = ifelse(is.na(fmap$COG), "-", fmap$COG),
    check.names = FALSE)
  write.csv(funtab, file.path(outdir, paste0("og_function_table_", g, ".csv")),
            row.names = FALSE)
  
  ## ---------- MAG-branch family summary table (|change| >= mag_min) ----------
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
    cat("  MAG summary table:", nrow(tab), "families (|change| >=", mag_min, ")\n")
  } else cat("  No significant families with |change| >=", mag_min, "on MAG branches\n")
  
  ## ---------- Annotation (COG legend keeps only categories actually present) ----------
  row_ann <- data.frame(COG = ifelse(is.na(fmap$COG), "-", fmap$COG),
                        row.names = rownames(m))
  cog_use <- cog_colors[names(cog_colors) %in% unique(row_ann$COG)]
  
  ann <- data.frame(MAG = ifelse(grepl(mag_pattern, colnames(m)),
                                 "Seagrass MAG", "Other"),
                    row.names = colnames(m))
  
  ## Color scale truncated at ±5; values beyond are saturated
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
