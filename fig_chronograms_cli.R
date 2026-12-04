#!/usr/bin/env Rscript
# fig_chronograms_cli.R — Parameterized multi-genus version (ported from 1.fig_chronograms.R v7)
# Multi-genus MCMCtree dated-tree panel: time-axis scale bar, MAGs bold " *", panel A/B/C tags
# Dependencies: ggtree, ggplot2, patchwork, ape, scales
#
# Usage:
#   Rscript fig_chronograms_cli.R \
#       --genus-pairs "Photobacterium=E:/.../P_round2_results,..." \
#       --meta <metadata.tsv> \
#       [--outdir <output directory>] [--panel-width 4] [--geom-size 2.4]
suppressMessages({library(ggtree); library(ggplot2); library(patchwork); library(ape); library(scales)})

## ---------- Argument parsing ----------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (!is.na(i) && i < length(args)) return(args[i + 1])
  m <- args[grepl(paste0("^", flag, "="), args)]
  if (length(m)) return(sub(paste0("^", flag, "="), "", m[1]))
  default
}
PAIRS  <- get_arg("--genus-pairs")
META   <- get_arg("--meta")
OUTDIR <- get_arg("--outdir")
if (is.null(PAIRS)) stop("--genus-pairs is required, format: genus=results-dir path,genus=path,...")
if (is.null(META)) stop("--meta is required and must point to metadata.tsv (with Abbreviation/Genus/Species name/Revised strain ID/Group columns)")
if (is.null(OUTDIR)) OUTDIR <- file.path(strsplit(PAIRS, ",\\s*")[[1]][1], "90_analysis")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

dirs <- list()
for (kv in strsplit(PAIRS, ",\\s*")[[1]]) {
  parts <- strsplit(kv, "=", fixed = TRUE)[[1]]
  if (length(parts) != 2) stop("Malformed genus-pairs entry: ", kv)
  dirs[[trimws(parts[1])]] <- trimws(parts[2])   # key = full genus name (panel title)
}
panel_w  <- as.numeric(get_arg("--panel-width", "4"))
geom_sz  <- as.numeric(get_arg("--geom-size", "2.4"))
fig_w    <- panel_w * length(dirs)

## ---------- metadata (same source as genus_tree.R) ----------
meta <- read.delim(META, stringsAsFactors = FALSE,
                   check.names = FALSE, quote = "\"")
names(meta)[names(meta) == "Species name"]      <- "Species_name"
names(meta)[names(meta) == "Revised strain ID"] <- "Revised_strain_ID"
names(meta)[names(meta) == "Env class"]         <- "Env_class"

make_figlabel <- function(df) {
  sp <- sub("^\\S+\\s+", "", df$Species_name)
  paste0(df$Genus, " ", sp, " ", df$Revised_strain_ID)
}

## ---------- Auto-fit xlim (ported from genus_tree.R) ----------
fit_xlim_t <- function(p, labels, geom_size = 2.4, panel_width = 4, extra = 0.04) {
  d  <- max(p$data$x, na.rm = TRUE)
  pt <- geom_size * 2.845
  grDevices::pdf(NULL, width = panel_width, height = 8, pointsize = 12)
  w_in <- max(graphics::strwidth(labels, units = "inches", cex = pt / 12))
  grDevices::dev.off()
  panel_in <- panel_width - 0.35
  d / (1 - min(w_in / panel_in, 0.9)) + d * extra
}

## ---------- MCMCtree FigTree.tre parsing ----------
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

## ---------- Per-genus plotting ----------
plts <- list(); ntip_max <- 0

for (g in names(dirs)) {
  f   <- Sys.glob(file.path(dirs[[g]], "09_mcmctree", "FigTree.tre"))[1]
  if (is.na(f)) stop("FigTree.tre does not exist in ", dirs[[g]])
  obj <- read_mcmctree_fig(f)
  tr  <- obj$tree
  nt  <- Ntip(tr)
  cat(sprintf("  %-15s tips=%2d  HPD=%2d  root=%.1f Ma\n",
              g, nt, nrow(obj$hpd), obj$root_age))
  ntip_max <- max(ntip_max, nt)

  ## metadata matching
  sub_meta <- meta[match(tr$tip.label, meta$Abbreviation), ]
  if (any(is.na(sub_meta$Abbreviation)))
    stop(g, ": the following tips have no Abbreviation match in metadata.tsv: ",
         paste(tr$tip.label[is.na(sub_meta$Abbreviation)], collapse = ", "))
  sub_meta <- sub_meta[, c("Abbreviation", setdiff(names(sub_meta), "Abbreviation"))]
  sub_meta$FigLabel <- make_figlabel(sub_meta)
  if (any(duplicated(sub_meta$FigLabel)))
    stop(g, ": duplicate FigLabel found; check metadata: ",
         paste(sub_meta$FigLabel[duplicated(sub_meta$FigLabel)], collapse = ", "))
  sub_meta$is_mag <- sub_meta$Group == "seagrass MAG"

  p <- ggtree(tr, size = 0.6, ladderize = FALSE) %<+% sub_meta

  ## HPD bars -> tree coordinates (nodes drawn at x = root_age − age)
  idx <- match(p$data$node, obj$hpd$node)
  p$data$hpd_xmin <- obj$root_age - obj$hpd$hpd_hi[idx]
  p$data$hpd_xmax <- obj$root_age - obj$hpd$hpd_lo[idx]

  labs_all <- ifelse(sub_meta$is_mag, paste0(sub_meta$FigLabel, " *"), sub_meta$FigLabel)
  xlim_end <- fit_xlim_t(p, labs_all, geom_size = geom_sz, panel_width = panel_w)

  ## ---------- Time scale bar (bottom; y range locked proportionally, consistent position across panels) ----------
  tb <- scales::pretty_breaks(n = 4)(c(0, obj$root_age))
  tb <- tb[tb >= 0 & tb <= obj$root_age]
  y_span <- nt + 6
  by_y   <- -y_span * 0.025
  tick_h <- y_span * 0.005
  lab_hj <- rep(0.5, length(tb))
  lab_hj[1] <- 0; lab_hj[length(lab_hj)] <- 1

  p <- p +
    geom_errorbarh(aes(xmin = hpd_xmin, xmax = hpd_xmax), height = 0,
                   color = "darkblue", linewidth = 1.1, alpha = 0.6, na.rm = TRUE) +
    geom_tiplab(aes(label = ifelse(is_mag, paste0(FigLabel, " *"), FigLabel),
                    fontface = ifelse(is_mag, "bold", "italic")),
                size = geom_sz, align = TRUE, linesize = 0.15,
                offset = obj$root_age * 0.006) +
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
    scale_y_continuous(limits = c(by_y - tick_h * 9, nt + 2), expand = c(0, 0)) +
    theme_tree() +
    ggtitle(g)

  plts[[g]] <- p
}

wrap_plots(plts, nrow = 1) + plot_annotation(tag_levels = "A")
fig_h <- max(4.5, ntip_max * 0.28) + 1.2
ggsave(file.path(OUTDIR, "fig_chronograms.pdf"),
       width = fig_w, height = fig_h, limitsize = FALSE)
if (get_arg("--png", "1") == "1")
  ggsave(file.path(OUTDIR, "fig_chronograms.png"), width = fig_w, height = fig_h,
         limitsize = FALSE, dpi = 150)
message("OK: fig_chronograms.pdf -> ", OUTDIR)
