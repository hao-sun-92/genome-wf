#!/usr/bin/env Rscript
# ============================================================================
# mcmctree_node_ages_cli.R — Parameterized single-results-directory node-age supplementary-table generator
#
# Derived from mcmctree_table_node_ages.R (multi-genus project version); the calculation conventions are preserved verbatim:
#   · Age    = posterior mean of each t_ column in mcmc.txt
#   · 95%HPD  = shortest-interval HPD of each t_ column in mcmc.txt (not equal-tail quantiles)
#   · FigTree.tre is used only for topology + 95%HPD anchors; its height= field is untrustworthy and must not be used
#   · Node->mcmc.txt column mapping: shortest-interval HPD pairing (max|ΔHPD| ≤ 0.2 Ma)
#
# Usage:
#   Rscript mcmctree_node_ages_cli.R --results <genome_wf results directory> [options]
#   Rscript mcmctree_node_ages_cli.R --help
#
# Options:
#   --results DIR     Required; genome_wf results directory (containing 09_mcmctree/FigTree.tre and mcmc.txt)
#   --meta FILE       Optional; metadata.tsv (must contain Abbreviation / Species name /
#                     Revised strain ID / Group columns; when provided, outputs FigLabel and flags MAGs)
#   --outgroup REGEX  Optional; regex for outgroup FigLabel (e.g. "^Pseudomonas |^Vibrio ");
#                     when provided, outputs genus crown / genus stem flags
#   --project NAME    Optional; value for the Genus column (defaults to the results directory name)
#   --outdir DIR      Optional; output directory (default <results>/90_analysis)
#
# Dependencies: R (>= 4.0) + ape
# ============================================================================
suppressMessages({library(ape)})

## ---- Argument parsing ----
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
    } else { cat("Unknown argument:", a, "\n"); quit(status = 1) }
  }
  if (is.null(out$results) || !dir.exists(out$results)) {
    cat("Error: --results must be an existing directory\n"); quit(status = 1)
  }
  out$results <- normalizePath(out$results, winslash = "/")
  if (nzchar(out$meta) && !file.exists(out$meta)) {
    cat("Error: --meta file does not exist:", out$meta, "\n"); quit(status = 1)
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

## ---- FigTree.tre parsing: topology + 95%HPD per internal node (height discarded) ----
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

## ---- mcmc.txt: all t_ columns (unit 100 Myr) ----
read_mcmc <- function(f) {
  x <- read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
  tc <- grep("^t_", names(x))
  stopifnot(length(tc) > 0)
  x[, tc, drop = FALSE]
}

## ---- Shortest-interval HPD (same convention as MCMCtree/FigTree) ----
hpd_short <- function(x, p = 0.95) {
  x <- sort(x); n <- length(x); k <- floor(n * p)
  i <- which.min(x[(k + 1):n] - x[1:(n - k)])
  c(x[i], x[i + k])
}

## ---- Node->column mapping: shortest-interval HPD pairing ----
map_nodes_to_cols <- function(fig_lo, fig_hi, mcm, tol = 0.2) {
  q <- lapply(seq_len(ncol(mcm)), function(j) hpd_short(mcm[, j]) * 100)
  qlo <- sapply(q, `[`, 1); qhi <- sapply(q, `[`, 2)
  n   <- length(fig_lo)
  stopifnot(length(qlo) == n)
  D     <- pmax(abs(outer(fig_lo, qlo, "-")), abs(outer(fig_hi, qhi, "-")))
  pairs <- which(D <= tol, arr.ind = TRUE)
  if (nrow(pairs) < n) {
    worst <- apply(D, 1, min)
    stop("Only ", nrow(pairs), "/", n, " nodes could be paired by shortest HPD within ±", tol,
         " Ma; residuals (Ma):\n",
         paste(sprintf("  node[%d] %.2f", which(worst > tol), worst[worst > tol]),
               collapse = "\n"))
  }
  pairs <- pairs[order(D[pairs]), , drop = FALSE]
  col_of <- integer(n); used_r <- logical(n); used_c <- logical(n)
  for (k in seq_len(nrow(pairs))) {
    i <- pairs[k, 1]; j <- pairs[k, 2]
    if (!used_r[i] && !used_c[j]) { col_of[i] <- j; used_r[i] <- TRUE; used_c[j] <- TRUE }
  }
  if (!all(used_r)) stop("Unassigned nodes remain — check that FigTree.tre and mcmc.txt come from the same run")
  cat(sprintf("    Shortest-HPD pairing done: max|ΔHPD|=%.2f Ma\n",
              max(D[cbind(seq_len(n), col_of)])))
  col_of
}

## ---- Byte-level UTF-8 CSV writing (immune to Windows locale transcoding corruption) ----
## Background: under some Windows R configurations, write.csv/writeLines 7-bit-truncate
## non-ASCII characters or replace them with <U+XXXX>; charToRaw + writeBin guarantees byte-exact output.
csv_field <- function(x) {
  x <- as.character(x)   # no trimming: keep the original spaces in metadata labels (consistent with the original script's output)
  x[is.na(x)] <- ""
  paste0('"', gsub('"', '""', x), '"')
}
write_csv_utf8 <- function(tab, path) {
  # Convert column by column (numeric formatting matches write.csv's as.character: 107 not 107.0)
  cols <- lapply(tab, function(col) {
    if (is.numeric(col)) trimws(as.character(col)) else as.character(col)
  })
  header <- paste0(csv_field(names(tab)), collapse = ",")
  rows <- do.call(paste, c(lapply(cols, csv_field), sep = ","))
  txt <- paste0(c(header, rows), collapse = "\n")
  writeBin(charToRaw(paste0(txt, "\n")), path)
}

## ---- Topology helpers ----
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

## ---- Main workflow (single results directory) ----
g       <- OPT$project
f_tre   <- file.path(OPT$results, "09_mcmctree", "FigTree.tre")
f_mcmc  <- file.path(OPT$results, "09_mcmctree", "mcmc.txt")
for (f in c(f_tre, f_mcmc)) {
  if (!file.exists(f)) { cat("Error: missing file", f, "\n"); quit(status = 1) }
}
dir.create(OPT$outdir, showWarnings = FALSE, recursive = TRUE)

## Metadata (optional): build FigLabel / MAG set if provided with all columns present
has_meta <- nzchar(OPT$meta)
if (has_meta) {
  meta <- read.delim(OPT$meta, stringsAsFactors = FALSE, check.names = FALSE, quote = "\"")
  names(meta)[names(meta) == "Species name"]      <- "Species_name"
  names(meta)[names(meta) == "Revised strain ID"] <- "Revised_strain_ID"
  need_cols <- c("Abbreviation", "Species_name", "Revised_strain_ID", "Group")
  if (!all(need_cols %in% names(meta))) {
    cat("Warning: metadata is missing columns (", paste(setdiff(need_cols, names(meta)), collapse = ", "),
        "); falling back to raw tip names and not flagging MAGs\n")
    has_meta <- FALSE
  }
}

obj <- read_mcmctree_fig(f_tre); tr <- obj$tree; nt <- Ntip(tr)
mcm <- read_mcmc(f_mcmc)

nd_ids  <- nt + seq_len(tr$Nnode)
col_of  <- map_nodes_to_cols(obj$hpd_lo[nd_ids], obj$hpd_hi[nd_ids], mcm)
mean_ma <- colMeans(mcm)[col_of] * 100   # age = posterior mean

cat(sprintf("  %-15s tips=%2d  internal nodes=%d\n", g, nt, tr$Nnode))

if (has_meta) {
  sub_meta <- meta[match(tr$tip.label, meta$Abbreviation), ]
  if (any(is.na(sub_meta$Abbreviation))) {
    bad <- tr$tip.label[is.na(sub_meta$Abbreviation)]
    cat("Warning: the following tips have no Abbreviation match in metadata; falling back to raw tip names:",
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

## Crown / stem flags (computed only when the outgroup regex is provided)
kids     <- split(tr$edge[, 2], tr$edge[, 1])
root     <- nt + 1L
crown_nd <- NA_integer_; stem_nd <- NA_integer_
if (nzchar(OPT$outgroup)) {
  ingroup  <- tr$tip.label[!grepl(OPT$outgroup, lab_map[tr$tip.label])]
  if (length(ingroup) >= 2) {
    crown_nd <- getMRCA(tr, ingroup)
    stem_nd  <- tr$edge[which(tr$edge[, 2] == crown_nd), 1]
    ## When the crown is the root node there is no parent edge, giving a length-0 vector; uniformly treated as NA
    if (length(stem_nd) == 0) stem_nd <- NA_integer_
  } else {
    cat("Warning: fewer than 2 ingroup tips after outgroup-regex filtering; skipping crown/stem flags\n")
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
