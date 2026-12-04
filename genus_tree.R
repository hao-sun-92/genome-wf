# ============================================================ #
# Genus-level phylogenetic trees — parameterized loop over five genera (style consistent with the global tree)
# · No highlight blocks; seagrass MAGs marked only with asterisk + bold
# · Font conventions consistent with the global tree: all italics + MAGs bold *
# · Tip label format (★ updated in this version):
#     Genus (full name) + species epithet/sp number + Revised strain ID
#     Seagrass MAGs get " *" appended and are bolded
#     Example: Photobacterium ganghwense JCM 12487T
#              GCA-2746365 rhizosphaerae CA1bin6 *
# · Genus-abbreviation switch genus_abbr (default NULL = full names;
#   enable when full names are too crowded, e.g. to disambiguate when an Sva-25 tree contains multiple S-initial genera)
# · Legend: vertical on the right (outside the panel, not overlapping the tree)
# · xlim auto-fitted; canvas size adapts to tip count
# Verify the two ★-marked spots before use
# ============================================================ #

library(treeio)
library(ggtree)
library(ggplot2)
library(ape)

# ---------- 0. Auto-fit xlim (same function as main_tree.R) ---------- #
# Note: fig_width must match the width of ggsave!
fit_xlim <- function(p, labels, geom_size = 2.4, fig_width = 8, extra = 0.06) {
  d  <- max(p$data$x, na.rm = TRUE)
  pt <- geom_size * 2.845
  pdf(NULL, width = fig_width, height = 8, pointsize = 12)
  w_in <- max(strwidth(labels, units = "inches", cex = pt / 12))
  dev.off()
  panel_in <- fig_width - 1.0 - fig_width * 0.08   # canvas − legend − margins
  total  <- d / (1 - w_in / panel_in)
  total + extra
}

meta <- read.delim("metadata.tsv", stringsAsFactors = FALSE, check.names = FALSE)
names(meta)[names(meta) == "Species name"]       <- "Species_name"
names(meta)[names(meta) == "Revised strain ID"]  <- "Revised_strain_ID"
names(meta)[names(meta) == "Env class"]          <- "Env_class"

# ---------- 0.5 Tip-label construction (★ core change in this version) ---------- #
# Full genus names by default; to use abbreviations, uncomment the line below (for disambiguation only; other genera unaffected)
genus_abbr <- NULL
# genus_abbr <- c("Sva-25" = "Sva", "Shewanella" = "She", "Sedimenticola" = "Sed")

make_figlabel <- function(df, abbr = NULL) {
  gn <- if (!is.null(abbr) && df$Genus %in% names(abbr)) {
    unname(abbr[df$Genus])
  } else {
    df$Genus
  }
  sp <- sub("^\\S+\\s+", "", df$Species_name)   # species epithet or sp number
  paste0(gn, " ", sp, " ", df$Revised_strain_ID)
}

# Environment-class ordering and colors (fully consistent with the global tree)
env_levels <- c("plant-associated", "sediment", "seawater",
                "extreme", "host-associated", "other")
env_cols   <- c("#E69F00", "#56B4E9", "#009E73",
                "#CC79A7", "#999999", "#F0E442")
names(env_cols) <- env_levels

# ★ 1. Actual treefile file names
genus_files <- c(
  Photobacterium = "Photobacterium_partitions.nex.treefile",
  `GCA-2746365`  = "GCA-2746365_partitions.nex.treefile",
  JABDPF01       = "JABDPF01_partitions.nex.treefile",
  `Sva-25`       = "Sva-25_partitions.nex.treefile",
  `SZUA-186`     = "SZUA-186_partitions.nex.treefile")

# ★ 2. Outgroup per genus (consistent with mcmctree rooting)
outgroups <- c(
  Photobacterium = "S_onei",  # Shewanella oneidensis
  `GCA-2746365`  = "P_aeru",  # Pseudomonas aeruginosa
  JABDPF01       = "P_aeru",
  `Sva-25`       = "P_aeru",
  `SZUA-186`     = "P_aeru")

# Canvas width (shared by ggsave and fit_xlim; the right-side legend takes about 1 inch)
fig_w <- 8

for (g in names(genus_files)) {
  tree <- read.tree(genus_files[g])
  og   <- outgroups[g]
  
  if (og %in% tree$tip.label) {
    tree <- root(tree, outgroup = og, resolve.root = TRUE, edgelabel = TRUE)   # ★ fix 1
  } else {
    # Placeholder rooting (to prevent errors) — if this branch triggers, the tree has no outgroup and the root is unreliable!
    warning(g, ": outgroup ", og, " not in the tree; placeholder rooting used; please rebuild the genus tree with an outgroup from the alignment!")
    tree <- root(tree, outgroup = tree$tip.label[1], resolve.root = TRUE, edgelabel = TRUE)   # ★ fix 1
  }
  tree <- ladderize(tree)
  tree$node.label <- suppressWarnings(as.numeric(tree$node.label))
  
  sub_meta <- meta[match(tree$tip.label, meta$Abbreviation), ]
  stopifnot(!any(is.na(sub_meta$Abbreviation)))
  
  sub_meta <- sub_meta[, !names(sub_meta) %in% "label"]
  sub_meta <- sub_meta[, c("Abbreviation", setdiff(names(sub_meta), "Abbreviation"))]
  sub_meta$Env_class <- factor(sub_meta$Env_class, levels = env_levels)
  
  # Tip labels: genus + species epithet + strain ID; seagrass MAGs get an asterisk appended (bolding done in aes)
  sub_meta$FigLabel <- make_figlabel(sub_meta, genus_abbr)
  stopifnot(!any(duplicated(sub_meta$FigLabel)))   # label-uniqueness safeguard
  
  ntip <- length(tree$tip.label)
  p <- ggtree(tree, linewidth = 0.7, color = "grey25") %<+% sub_meta
  
  # ★ fix 2: numeric bootstrap column
  # ggtree's label is character, so "100" >= "95" is a lexicographic comparison (FALSE),
  # filtering out all 100s. All subsequent checks use the numeric bootstrap column.
  p$data$bootstrap <- suppressWarnings(as.numeric(p$data$label))
  
  # ---------- Dynamic parameters (must be defined outside the + chain) ---------- #
  max_x <- max(p$data$x, na.rm = TRUE)
  sb_y  <- ntip + 1.6
  sb_x0 <- 0; sb_x1 <- 0.05 * max_x
  
  # Auto-fit xlim (fig_width consistent with ggsave); labels measured using the actual FigLabel
  labs_all <- ifelse(sub_meta$Group == "seagrass MAG",
                     paste0(sub_meta$FigLabel, " *"),
                     sub_meta$FigLabel)
  xlim_end <- fit_xlim(p, labs_all, geom_size = 2.4, fig_width = fig_w)
  
  # Canvas height adapts to tip count
  fig_h <- max(3, ntip * 0.28)
  
  pg <- p +
    # Tip labels: all italics + seagrass MAGs get an asterisk appended and bolded
    geom_tiplab(aes(label = ifelse(Group == "seagrass MAG",
                                   paste0(FigLabel, " *"),
                                   FigLabel),
                    fontface = ifelse(Group == "seagrass MAG", "bold", "italic")),
                size = 2.4, align = TRUE, linesize = 0.15, offset = 0.005) +
    # Tip points colored by environment class (same as the global tree)
    geom_tippoint(aes(color = Env_class), size = 1.8, alpha = 0.9) +
    scale_color_manual(values = env_cols, name = "Environment") +
    # bootstrap: ≥95 black bold; 70–95 grey (same as the global tree)
    # ★ fix 2: subset uses the numeric bootstrap column, no longer character-label comparison
    geom_text2(aes(subset = !isTip & !is.na(bootstrap) & bootstrap >= 95,
                   label = label),
               hjust = -0.15, size = 2.2, color = "black") +
    geom_text2(aes(subset = !isTip & !is.na(bootstrap) & bootstrap >= 70 &
                     bootstrap < 95, label = label),
               hjust = -0.15, size = 2.2, color = "black") +
    # ---------- Scale bar (upper left: bare line + end ticks, dynamic coordinates) ---------- #
    annotate("segment", x = sb_x0, xend = sb_x1, y = sb_y, yend = sb_y,
             linewidth = 0.4, color = "black") +
    annotate("segment", x = sb_x0, xend = sb_x0, y = sb_y - 0.25, yend = sb_y + 0.25,
             linewidth = 0.4, color = "black") +
    annotate("segment", x = sb_x1, xend = sb_x1, y = sb_y - 0.25, yend = sb_y + 0.25,
             linewidth = 0.4, color = "black") +
    annotate("text", x = (sb_x0 + sb_x1) / 2, y = sb_y + 1.0,
             label = sprintf("%.2f substitutions/site", sb_x1 - sb_x0),
             size = 2.3, color = "black") +
    theme_tree() +
    theme(legend.position = "right",           # legend: vertical, on the right, outside the panel
          legend.direction = "vertical",
          legend.background = element_blank(),
          legend.title = element_text(size = 9),
          legend.text  = element_text(size = 8)) +
    xlim_tree(xlim_end)    # <- auto-fitted
  
  fn <- paste0("Fig_genus_", gsub("[^A-Za-z0-9]", "", g), "_tree")
  ggsave(paste0(fn, ".pdf"), pg, width = fig_w, height = fig_h, useDingbats = FALSE)
  ggsave(paste0(fn, ".png"), pg, width = fig_w, height = fig_h, dpi = 300)
  cat("Done:", fn, sprintf("(%d tips, %.1fx%.1f in, max label %d chars, bootstrap>=95: %d)\n",
                           ntip, fig_w, fig_h,
                           max(nchar(labs_all)),
                           sum(p$data$bootstrap >= 95, na.rm = TRUE)))   # ★ new cross-check count
}

# ★ fix 2 note: nodes <70 are currently not shown (the script only has two tiers).
# To show a third tier, append after the two geom_text2 calls:
#   geom_text2(aes(subset = !isTip & !is.na(bootstrap) & bootstrap < 70,
#                  label = label),
#              hjust = -0.15, size = 1.8, color = "grey70") +
