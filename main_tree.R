# ============================================================ #
# Global phylogenetic tree (27 genomes) — ggtree publication-grade figure (final)
# · Legend: vertical on the right (outside the panel, not overlapping the tree)
# · xlim auto-fitted: tree + labels exactly fill the plotting area
# · Tip label format (★ updated in this version, unified with the genus trees):
#     Genus (full name) + species epithet/sp number + Revised strain ID
#     Seagrass MAGs get " *" appended and are bolded
#     The global tree spans multiple genera, so genus names stay in full; no abbreviations enabled
# ============================================================ #

library(treeio)
library(ggtree)
library(ggplot2)
library(ape)

# ---------- 0. Auto-fit xlim helper function ---------- #
# Idea: measure the physical label width (inches) on an invisible device, then
# back-calculate the total length needed for tree + labels to fill the plot area.
# Note: fig_width must match the width of ggsave!
# panel_in already deducts the right-side legend (about 1 inch) and margins
fit_xlim <- function(p, labels, geom_size = 2.8, fig_width = 8, extra = 0.06) {
  d  <- max(p$data$x, na.rm = TRUE)
  pt <- geom_size * 2.845
  pdf(NULL, width = fig_width, height = 8, pointsize = 12)
  w_in <- max(strwidth(labels, units = "inches", cex = pt / 12))
  dev.off()
  panel_in <- fig_width - 1.0 - fig_width * 0.08
  total  <- d / (1 - w_in / panel_in)
  total + extra
}

# ---------- 0.5 Tip-label construction (★ fully consistent with genus_tree.R) ---------- #
# The global tree spans multiple genera -> genus names always in full, abbr stays NULL
genus_abbr <- NULL

make_figlabel <- function(df, abbr = NULL) {
  gn <- if (!is.null(abbr) && df$Genus %in% names(abbr)) {
    unname(abbr[df$Genus])
  } else {
    df$Genus
  }
  sp <- sub("^\\S+\\s+", "", df$Species_name)
  paste0(gn, " ", sp, " ", df$Revised_strain_ID)
}

# ---------- 1. Read data ---------- #
meta <- read.delim("metadata.tsv", stringsAsFactors = FALSE, check.names = FALSE)
tree <- read.tree("Global_partitions.nex.treefile")

# Column-name normalization
names(meta)[names(meta) == "Species name"]      <- "Species_name"
names(meta)[names(meta) == "Revised strain ID"] <- "Revised_strain_ID"
names(meta)[names(meta) == "Env class"]         <- "Env_class"
names(meta)[names(meta) == "Isolation source"]  <- "Isolation_source"

# Root on the outgroup + ladderize
tree <- root(tree, outgroup = "S_onei", resolve.root = TRUE)
tree <- ladderize(tree)

# Clean internal node labels: convert to numeric (bootstrap); non-numeric -> NA
tree$node.label <- suppressWarnings(as.numeric(tree$node.label))

# ---------- 2. Prepare annotation data ---------- #
sub_meta <- meta[match(tree$tip.label, meta$Abbreviation), ]
stopifnot(!any(is.na(sub_meta$Abbreviation)))

# [Key] %<+% joins on the first column -> Abbreviation must be the first column
sub_meta <- sub_meta[, !names(sub_meta) %in% "label"]
sub_meta <- sub_meta[, c("Abbreviation", setdiff(names(sub_meta), "Abbreviation"))]

# Environment-class ordering and colors
env_levels <- c("plant-associated", "sediment", "seawater",
                "extreme", "host-associated", "other")
env_cols   <- c("#E69F00", "#56B4E9", "#009E73",
                "#CC79A7", "#999999", "#F0E442")
names(env_cols) <- env_levels
sub_meta$Env_class <- factor(sub_meta$Env_class, levels = env_levels)

# ★ Tip labels: genus + species epithet + strain ID; seagrass MAGs get an asterisk appended
sub_meta$FigLabel <- make_figlabel(sub_meta, genus_abbr)
stopifnot(!any(duplicated(sub_meta$FigLabel)))   # label-uniqueness safeguard

# ---------- 3. Base tree object + dynamic parameters (must be defined outside the + chain) ---------- #
p <- ggtree(tree, linewidth = 0.7, color = "grey25") %<+% sub_meta

# ★ fix 2 (same as the genus trees): numeric bootstrap column
# ggtree's label is character, so "100" >= "95" is a lexicographic comparison (FALSE),
# filtering out all 100s. All subsequent checks use the numeric bootstrap column.
p$data$bootstrap <- suppressWarnings(as.numeric(p$data$label))

root_node <- length(tree$tip.label) + 1
genus_nodes <- list(
  Photobacterium = ape::getMRCA(tree, c("SA4bin29", "SA2bin9", "P_atra", "P_mari", "P_swin")),
  `GCA-2746365`  = ape::getMRCA(tree, c("CA1bin6", "GCA_7795", "GCA_1745", "GCA_7625")),
  JABDPF01       = ape::getMRCA(tree, c("JAB_1055", "JAB_2915", "NB1bin22", "JAB_4065")),
  `Sva-25`       = ape::getMRCA(tree, c("S_5685", "S_4335", "NA4bin24", "S_4995")),
  `SZUA-186`     = ape::getMRCA(tree, c("NB3bin31", "SZU_2135", "SZU_4155", "SZU_4335"))
)
# Self-check: if a genus MRCA equals the root node it covers the whole tree; the tip set must be narrowed
sapply(genus_nodes, function(n) if (n == root_node) "!! IS ROOT — narrow it" else "ok")

# Scale-bar parameters (dynamic: above the tree top)
ntip <- length(tree$tip.label)
sb_y  <- ntip + 1.6
sb_x0 <- 0; sb_x1 <- 0.5

# Canvas width (shared by ggsave and fit_xlim)
fig_w <- 8

# Auto-fit xlim (★ measured with the new starred FigLabel; otherwise it will overflow)
labs_all <- ifelse(sub_meta$Group == "seagrass MAG",
                   paste0(sub_meta$FigLabel, " *"),
                   sub_meta$FigLabel)
xlim_end <- fit_xlim(p, labs_all, geom_size = 2.8, fig_width = fig_w)

# ★ Right end of the genus highlight blocks: follow the new xlim_end for alignment (longer labels push the tree-area right edge out)
hl_end <- xlim_end * 0.98   # or revert to max(p$data$x) + 0.08, see the note below

# ---------- 4. Plot ---------- #
pg <- p +
  # Genus-level background highlights (right ends of the five blocks aligned)
  geom_hilight(data = data.frame(node = unlist(genus_nodes),
                                 GenusName = names(genus_nodes)),
               aes(node = node, fill = GenusName),
               alpha = 0.18, extendto = hl_end) +
  scale_fill_manual(values = c(Photobacterium = "#E69F00",
                               `GCA-2746365`  = "#56B4E9",
                               JABDPF01       = "#009E73",
                               `Sva-25`       = "#CC79A7",
                               `SZUA-186`     = "#8B7355"),
                    guide = "none") +
  # Tip labels: genus + species + strain ID; seagrass MAGs get an asterisk appended and bolded
  geom_tiplab(aes(label = ifelse(Group == "seagrass MAG",
                                 paste0(FigLabel, " *"),
                                 FigLabel),
                  fontface = ifelse(Group == "seagrass MAG", "bold", "italic")),
              size = 2.8, align = TRUE, linesize = 0.15, offset = 0.008) +
  # Tip points colored by environment class
  geom_tippoint(aes(color = Env_class), size = 1.9, alpha = 0.9) +
  scale_color_manual(values = env_cols, name = "Environment") +
  # bootstrap: ≥95 black bold; 70–95 grey (unified with the genus trees)
  # ★ fix 2: subset uses the numeric bootstrap column, no longer character-label comparison
  geom_text2(aes(subset = !isTip & !is.na(bootstrap) & bootstrap >= 95,
                 label = label),
             hjust = -0.15, size = 2.2, show.legend = FALSE,
             color = "black", fontface = "bold") +
  geom_text2(aes(subset = !isTip & !is.na(bootstrap) & bootstrap >= 70 &
                   bootstrap < 95, label = label),
             hjust = -0.15, size = 2.2, show.legend = FALSE, color = "grey45") +
  # ---------- Scale bar (upper left: bare line + end ticks) ---------- #
  annotate("segment", x = sb_x0, xend = sb_x1, y = sb_y, yend = sb_y,
           linewidth = 0.4, color = "black") +
  annotate("segment", x = sb_x0, xend = sb_x0, y = sb_y - 0.25, yend = sb_y + 0.25,
           linewidth = 0.4, color = "black") +
  annotate("segment", x = sb_x1, xend = sb_x1, y = sb_y - 0.25, yend = sb_y + 0.25,
           linewidth = 0.4, color = "black") +
  annotate("text", x = (sb_x0 + sb_x1) / 2, y = sb_y + 1.0,
           label = "0.5 substitutions/site",
           size = 2.3, color = "black") +
  theme_tree() +
  theme(legend.position = "right",
        legend.direction = "vertical",
        legend.background = element_blank(),
        legend.title = element_text(size = 9),
        legend.text  = element_text(size = 8)) +
  xlim_tree(xlim_end)

pg
ggsave("Fig_global_tree.pdf", pg, width = fig_w, height = 7.6, useDingbats = FALSE)
ggsave("Fig_global_tree.png", pg, width = fig_w, height = 7.6, dpi = 300)

cat("Done: Fig_global_tree (27 tips, max label",
    max(nchar(labs_all)), "chars, bootstrap>=95:",
    sum(p$data$bootstrap >= 95, na.rm = TRUE), ")\n")
