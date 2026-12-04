#!/usr/bin/env Rscript
# fig_expansion_contraction_scatter.R
# Count expanded/contracted gene families per branch from CAFE5 Base_change.tab and plot a scatter
# red = seagrass MAG tips, blue = other tips, grey = internal branches (background)
suppressMessages({library(ggplot2); library(ggrepel)})

base <- "E:/Linux_wf/1.2026"

## Hard-coded paths, consistent with fig_chronograms.R
cafe_dirs <- c(Photobacterium = "0.Photobacterium/P_round2_results",
               `GCA-2746365`  = "2.GCA-2746365/GCA_round2_results",
               `Sva-25`       = "1.Sva-25/S_round2_results",
               `SZUA-186`     = "4.SZUA-186/SZU_round2_results",
               JABDPF01       = "3.JABDPF01/JAB_round2_results")
CHANGE <- file.path("10_cafe5", "results", "Base_change.tab")

mag_pattern <- "SA4bin29|SA2bin9|CA1bin6|NA4bin24|NB3bin31|NB1bin22"

## Column-name parsing: "01_P_gang<1>" -> label="01_P_gang", id=1; "<32>" -> label=NA, id=32
parse_col <- function(nm) {
  id  <- as.integer(sub(".*<([0-9]+)>.*", "\\1", nm))
  lab <- sub("<[0-9]+>.*$", "", nm)
  lab[lab == ""] <- NA_character_
  list(id = id, label = lab)
}

## ---------- Read the five genera ----------
d_all <- do.call(rbind, lapply(names(cafe_dirs), function(g) {
  f <- file.path(base, cafe_dirs[[g]], CHANGE)
  if (!file.exists(f)) stop("File does not exist: ", f)
  x    <- read.delim(f, check.names = FALSE)
  meta <- parse_col(names(x)[-1])
  m    <- as.matrix(x[, -1])
  data.frame(
    genus      = g,
    child_node = ifelse(is.na(meta$label), paste0("node", meta$id), meta$label),
    type       = ifelse(is.na(meta$label), "internal", "tip"),
    gain       = colSums(m > 0, na.rm = TRUE),   # number of expanded families
    loss       = colSums(m < 0, na.rm = TRUE),   # number of contracted families
    stringsAsFactors = FALSE)
}))

## Clean branch names (strip numeric prefixes such as "10_")
d_all$label_name <- sub("^\\d+_", "", d_all$child_node)

## Classification: internal branch / seagrass MAG tip / other tip
d_all$is_mag_tip <- d_all$type == "tip" & grepl(mag_pattern, d_all$child_node)
d_all$fill_grp <- factor(
  ifelse(d_all$type == "internal", "Internal branch",
         ifelse(d_all$is_mag_tip, "Seagrass MAG tip", "Other tip")),
  levels = c("Seagrass MAG tip", "Other tip", "Internal branch"))

## Shapes: one per genus; internal branches all circles
d_all$shape_grp <- ifelse(d_all$type == "internal", "Internal branch",
                          as.character(d_all$genus))
shapes <- c(Photobacterium = 21, `GCA-2746365` = 22, `Sva-25` = 23,
            `SZUA-186` = 24, JABDPF01 = 25, "Internal branch" = 21)
fill_vals <- c("Seagrass MAG tip" = "#D7301F",
               "Other tip"        = "steelblue",
               "Internal branch"  = "grey80")

## ---------- Plotting ----------
lim <- max(c(d_all$gain, d_all$loss)) * 1.1   # axis range adapts to the actual data

p <- ggplot(d_all, aes(gain, loss)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey55") +
  annotate("text", x = lim * 0.88, y = lim * 0.94, label = "net loss",
           angle = 45, color = "grey55", size = 3.5) +
  annotate("text", x = lim * 0.94, y = lim * 0.84, label = "net gain",
           angle = 45, color = "grey55", size = 3.5) +
  geom_point(aes(shape = shape_grp, fill = fill_grp, size = type),
             color = "grey20") +
  geom_text_repel(data = subset(d_all, is_mag_tip),
                  aes(label = paste0(genus, " ", label_name)),
                  size = 2.6, fontface = "bold",
                  segment.color = "grey60", min.segment.length = 0,
                  max.overlaps = 20, nudge_y = 15, max.iter = 10000) +
  scale_shape_manual(values = shapes, name = "Genus",
                     breaks = names(cafe_dirs)) +          # legend lists only the five genera
  scale_fill_manual(values = fill_vals, name = NULL) +
  scale_size_manual(values = c(internal = 2, tip = 3.2), guide = "none") +
  coord_fixed(xlim = c(0, lim), ylim = c(0, lim)) +
  guides(fill = guide_legend(override.aes = list(shape = 21, color = "grey20")),
         shape = guide_legend(override.aes = list(fill = "grey85", color = "grey20"))) +
  labs(x = "Expanded families (per branch)",
       y = "Contracted families (per branch)",
       title = "Gene family expansion vs. contraction (CAFE5)") +
  theme_bw(base_size = 11)

saveRDS(p, "E:/Linux_wf/1.2026/mcmctree_cafe_BAMM/plotobj_scatter.rds")

ggsave("E:/Linux_wf/1.2026/mcmctree_cafe_BAMM/fig_expansion_contraction.pdf",
       p, width = 9, height = 8)
