#!/usr/bin/env Rscript
# fig_functional.R -- eggnog+RGI functional enrichment figure (2 cols x 3 rows, polished inner-panel version)
# Layout unchanged; only inner-panel fixes: A oversized points / B strip truncation / C1 labels / D1 cramped axis labels

need <- c("tidyverse", "patchwork", "ggrepel")
miss <- need[!sapply(need, requireNamespace, quietly = TRUE)]
if (length(miss)) stop("Missing packages: ", paste(miss, collapse = ", "), " -> install.packages()")

suppressMessages({library(tidyverse); library(patchwork); library(ggrepel)})

setwd("E:/Linux_wf/1.2026/0.1Overall/1.annotation")

indir    <- "results/analysis_and_plot/functional"
metapath <- "results/analysis_and_plot/main_metadata.csv"
outdir   <- "results/analysis_and_plot/figures"
dir.create(outdir, showWarnings = FALSE)

th <- theme_classic(base_size = 7) +
  theme(plot.title = element_text(face = "bold", size = 8),
        strip.text = element_text(face = "bold", size = 6),
        legend.title = element_text(size = 5.5),
        legend.text  = element_text(size = 5.5))

# ---------- Core KO list ----------
core_ko <- tribble(
  ~feature, ~label, ~side,
  "K01470", "Creatininase",              "Seagrass-enriched",
  "K00174", "PFOR (microoxic)",          "Seagrass-enriched",
  "K01502", "Carbonic anhydrase",        "Seagrass-enriched",
  "K05341", "Alpha-amylase",             "Seagrass-enriched",
  "K01602", "Rubisco small subunit",     "Seagrass-enriched",
  "K05566", "Na+/H+ antiporter",         "Seagrass-enriched",
  "K08963", "MTR-1-P isomerase",         "Seagrass-enriched",
  "K07303", "Aldehyde dehydrogenase",    "Seagrass-enriched",
  "K02396", "FlgK (flagellar hook)",     "Reference-enriched",
  "K02407", "FliD (filament cap)",       "Reference-enriched",
  "K02410", "FliG (rotor switch)",       "Reference-enriched",
  "K02570", "NapD (periplasmic NR)",     "Reference-enriched",
  "K06193", "PhnA (phosphonate)",        "Reference-enriched")
core_ko$label <- paste0(core_ko$feature, "  ", core_ko$label)
ko_lab  <- setNames(core_ko$label, core_ko$feature)
## ★ Short labels for the B-panel strips, avoiding truncated vertical text
ko_side_short <- setNames(ifelse(core_ko$side == "Seagrass-enriched",
                                 "Seagrass+", "Ref+"), core_ko$feature)
ko_side <- setNames(core_ko$side, core_ko$feature)

# ================= Panel A: bidirectional enrichment bubble plot =================
all <- read.csv(file.path(indir, "eggnog_enrichment_all.csv")) %>%
  mutate(sg_rate = sg_pos / sg_n, ref_rate = ref_pos / ref_n) %>%
  mutate(dir = case_when(p_adj >= 0.05 ~ "ns",
                         sg_rate > ref_rate ~ "Seagrass+",
                         TRUE ~ "Ref+"))

## ★ A fix: shrink points (0.5-2.2), lower alpha of ns points to push them into the background
pA <- ggplot(all, aes(ref_rate, sg_rate)) +
  geom_point(data = filter(all, dir == "ns"),
             aes(size = -log10(p_adj)), color = "grey85", alpha = 0.5) +
  geom_point(data = filter(all, dir != "ns"),
             aes(size = -log10(p_adj), color = dir), alpha = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey55") +
  scale_color_manual(values = c("Seagrass+" = "#D95F02", "Ref+" = "#1B9E77"),
                     name = "Direction") +
  scale_size_continuous(range = c(0.4, 2.2), name = "-log10(q)",
                        breaks = c(2, 4, 6, 8)) +
  labs(title = "A  KO enrichment (25 sg vs 124 ref)",
       x = "Presence rate in reference",
       y = "Presence rate in seagrass") +
  th + theme(legend.position = "bottom",
             legend.key.size = unit(2, "mm"),
             legend.box = "vertical", legend.margin = margin(0, 0, 0, 0),
             ## ★ y-axis title close to the axis
             axis.title.y = element_text(size = 6.5, margin = margin(r = 1)),
             axis.title.x = element_text(size = 6.5, margin = margin(t = 1)))

pA <- pA + geom_text_repel(
  data = filter(all, feature %in% core_ko$feature),
  aes(label = feature), size = 1.7, color = "grey15",
  max.overlaps = 25, min.segment.length = 0, segment.size = 0.2,
  seed = 1)

# ================= Panel B: core KO presence/absence heatmap =================
meta <- read.csv(metapath)
pa   <- read.csv(file.path(indir, "eggnog_ko_presence_absence.csv"),
                 row.names = 1, check.names = FALSE)
core <- intersect(core_ko$feature, colnames(pa))
mat  <- as.matrix(pa[, core])

ord <- meta %>% arrange(match(group, c("seagrass_MAG", "ref", "outgroup")), genome)
mat <- mat[ord$genome, ]

heat <- as.data.frame(mat) %>% rownames_to_column("genome") %>%
  pivot_longer(-genome, names_to = "feature", values_to = "pres") %>%
  ## ★ B fix: switch strip labels to the short version + horizontal orientation
  mutate(lab  = factor(ko_lab[feature],  levels = rev(core_ko$label)),
         side = factor(ko_side_short[feature],
                       levels = c("Seagrass+", "Ref+")),
         genome = factor(genome, levels = ord$genome))

strip <- data.frame(genome = factor(ord$genome, levels = ord$genome),
                    g = factor(ord$group, levels = c("seagrass_MAG", "ref", "outgroup")))

pB_strip <- ggplot(strip, aes(genome, 1, fill = g)) +
  geom_tile() +
  scale_fill_manual(values = c("seagrass_MAG" = "#D95F02", "ref" = "#1B9E77",
                               "outgroup" = "grey60"), name = NULL) +
  theme_void() + theme(legend.position = "top",
                       legend.key.size = unit(2, "mm"),
                       legend.text = element_text(size = 5.5),
                       legend.margin = margin(0, 0, 0, 0))

pB <- ggplot(heat, aes(genome, lab, fill = factor(pres))) +
  geom_tile(color = "grey90", linewidth = 0.1) +
  facet_grid(rows = vars(side), scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c("0" = "grey93", "1" = "grey25"), name = "Presence") +
  labs(title = "B  Core KO presence", x = NULL, y = NULL) +
  th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
             axis.text.y = element_text(size = 5.5),
             strip.text.y = element_text(angle = 0, size = 5.5),  # ★ horizontal + small font, no truncation
             strip.background = element_blank(),
             legend.key.size = unit(2, "mm"),
             legend.position = "right")
pB_full <- pB / pB_strip + plot_layout(heights = c(1, 0.035))

# ================= Panel C1: GCA-2746365 within-genus slope chart =================
gen <- read.csv(file.path(indir, "eggnog_enrichment_genus.csv")) %>%
  mutate(sg_rate = sg_pos / sg_n, ref_rate = ref_pos / ref_n)

desc <- all %>% distinct(feature, description)
c1 <- gen %>% filter(genus == "GCA-2746365", p_adj < 0.05) %>%
  left_join(desc, by = "feature") %>%
  mutate(dir = ifelse(sg_rate > ref_rate, "sg", "ref"),
         ## ★ C1 fix: description truncated to 14 characters + KO number, font size 5
         dlab = paste0(feature, " ",
                       substr(coalesce(as.character(description), ""), 1, 14))) %>%
  group_by(dir) %>% arrange(p, .by_group = TRUE) %>%
  mutate(rank = row_number()) %>% ungroup() %>%
  filter((dir == "sg" & rank <= 8) | (dir == "ref" & rank <= 4)) %>%
  mutate(order = row_number())
stopifnot("C1 has no data; check the genus filter and the p_adj column" = nrow(c1) > 0)
c1 <- c1 %>% mutate(dlab = factor(dlab, levels = dlab[order]))

c1_long <- c1 %>%
  select(dlab, sg_rate, ref_rate, dir) %>%
  pivot_longer(c(sg_rate, ref_rate), names_to = "grp", values_to = "rate") %>%
  mutate(grp = recode(grp, "sg_rate" = "Seagrass (n=9)", "ref_rate" = "Ref (n=34)"))

pC1 <- ggplot(c1_long, aes(rate, dlab)) +
  geom_line(aes(group = dlab), color = "grey25", linewidth = 0.3) +
  geom_point(aes(color = grp, shape = dir), size = 1.5) +
  scale_color_manual(values = c("Seagrass (n=9)" = "#D95F02", "Ref (n=34)" = "#1B9E77"),
                     name = NULL) +
  scale_shape_manual(values = c("sg" = 16, "ref" = 15), guide = "none") +
  labs(title = "C1  Within-genus (GCA-2746365)",
       x = "Presence rate", y = NULL) +
  th + theme(legend.position = "top",
             legend.key.size = unit(2, "mm"),
             axis.text.y = element_text(size = 5))

# ================= Panel C2: core KO x 5 genera direction-support matrix =================
genus_ord <- c("GCA-2746365", "JABDPF01", "Sva-25", "Photobacterium", "SZUA-186")
c2 <- gen %>% filter(feature %in% core_ko$feature) %>%
  mutate(diff = sg_rate - ref_rate,
         lab  = factor(ko_lab[feature], levels = rev(core_ko$label)),
         genus = factor(genus, levels = genus_ord),
         star = case_when(p_adj < 0.05 ~ "*", p < 0.2 ~ "\u00b7", TRUE ~ ""))

pC2 <- ggplot(c2, aes(genus, lab, fill = diff)) +
  geom_tile(color = "white", linewidth = 0.2) +
  geom_text(aes(label = star), size = 2.2, vjust = 0.7) +
  scale_fill_gradient2(low = "#1B9E77", mid = "white", high = "#D95F02",
                       midpoint = 0, limits = c(-1, 1),
                       name = "sg-ref") +
  labs(title = "C2  Direction across genera", x = NULL, y = NULL) +
  th + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 5),
             axis.text.y = element_blank(), axis.ticks.y = element_blank(),
             legend.key.height = unit(5, "mm"),
             legend.key.width  = unit(2, "mm"))

# ================= Panel D: RGI =================
rgi_load <- read.csv(file.path(indir, "rgi_amr_per_genome.csv")) %>%
  filter(group != "outgroup") %>%
  mutate(group = factor(group, levels = c("seagrass_MAG", "ref"),
                        labels = c("Seagrass", "Reference")))

pv_raw  <- wilcox.test(n_ps ~ group, data = rgi_load)$p.value
pv_norm <- wilcox.test(AMR_per_Mb ~ group, data = rgi_load)$p.value

## ★ D1 fix: x-axis labels at size 5 (originally Seagrass/Reference were squeezed together), p-value pulled inside the plot
## box_theme defined once, placed before pD1a (replacing the original two occurrences)
box_theme <- th + theme(
  axis.text.x = element_text(size = 5),
  legend.position = "none",
  ## ★ y-axis title close to the axis
  axis.title.y = element_text(size = 6.5, margin = margin(r = 1)))

pD1a <- ggplot(rgi_load, aes(group, n_ps, fill = group)) +
  stat_boxplot(geom = "errorbar", width = 0.2, linewidth = 0.3, color = "black") + 
  geom_boxplot(outlier.shape = NA, width = 0.5, alpha = 0.7,
               linewidth = 0.3) +
  geom_jitter(width = 0.06, size = 0.3, alpha = 0.9, color = "black") +
  scale_fill_manual(values = c("#D95F02", "#1B9E77")) +
  labs(title = "D1a  Raw PS hits*", y = "PS hits per genome", x = NULL) +
  box_theme +                                                    # <- referenced only, no longer assigned
  annotate("text", x = 1.5, y = max(rgi_load$n_ps) * 0.98,
           label = sprintf("p = %.3f*", pv_raw), size = 2)

pD1b <- ggplot(rgi_load, aes(group, AMR_per_Mb, fill = group)) +
  stat_boxplot(geom = "errorbar", width = 0.2, linewidth = 0.3, color = "black") + 
  geom_boxplot(outlier.shape = NA, width = 0.5, alpha = 0.7,
               linewidth = 0.3) +
  geom_jitter(width = 0.06, size = 0.3, alpha = 0.9, color = "black") +
  scale_fill_manual(values = c("#D95F02", "#1B9E77")) +
  labs(title = "D1b  Size-normalized", y = "AMR hits per Mb", x = NULL) +
  box_theme +
  annotate("text", x = 1.5, y = max(rgi_load$AMR_per_Mb) * 0.98,
           label = sprintf("p = %.2f %s", pv_norm,
                           ifelse(pv_norm < 0.05, "*", "ns")), size = 2)

pD1 <- pD1a | pD1b

# ---- D2: AMR enrichment bar chart + † clinical-class markers ----
rgi_enr <- read.csv(file.path(indir, "rgi_enrichment_all.csv")) %>%
  mutate(sg_rate = sg_pos / sg_n, ref_rate = ref_pos / ref_n) %>%
  filter(p_adj < 0.05)

clinical_kw <- paste(c("colistin","polymyxin","bacitracin","penam","cephalospor",
                       "macrol","tetracycl","phenicol","quinol","aminoglycos","rifamycin",
                       "glycopept","streptogram","lincosam","fusidic","sulfon","trimethoprim"),
                     collapse = "|")
rgi_enr <- rgi_enr %>%
  mutate(cat = ifelse(str_detect(tolower(feature), clinical_kw),
                      "Clinical antibiotic class",
                      "Other (natural-product associated)"))
print(rgi_enr %>% select(feature, cat) %>% distinct())  # <-- cross-check the classification table

rgi_enr <- rgi_enr %>%
  mutate(feat = paste0(level, ": ", substr(feature, 1, 24),
                       ifelse(cat == "Clinical antibiotic class", " \u2020", "")),
         feat = factor(feat, levels = feat[order(cat, -(sg_rate - ref_rate))]))

d_long <- rgi_enr %>%
  select(feat, sg_rate, ref_rate) %>%
  pivot_longer(c(sg_rate, ref_rate), names_to = "grp", values_to = "rate") %>%
  mutate(grp = recode(grp, "sg_rate" = "Seagrass", "ref_rate" = "Reference"))

pD2 <- ggplot(d_long, aes(rate, feat)) +
  geom_col(aes(fill = grp), position = "dodge", width = 0.7,
           linewidth = 0.1) +
  scale_fill_manual(values = c("Seagrass" = "#D95F02", "Reference" = "#1B9E77"),
                    name = NULL) +
  scale_x_continuous(labels = scales::percent,
                     expand = expansion(mult = c(0, 0.05))) +    # <- keep only this one
  labs(title = "D2  AMR feature enrichment",
       x = "Presence rate   (\u2020 = clinical class)", y = NULL) +
  th + theme(legend.position = "top",
             legend.key.size = unit(2, "mm"),
             axis.text.y = element_text(size = 5.5),
             plot.margin = margin(2, 2, 2, 8, "mm"))

# ================= Assemble: 2 cols x 3 rows (original layout unchanged) =================
fig <- (pA + pB_full) / (pC1 + pC2) / (pD1 + pD2) +
  plot_layout(heights = c(1.15, 1, 0.9)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 8))

tryCatch({
  ggsave(file.path(outdir, "fig_functional.pdf"), fig,
         width = 220, height = 280, units = "mm")
  ggsave(file.path(outdir, "fig_functional.png"), fig,
         width = 220, height = 280, units = "mm", dpi = 300)
  cat("✅ Combined figure saved\n")
}, error = function(e) cat("❌ Combined figure:", conditionMessage(e), "\n"))

# Save individual panels
panels <- list(A = pA, C1 = pC1, C2 = pC2, D1 = pD1, D2 = pD2)
for (pnm in names(panels)) {
  tryCatch(
    ggsave(file.path(outdir, paste0("panel_", pnm, ".pdf")),
           panels[[pnm]], width = 100, height = 90, units = "mm"),
    error = function(e) cat("❌ panel", pnm, ":", conditionMessage(e), "\n"))
}
ggsave(file.path(outdir, "panel_B.pdf"), pB_full,
       width = 180, height = 80, units = "mm")

cat("Done ->", outdir, "\n")

# Raw counts differ (p = 0.006) but are driven by MAG completeness
# (rho = 0.76); after size normalization the difference is abolished.
