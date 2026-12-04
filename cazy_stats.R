# ============================================================
# cazy_plots.R -- CAZy module plotting (main figure + supplementary figure)
# Input: four csv files under results/analysis_and_plot/cazy_stats/
# Output: Figs/cazy_main.pdf/.png, Figs/cazy_S_contribution.pdf/.png
# ============================================================
library(tidyverse)
library(cowplot)
library(patchwork)

dir.create("Figs", showWarnings = FALSE)
STHEME <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92"),
        legend.position  = "none")
COL_SG <- "#E69F00"; COL_REF <- "#4DAF4A"; COL_NA <- "grey55"

# ---------- 0) Read ----------
enr    <- read_csv("results/analysis_and_plot/cazy_stats/cazy_enrichment.csv")
rich   <- read_csv("results/analysis_and_plot/cazy_stats/cazy_richness.csv")
contrib<- read_csv("results/analysis_and_plot/cazy_stats/ref_side_genus_contribution.csv")
bygen  <- read_csv("results/analysis_and_plot/cazy_stats/cazy_enrichment_by_genus.csv")

# ---------- 1) Family functional annotation (only label the storytelling ones, the rest go to other) ----------
fam_note <- c(
  GT5 = "Starch/glycogen synthase",   GT35 = "Glycogen phosphorylase",
  GH77= "4-alpha-glucanotransferase", CBM48= "Starch-binding module",
  GH13= "Alpha-amylase",              GH57 = "Alpha-amylase (fam.57)",
  GH6 = "Cellulase (rare in bacteria)",GT81= "Glycosyltransferase 81",
  GH18= "Chitinase",  GH20 = "Beta-hexosaminidase",
  AA10= "LPMO (crystalline polysac.)",CBM5 = "Chitin/cellulose-binding",
  CBM73="Cellulose-binding", GH102= "Endo-beta-N-acetylglucosamidase",
  GH94= "Phosphorylase", GH63 = "Alpha-glucosidase-related",
  GH8 = "Cellulase/chitinase-related", PL8 = "Pectin/sulfated PS lyase",
  GH31= "Alpha-glucosidase", GT1  = "Glycosyltransferase 1")
fam_mod <- c(
  GT5="Starch/glycogen", GT35="Starch/glycogen", GH77="Starch/glycogen",
  CBM48="Starch/glycogen", GH13="Starch/glycogen", GH57="Starch/glycogen",
  GH6="Cellulose", GT81="Starch/glycogen",
  GH18="Chitin/crystalline", GH20="Chitin/crystalline", AA10="Chitin/crystalline",
  CBM5="Chitin/crystalline", CBM73="Chitin/crystalline", GH102="Chitin/crystalline",
  GH94="Other", GH63="Other", GH8="Other", PL8="Other", GH31="Other", GT1="Other")

# Determine "whether Photobacterium-driven" (>90% of reference-side positives come from that genus)
pb_driven <- contrib %>%
  filter(genus == "Photobacterium") %>%
  group_by(family) %>% summarise(share = sum(share)) %>%
  filter(share > 0.9) %>% pull(family)

# ============================================================
# Panel A -- enrichment lollipop (families with FDR<0.15, sorted by diff)
# ============================================================
dA <- enr %>%
  filter(p_adj < 0.15) %>%
  mutate(module = fam_mod[family],
         note   = fam_note[family],
         pb     = family %in% pb_driven,
         sig    = case_when(p_adj < 0.05 ~ "FDR<0.05",
                            TRUE         ~ "0.05<=FDR<0.15"),
         direction = if_else(diff > 0, "Seagrass-enriched", "Reference-enriched")) %>%
  arrange(diff) %>%
  mutate(family = factor(family, levels = family))

pA <- ggplot(dA, aes(diff, family, colour = direction, shape = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_segment(aes(x = 0, xend = diff, yend = family), linewidth = 0.4,
               colour = "grey70") +
  geom_point(size = 3) +
  geom_text(aes(label = ifelse(pb, "Pb*", "")), hjust = -0.4, size = 3,
            colour = "grey30", fontface = "italic") +
  scale_colour_manual(values = c("Seagrass-enriched"   = COL_SG,
                                 "Reference-enriched"  = COL_REF)) +
  scale_shape_manual(values = c("FDR<0.05" = 16, "0.05<=FDR<0.15" = 1)) +
  labs(x = "Carrier-rate difference (seagrass \u2212 reference)",
       y = NULL, shape = NULL, colour = NULL,
       title = "A  CAZy family enrichment (global)") +
  annotate("text", x = max(dA$diff)*0.5, y = 1.2, size = 3, fontface = "italic",
           label = "Pb* : >90% reference-side carriers are Photobacterium") +
  STHEME

# ============================================================
# Panel B -- richness ~ genome size scatter (explains the richness difference)
# ============================================================
dB <- rich %>%
  mutate(group = recode(group, seagrass_MAG = "Seagrass MAG", ref = "Reference")) %>%
  mutate(group = factor(group, c("Seagrass MAG", "Reference")))
fit <- lm(cazy_richness ~ log2(genome_size_Mb), dB)

pB <- ggplot(dB, aes(genome_size_Mb, cazy_richness, colour = group, fill = group)) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey40", fill = "grey85") +
  geom_point(size = 2, alpha = .8, shape = 21, colour = "black", stroke = .3) +
  scale_colour_manual(values = c(COL_SG, COL_REF)) +
  scale_fill_manual(values = c(COL_SG, COL_REF)) +
  annotate("text", x = max(dB$genome_size_Mb), y = min(dB$cazy_richness),
           hjust = 1, vjust = 0, size = 3.2,
           label = sprintf("richness ~ log2(size), R2=%.2f\ngroup effect ns (p=0.083)",
                           summary(fit)$r.squared)) +
  labs(x = "Genome size (Mb)", y = "CAZy families per genome", colour = NULL, fill = NULL,
       title = "B  Richness explained by genome size") +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())

# ============================================================
# Panel C -- starch module within-genus direction (family x genus, sg vs ref carrier rates)
# ============================================================
starch <- c("GT5","GT35","GH77","CBM48","GH81" = "GT81","GH13","GH6","GH57")
dC <- bygen %>%
  filter(family %in% fam_mod[fam_mod == "Starch/glycogen"] | family %in% c("GH6","GH57")) %>%
  mutate(sg_rate = sg_pos/sg_n, ref_rate = ref_pos/ref_n,
         label = sprintf("%s (%d vs %d)", genus, sg_pos, ref_pos)) %>%
  mutate(family = factor(family, levels = rev(names(fam_mod[fam_mod %in% unique(family)]))))

pC <- ggplot(dC, aes(sg_rate, ref_rate, colour = p < 0.05)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 2.6, shape = 16) +
  ggrepel::geom_text_repel(aes(label = label), size = 2.6, show.legend = FALSE,
                           max.overlaps = 20, segment.colour = "grey70") +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "#D62728"),
                      labels = c(`FALSE` = "ns", `TRUE` = "p<0.05")) +
  scale_x_continuous(limits = c(0,1.05), expand = c(0,0)) +
  scale_y_continuous(limits = c(0,1.05), expand = c(0,0)) +
  labs(x = "Carrier rate, seagrass MAGs (within genus)",
       y = "Carrier rate, references (within genus)", colour = NULL,
       title = "C  Starch module: within-genus comparison") +
  STHEME + theme(legend.position = c(.8, .12))

# ============================================================
# Panel D -- reference-side genus contribution stacking (significant families)
# ============================================================
dD <- contrib %>%
  semi_join(enr %>% filter(p_adj < 0.05), by = "family") %>%
  mutate(pb = genus == "Photobacterium",
         genus_lab = if_else(pb, "Photobacterium", "Other genera")) %>%
  group_by(family) %>% mutate(share = share / sum(share)) %>% ungroup() %>%
  mutate(family = factor(family, levels = rev(sort(unique(family)))))

pD <- ggplot(dD, aes(family, share, fill = genus_lab)) +
  geom_col(width = .7, colour = "white", linewidth = .2) +
  coord_flip() +
  scale_fill_manual(values = c(Photobacterium = "#377EB8", `Other genera` = "grey80")) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Share of reference-side carriers", fill = NULL,
       title = "D  Genus contribution (reference side)") +
  STHEME + theme(legend.position = "top")

# ============================================================
# Assembled figure output
# ============================================================
fig <- (pA | pB) / (pC | pD) +
  plot_annotation(tag_levels = NULL) &
  theme(plot.title = element_text(face = "bold", size = 11))
ggsave("Figs/cazy_main.pdf", fig, width = 11, height = 8.5)
ggsave("Figs/cazy_main.png", fig, width = 11, height = 8.5, dpi = 300)

# ---------- Supplementary figure: heatmap of all 75 families (top var + module annotation) ----------
mat <- read_csv("results/analysis_and_plot/functional/eggnog_cazy_presence_absence.csv") %>%
  rename(genome = 1)
key <- rich %>% mutate(genome = rownames(rich))  # rich already contains genus/group
mt  <- mat %>%
  pivot_longer(-genome, names_to = "family", values_to = "present") %>%
  inner_join(rich %>% select(genome, genus, group), by = "genome") %>%
  filter(group != "outgroup") %>%
  mutate(group = recode(group, seagrass_MAG = "Seagrass", ref = "Reference"),
         group = factor(group, c("Seagrass","Reference")))
# Only plot families with FDR<0.15; genomes sorted by group+genus
fams <- enr %>% filter(p_adj < 0.15) %>% pull(family)
ord_g <- mt %>% distinct(genome, group, genus) %>%
  arrange(group, genus) %>% mutate(.id = row_number())
pS <- mt %>% filter(family %in% fams) %>%
  left_join(ord_g, by = c("genome","group","genus")) %>%
  ggplot(aes(reorder(genome, .id), factor(family, levels = rev(fams)), fill = factor(present))) +
  geom_tile(colour = "grey85", linewidth = .2) +
  scale_fill_manual(values = c("0" = "grey95", "1" = COL_SG),
                    labels = c("0"="absent","1"="present")) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = NULL, fill = NULL,
       title = "S  CAZy differential families, per genome") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.grid = element_blank(), strip.background = element_rect(fill = "grey92"),
        legend.position = "top")
ggsave("Figs/cazy_S_heatmap.pdf", pS, width = 10, height = 5.5)
ggsave("Figs/cazy_S_heatmap.png", pS, width = 10, height = 5.5, dpi = 300)

cat("Done -> Figs/cazy_main.pdf|.png, Figs/cazy_S_heatmap.pdf|.png\n")
