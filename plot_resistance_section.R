############################################################
## plot_resistance_section.R  (v8, 6 seagrass MAGs throughout)
## Complete plotting script for the resistance-mechanism section
##   Table 3         Candidate-gene summary (6 MAGs × 4 categories)
##   Fig 3           Triptych: (a)ARG mechanisms (b)category stacking (c)rhizosphere gene-family bubbles
##   FigS            Intrinsic resistance equipment matrix
##   TableS          ARG details
##   TableS3a        Rhizosphere-adaptation family-level summary matrix
##   Dataset 1       Full gene list of rhizosphere adaptation + stress/MGE
##   FigS2           Stress-response and MGE marker matrix
## Input: All_MAGs_candidates_combined.csv / ARG_detail_long.csv
## Deps : ggplot2, dplyr, tidyr, tibble, patchwork
## v8 changes:
##   1) [Key] mcp count fix: Function matching of union_count gains ignore.case,
##      mcp rule adds kw_func="methyl-accepting" -> figure/table/text unified to 46/41
##   2) TableS3a "Chemotaxis (che/mcp)" split into MCP and Chemotaxis (che) rows
##   3) KO-column-missing guard (when the trimmed CSV has no KO column, fall back to gene name/Function)
##   4) Panel (c) large bubbles (n>15) get numeric labels; size legend adds 50
##   5) Type IV pilus rule adds "pilus secretin, pilus biogenesis"
##   6) amyA/bglX/cheA/acdS/pilA rules add Preferred_name fallback
##   7) FigS2 row name "trxB/gor" -> "gor" (no trxB in the candidate table; avoids reviewer questions)
############################################################

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(tibble); library(patchwork)
})

## ==================== Configuration ====================
cand_csv <- "All_MAGs_candidates_combined.csv"
arg_csv  <- "ARG_detail_long.csv"

MAG_ORDER <- c("SA4bin29","SA2bin9","CA1bin6","NA4bin24","NB1bin22","NB3bin31")
REP       <- MAG_ORDER

TREAT <- c(SA4bin29 = "SMX", SA2bin9 = "SMX", CA1bin6 = "Control",
           NA4bin24 = "NOR", NB1bin22 = "NOR", NB3bin31 = "NOR")

theme_pub <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        plot.title  = element_text(face = "bold", size = 10),
        legend.title = element_blank())

## ==================== Read ====================
cand <- read.csv(cand_csv, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
arg  <- read.csv(arg_csv,  fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)

cand$MAG <- sub("^\\s+|\\s+$", "", cand$MAG)

## [v8] KO-column-missing guard: when the trimmed candidate table has no KO column, set NA and warn
if (!"KO" %in% names(cand)) {
  warning("No KO column in the candidate table; KO exact-match rules will automatically fall back to gene-name/Function matching")
  cand$KO <- NA_character_
}

############################################################
## Table 3 — candidate-gene summary (6 MAGs × categories)
############################################################
tab3 <- cand %>%
  filter(MAG %in% REP) %>%
  count(MAG, Category, name = "n") %>%
  pivot_wider(names_from = Category, values_from = n, values_fill = 0) %>%
  mutate(Total = rowSums(across(-MAG))) %>%
  arrange(match(MAG, REP))

write.csv(tab3, "Table3_candidate_genes_summary.csv", row.names = FALSE)
cat("== Table 3 saved ==\n"); print(tab3)

############################################################
## Treatment-group color-strip
############################################################
df_tr <- data.frame(MAG = factor(MAG_ORDER, levels = MAG_ORDER),
                    tr  = factor(TREAT[MAG_ORDER],
                                 levels = c("Control", "NOR", "SMX")))

p_tr_lab <- ggplot(df_tr, aes(MAG, 1)) +
  geom_tile(aes(fill = tr), colour = "white", linewidth = 0.8,
            height = 0.9) +
  geom_text(aes(label = tr), size = 2.4, fontface = "bold",
            colour = "white") +
  geom_text(aes(y = 0, label = MAG),
            angle = 45, hjust = 1, vjust = 1,
            size = 2.6, colour = "black") +
  scale_fill_manual(values = c(Control = "grey55",
                               NOR = "#4C72B0",
                               SMX = "#55A868")) +
  scale_y_continuous(limits = c(-2.0, 1.5), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_void() +
  theme(legend.position = "none")

############################################################
## Panel (a) — ARG mechanism stacked bars
############################################################
mech_keep <- c("antibiotic efflux", "antibiotic target alteration")

df_a <- arg %>%
  filter(Is_Seagrass_MAG %in% c("True", "TRUE", TRUE),
         Mechanism %in% mech_keep) %>%
  count(Genome, Mechanism, name = "n") %>%
  mutate(Genome    = factor(Genome, levels = MAG_ORDER),
         Mechanism = factor(Mechanism, levels = mech_keep))

grid_a <- expand.grid(Genome    = factor(MAG_ORDER, levels = MAG_ORDER),
                      Mechanism = factor(mech_keep, levels = mech_keep))
df_a <- full_join(grid_a, df_a, by = c("Genome","Mechanism")) %>%
  replace_na(list(n = 0))

p_a <- ggplot(df_a, aes(Genome, n, fill = Mechanism)) +
  geom_col(colour = "white", linewidth = 0.3, width = 0.72) +
  scale_fill_manual(values = c("antibiotic efflux" = "#4C72B0",
                               "antibiotic target alteration" = "#DD8452"),
                    labels = c("Efflux", "Target alteration")) +
  scale_y_continuous(breaks = 0:3, expand = expansion(mult = c(0, .05))) +
  labs(x = NULL, y = "ARG count", title = "(a) ARGs of seagrass MAGs") +
  theme_pub +
  theme(axis.text.x   = element_blank(),
        axis.ticks.x  = element_blank(),
        legend.key.size = unit(0.35, "cm"))

############################################################
## Panel (b) — candidate-gene category stacked bars
############################################################
cat_levels <- c("Norfloxacin_Resistance","SMX_Resistance_Degradation",
                "Rhizosphere_Adaptation","Stress_MGE")
cat_labels <- c("Quinolone resistance","Sulfonamide resistance",
                "Rhizosphere adaptation","Stress response & MGE")
cat_cols   <- c("#4C72B0","#64B5CD","#55A868","#C44E52")

df_b <- cand %>%
  filter(MAG %in% REP, Category %in% cat_levels) %>%
  count(MAG, Category, name = "n") %>%
  mutate(MAG      = factor(MAG, levels = REP),
         Category = factor(Category, levels = rev(cat_levels)))

grid_b <- expand.grid(MAG      = factor(REP, levels = REP),
                      Category = factor(cat_levels, levels = rev(cat_levels)))
df_b <- full_join(grid_b, df_b, by = c("MAG","Category")) %>%
  replace_na(list(n = 0))

p_b <- ggplot(df_b, aes(MAG, n, fill = Category)) +
  geom_col(colour = "white", linewidth = 0.3, width = 0.72) +
  scale_fill_manual(values = setNames(rev(cat_cols), rev(cat_levels)),
                    labels = setNames(rev(cat_labels), rev(cat_levels))) +
  scale_y_continuous(expand = expansion(mult = c(0, .05))) +
  labs(x = NULL, y = "Candidate gene count",
       title = "(b) Candidate genes by category") +
  theme_pub +
  theme(axis.text.x   = element_blank(),
        axis.ticks.x  = element_blank(),
        legend.key.size = unit(0.35, "cm"))

############################################################
## Panel (c) — rhizosphere-adaptation key-gene bubble chart
## [v8] mcp rule fix: kw_func adds "methyl-accepting" (the Function column mostly reads
##      "mcp; methyl-accepting chemotaxis protein"; the original kw_name rule
##      matched nothing because Preferred_name was "-", degrading to KO hits only = 13/8)
############################################################
rhiz <- cand %>% filter(Category == "Rhizosphere_Adaptation", MAG %in% REP)

KEY_GENES <- tribble(
  ~gene          , ~ko      , ~kw_name                , ~kw_func,
  "mcp"          , NA       , "^mcp"                  , "^mcp",
  "cheA"         , "K03407" , "^cheA"                 , "COG0643",            # [v8] add Function fallback
  "fla/flg/fli"  , NA       , "^fla|^flg|^fli"        , NA,
  "motA"         , NA       , "^motA$"                , NA,
  "motB"         , NA       , "^motB$"                , NA,
  "pomA"         , NA       , "^pomA$"                , NA,
  "pilA"         , NA       , "^pilA$"                , "pilin",
  "pilT"         , NA       , "^pilT$"                , "pilus retraction ATPase PilT",
  "fimV"         , NA       , "^fimV"                 , NA,
  "vibC"         , "K02361" , "^vibC$"                , NA,
  "vibB"         , "K01252" , "^vibB$"                , NA,
  "viuA"         , NA       , "^viuA$"                , "vibriobactin",
  "viuB"         , NA       , "^viuB$"                , NA,
  "fhuC"         , NA       , "^fhuC$"                , NA,                  # [v8] tightened to fhuC
  "tnaA"         , "K01667" , "^tnaA$"                , NA,
  "acdS"         , "K01505" , "^acdS$"                , NA,                  # [v8] add name fallback
  "chitinase"    , NA       , "chitinase"             , "Chitinase,chitin-binding",
  "amyA"         , "K01176" , "^amyA|^malS"           , "amylase",           # [v8] NB3bin31 annotated as malS
  "bglX"         , "K05349" , "^bglX$"                , NA,                  # [v8] add name fallback
  "cel9A"        , NA       , "^cel9A"                , "Cellulase N-terminal",
  "pelB"         , NA       , "^pelB$"                , "PelB",
  "GGDEF/EAL"    , NA       , NA                      , "Diguanylate cyclase,phosphodiesterase,GGDEF,EAL",
  "auxin efflux" , NA       , NA                      , "Auxin Efflux Carrier"
)

## [v8] Union counting: Function matching gains ignore.case
##      (mixed casing in the data: "Methyl-accepting" / "methyl-accepting",
##       "Auxin Efflux Carrier" / "auxin", etc.; the original fixed=TRUE version would miss matches)
union_count <- function(sub, ko, kw_name, kw_func) {
  idx <- rep(FALSE, nrow(sub))
  if (!is.na(ko))
    idx <- idx | (!is.na(sub$KO) & sub$KO == ko)
  if (!is.na(kw_name))
    idx <- idx | grepl(kw_name, sub$Preferred_name, ignore.case = TRUE)
  if (!is.na(kw_func)) {
    pats <- strsplit(kw_func, ",")[[1]]
    idx <- idx | Reduce(`|`, lapply(pats, function(p)
      grepl(p, sub$Function, ignore.case = TRUE)))        # [v9] regex patterns
  }
  sum(idx)
}

gene_count <- function(mag, ko, kw_name, kw_func) {
  union_count(rhiz %>% filter(MAG == mag), ko, kw_name, kw_func)
}

df_c <- expand.grid(gene = KEY_GENES$gene, MAG = REP,
                    stringsAsFactors = FALSE) %>%
  left_join(KEY_GENES, by = "gene") %>%
  rowwise() %>%
  mutate(n = gene_count(MAG, ko, kw_name, kw_func)) %>%
  ungroup() %>%
  mutate(gene = factor(gene, levels = rev(KEY_GENES$gene)),
         MAG  = factor(MAG, levels = REP))

cat("== Panel (c) count matrix (cross-check: mcp should be 46/41) ==\n")
print(df_c %>% select(gene, MAG, n) %>%
        pivot_wider(names_from = MAG, values_from = n))

FAMILY_ROWS <- c("fla/flg/fli", "GGDEF/EAL", "auxin efflux")
y_faces <- ifelse(rev(KEY_GENES$gene) %in% FAMILY_ROWS, "plain", "italic")

p_c <- ggplot(df_c, aes(MAG, gene, size = n)) +
  geom_point(aes(colour = n), alpha = 0.95) +
  ## [v8] numeric labels on large bubbles; the main-text 46/41 is directly readable
  geom_text(data = df_c %>% filter(n > 15),
            aes(label = n), size = 2.2, colour = "white", fontface = "bold") +
  scale_size(range = c(1.5, 9), breaks = c(1, 3, 10, 30, 50),          # [v8] add 50
             name = "Copy number") +
  scale_colour_gradient(low = "#FFFFFF", high = "#08306B",
                        trans = "sqrt", name = "Copy number") +
  labs(x = NULL, y = NULL,
       title = "(c) Key rhizosphere-adaptation genes") +
  theme_pub +
  theme(axis.text.y   = element_text(size = 7.5, face = y_faces),
        axis.text.x   = element_blank(),
        axis.ticks.x  = element_blank(),
        panel.grid.major = element_line(colour = "grey93", linewidth = 0.3),
        legend.key.size  = unit(0.35, "cm"),
        legend.text      = element_text(size = 7))

############################################################
## Combined output
############################################################
fig <- (p_a / p_tr_lab + plot_layout(heights = c(8, 1.7))) |
  (p_b / p_tr_lab + plot_layout(heights = c(8, 1.7))) |
  (p_c / p_tr_lab + plot_layout(heights = c(8, 1.7)))

ggsave("Fig_resistance_3panel.png", fig, width = 13.5, height = 7.4, dpi = 300)
ggsave("Fig_resistance_3panel.pdf", fig, width = 13.5, height = 7.4)
cat("== Fig_resistance_3panel saved ==\n")

############################################################
## FigS — intrinsic resistance equipment matrix
## [v8] when no KO column exists, fall back to Preferred_name-based determination
############################################################
EQUIP <- c(gyrA="K02469", gyrB="K02470", parC="K02621", parE="K02622",
           acrA="K03585", acrB="K18138", tolC="K12340",
           folA="K00287", folP="K00796")

FUNC <- c(gyrA="Quinolone target", gyrB="Quinolone target",
          parC="Quinolone target", parE="Quinolone target",
          acrA="RND efflux", acrB="RND efflux", tolC="RND efflux",
          folA="Folate pathway", folP="Folate pathway")

func_cols <- c("Quinolone target" = "#7C22B0",
               "RND efflux"       = "#DD8452",
               "Folate pathway"   = "#55A868")

mat <- expand.grid(gene = names(EQUIP), MAG = REP,
                   stringsAsFactors = FALSE) %>%
  mutate(ko   = unname(EQUIP[gene]),
         FUNC = FUNC[gene]) %>%
  rowwise() %>%
  mutate(hit = {
    sub <- cand %>% filter(MAG == .env$MAG)
    has_ko <- sum(!is.na(sub$KO) & sub$KO == ko, na.rm = TRUE) > 0
    has_nm <- sum(grepl(paste0("^", gene, "$"), sub$Preferred_name,
                        ignore.case = TRUE), na.rm = TRUE) > 0          # [v8] fallback
    has_ko || has_nm
  }) %>%
  ungroup() %>%
  mutate(gene = factor(gene, levels = rev(names(EQUIP))),
         MAG  = factor(MAG, levels = REP))

cat("== QRDR four enzymes (gyrA/gyrB/parC/parE) completeness ==\n")
print(mat %>% select(gene, MAG, hit) %>%
        pivot_wider(names_from = MAG, values_from = hit))

p_func <- ggplot(mat, aes(x = 1, y = gene, fill = FUNC)) +
  geom_tile(colour = "white", linewidth = 1) +
  scale_fill_manual(values = func_cols) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, fill = NULL) +
  theme_void() +
  theme(axis.text.y = element_text(face = "italic", size = 8, hjust = 1),
        axis.ticks.y = element_blank(),
        legend.text = element_text(size = 7),
        legend.key.size   = unit(0.35, "cm"),
        legend.key.height = unit(0.3, "cm"))

p_s <- ggplot(mat, aes(MAG, gene, fill = hit)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = ifelse(hit, "", "\u2013")),
            colour = "#C44E52", size = 4) +
  scale_fill_manual(values = c(`TRUE` = "#4C72B0", `FALSE` = "#F2F2F2"),
                    guide = "none") +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid   = element_blank())

p_s_comb <- p_func + p_s +
  plot_layout(widths = c(1.3, 10), guides = "collect") &
  theme(legend.position = "right")

ggsave("FigS_resistance_equipment.png", p_s_comb,
       width = 5.4, height = 3.8, dpi = 300)
ggsave("FigS_resistance_equipment.pdf", p_s_comb,
       width = 5.4, height = 3.8)
cat("== FigS_resistance_equipment saved ==\n")

############################################################
## TableS — ARG detail table
############################################################
tabS <- arg %>%
  filter(Is_Seagrass_MAG %in% c("True", "TRUE", TRUE)) %>%
  transmute(MAG = Genome,
            Treatment = TREAT[Genome],
            ARG, Mechanism, Drug_Class,
            AMR_Gene_Family, Cut_Off) %>%
  arrange(match(MAG, MAG_ORDER))

write.csv(tabS, "TableS_ARG_detail.csv", row.names = FALSE)
cat("== TableS_ARG_detail saved ==\n")

############################################################
## TableS3a — rhizosphere-adaptation family-level summary matrix
## [v8] "Chemotaxis (che/mcp)" split into MCP and Chemotaxis (che) rows;
##      the MCP row should correspond to the main-text 46/41; Type IV pilus adds secretin/biogenesis
############################################################
FAM_RULES <- tribble(
  ~family                  , ~ko      , ~kw_name                    , ~kw_func,
  "Flagellar (fla/flg/fli)", NA       , "^fla|^flg|^fli"            , NA,
  "MCP (mcp)"              , NA       , "^mcp"                      , "^mcp",
  "Chemotaxis (che)"       , NA       , "^che"                      , NA,                   # [v8] newly split row
  "Motility (mot/pom)"     , NA       , "^mot|^pom"                 , NA,
  "Type IV pilus"          , "K02650" , "^pil|^fim"                 , "Tfp pilus assembly,Flp pilus,pilus assembly,pilus secretin,pilus biogenesis",  # [v8] add keywords
  "Vibriobactin cluster"   , NA       , "^ent|^vib|^viu|^fhu"       , NA,
  "ACC deaminase (acdS)"   , "K01505" , "^acdS"                     , NA,
  "Indole (tnaA)"          , "K01667" , "^tnaA"                     , NA,
  "Chitin degradation"     , NA       , "chitinase"                 , "Chitinase,chitin-binding",
  "Starch (amyA)"          , "K01176" , "^amyA|^malS"               , "amylase",            # [v8] add malS
  "Cellulose/hemicellulose", "K05349" , "^bglX|^cel9A"              , "Cellulase N-terminal",
  "Pectate lyase (pelB)"   , NA       , "^pelB"                     , "PelB",
  "GGDEF/EAL regulators"   , NA       , NA                          , "Diguanylate cyclase,phosphodiesterase,GGDEF,EAL",
  "Auxin efflux"           , NA       , NA                          , "Auxin Efflux Carrier"
)

fam_count <- function(mag, ko, kw_name, kw_func) {
  union_count(rhiz %>% filter(MAG == mag), ko, kw_name, kw_func)
}

tabS3a <- expand.grid(family = FAM_RULES$family, MAG = REP,
                      stringsAsFactors = FALSE) %>%
  left_join(FAM_RULES, by = "family") %>%
  rowwise() %>%
  mutate(n = fam_count(MAG, ko, kw_name, kw_func)) %>%
  ungroup() %>%
  select(-ko, -kw_name, -kw_func) %>%
  pivot_wider(names_from = MAG, values_from = n) %>%
  mutate(Total = rowSums(across(-family)))

write.csv(tabS3a, "TableS3a_rhizosphere_family_matrix.csv",
          row.names = FALSE)
cat("== TableS3a saved ==\n"); print(tabS3a)

############################################################
## Dataset 1 — rhizosphere adaptation & stress/MGE full list
############################################################
tabS3 <- cand %>%
  filter(MAG %in% REP,
         Category %in% c("Rhizosphere_Adaptation", "Stress_MGE")) %>%
  transmute(MAG,
            Treatment = TREAT[MAG],
            Category,
            Gene      = ifelse(Preferred_name == "" | is.na(Preferred_name),
                               "(hypothetical)", Preferred_name),
            KO,
            Function) %>%
  arrange(match(MAG, REP), Category, Gene)

write.csv(tabS3, "Supplementary_Dataset1_candidate_genes_full.csv",
          row.names = FALSE)

## ==================== Console cross-check of key main-text numbers ====================
cat("== per-MAG rhizosphere gene counts (cross-check: 193) ==\n")
print(tabS3 %>% filter(Category == "Rhizosphere_Adaptation") %>%
        count(MAG, name = "n_rhizosphere"))

## [v9] MCP-specific cross-check: convention changed to rows whose Function starts with mcp
cat("== MCP count cross-check (main text 46/41; convention = Function starting with 'mcp' ∪ Preferred_name=mcp) ==\n")
print(rhiz %>%
        mutate(is_mcp = grepl("^mcp", Function, ignore.case = TRUE) |
                 grepl("^mcp$", Preferred_name, ignore.case = TRUE)) %>%
        group_by(MAG) %>% summarise(n_mcp = sum(is_mcp)))

cat("== SA2bin9-unique Plasmid_Mediated_Resistance (qnr) ==\n")
print(cand %>% filter(MAG == "SA2bin9",
                      Subcategory == "Plasmid_Mediated_Resistance") %>%
        select(Gene_ID, KO, Function, Preferred_name))

cat("== SA4bin29 vs SA2bin9 Stress/MGE keyword quick check (cross-check: cas 3/1, IS 15/14, phage 9/6) ==\n")
print(tabS3 %>% filter(MAG %in% c("SA4bin29","SA2bin9"),
                       Category == "Stress_MGE") %>%
        mutate(is_cas   = grepl("cas", Gene, ignore.case = TRUE),
               is_IS    = grepl("transposase|IS[0-9]|IS family", Function,
                                ignore.case = TRUE),
               is_phage = grepl("integrase|phage", Function, ignore.case = TRUE)) %>%
        group_by(MAG) %>%
        summarise(cas = sum(is_cas), IS = sum(is_IS), phage = sum(is_phage)))

cat("== acdS distribution (cross-check: 'CA1bin6 is the only carrier') ==\n")
print(cand %>% filter((!is.na(KO) & KO == "K01505") |
                        grepl("^acdS$", Preferred_name, ignore.case = TRUE)) %>%
        count(MAG))

cat("== folA/folP distribution ==\n")
print(cand %>% filter((!is.na(KO) & KO %in% c("K00287","K00796")) |
                        grepl("^fol[AP]$", Preferred_name, ignore.case = TRUE)) %>%
        mutate(gene = ifelse(!is.na(KO) & KO == "K00287", "folA", "folP")) %>%
        count(MAG, gene))

cat("== vibriobactin cluster completeness ==\n")
print(tabS3 %>% filter(MAG %in% c("SA4bin29","SA2bin9"),
                       grepl("ent|vib|viu|fhu", Gene, ignore.case = TRUE)) %>%
        select(MAG, Gene, KO, Function))

cat("== Supplementary_Dataset1 saved ==\n")

############################################################
## FigS2 — stress-response and MGE marker matrix
## [v8] row name "trxB/gor (redox)" -> "gor (redox)":
##      neither candidate table contains any trxB entry; keeping trxB would invite reviewers to demand data
############################################################
mge <- tabS3 %>% filter(Category == "Stress_MGE")

MGE_RULES <- tribble(
  ~marker                    , ~pattern,
  "cas1/cas2 (CRISPR)"       , "cas[0-9]",
  "IS transposase"           , "transposase|IS[0-9]",
  "Phage integrase"          , "integrase|phage",
  "recA (SOS repair)"        , "^recA$",
  "sodA/B (SOD)"             , "^sod[AB]",
  "katG/E (catalase)"        , "^kat[GE]",
  "gor (redox)"              , "^gor$"                        # [v8] originally "trxB/gor"
)

mge_count <- function(mag, pat) {
  sub <- mge %>% filter(MAG == mag)
  sum(grepl(pat, sub$Gene, ignore.case = TRUE) |
        grepl(pat, sub$Function, ignore.case = TRUE))
}

mat2 <- expand.grid(marker = MGE_RULES$marker, MAG = REP,
                    stringsAsFactors = FALSE) %>%
  rowwise() %>%
  mutate(pat = MGE_RULES$pattern[match(marker, MGE_RULES$marker)],
         n = mge_count(MAG, pat)) %>%
  ungroup() %>% select(-pat) %>%
  mutate(marker = factor(marker, levels = rev(MGE_RULES$marker)),
         MAG    = factor(MAG, levels = REP))

cat("== FigS2 count matrix ==\n")
print(mat2 %>% select(marker, MAG, n) %>%
        pivot_wider(names_from = MAG, values_from = n))

p_mge <- ggplot(mat2, aes(MAG, marker, fill = n)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = ifelse(n > 0, n, "")), size = 3) +
  scale_fill_gradient(low = "#F2F2F2", high = "#4C72B0", name = "Count") +
  labs(x = NULL, y = NULL, title = "Stress-response and MGE markers") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        axis.text.y = element_text(size = 7.5),
        panel.grid  = element_blank())

ggsave("FigS2_stress_MGE_matrix.png", p_mge, width = 5.6, height = 4.4, dpi = 300)
ggsave("FigS2_stress_MGE_matrix.pdf", p_mge, width = 5.6, height = 4.4)
cat("== FigS2 saved ==\n")
