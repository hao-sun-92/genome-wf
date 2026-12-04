############################################################
## plot_resistance_section.R  (v8, 全程 6 个 seagrass MAG)
## 耐药机制章节完整出图脚本
##   Table 3         候选基因汇总 (6 MAG × 4 类别)
##   Fig 3           三联图: (a)ARG机制 (b)类别堆积 (c)根际基因家族气泡
##   FigS            内在抗性装备矩阵
##   TableS          ARG 明细
##   TableS3a        根际适应家族级汇总矩阵
##   Dataset 1       根际适应+胁迫MGE 全量基因清单
##   FigS2           胁迫响应与 MGE 标记矩阵
## 输入: All_MAGs_candidates_combined.csv / ARG_detail_long.csv
## 依赖: ggplot2, dplyr, tidyr, tibble, patchwork
## v8 改动:
##   1) [关键] mcp 计数修复: union_count 的 Function 匹配加 ignore.case,
##      mcp 规则补 kw_func="methyl-accepting" -> 图/表/正文统一为 46/41
##   2) TableS3a "Chemotaxis (che/mcp)" 拆为 MCP 与 Chemotaxis (che) 两行
##   3) KO 列缺失保护 (删减列后的 CSV 无 KO 列时按基因名/Function 回退)
##   4) panel(c) 大气泡 (n>15) 加数字标签; size 图例补 50
##   5) Type IV pilus 规则补 "pilus secretin, pilus biogenesis"
##   6) amyA/bglX/cheA/acdS/pilA 规则加 Preferred_name 兜底
##   7) FigS2 行名 "trxB/gor" -> "gor" (候选表中无 trxB, 避免审稿质疑)
############################################################

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(tibble); library(patchwork)
})

## ==================== 配置 ====================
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

## ==================== 读取 ====================
cand <- read.csv(cand_csv, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
arg  <- read.csv(arg_csv,  fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)

cand$MAG <- sub("^\\s+|\\s+$", "", cand$MAG)

## [v8] KO 列缺失保护: 删减列后的候选表无 KO 列时置 NA 并提示
if (!"KO" %in% names(cand)) {
  warning("候选表中无 KO 列, KO 精确匹配规则将自动回退到基因名/Function 匹配")
  cand$KO <- NA_character_
}

############################################################
## Table 3 —— 候选基因汇总 (6 MAG × 类别)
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
## 处理组色块条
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
## Panel (a) —— ARG 机制堆积条形图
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
## Panel (b) —— 候选基因类别堆积条形图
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
## Panel (c) —— 根际适应关键基因 bubble 图
## [v8] mcp 规则修复: kw_func 补 "methyl-accepting" (Function 列多为
##      "mcp; methyl-accepting chemotaxis protein", 原 kw_name 规则
##      因 Preferred_name 为 "-" 而全部落空, 退化为仅 KO 命中 = 13/8)
############################################################
rhiz <- cand %>% filter(Category == "Rhizosphere_Adaptation", MAG %in% REP)

KEY_GENES <- tribble(
  ~gene          , ~ko      , ~kw_name                , ~kw_func,
  "mcp"          , NA       , "^mcp"                  , "^mcp",
  "cheA"         , "K03407" , "^cheA"                 , "COG0643",            # [v8] 加 Function 兜底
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
  "fhuC"         , NA       , "^fhuC$"                , NA,                  # [v8] 收紧为 fhuC
  "tnaA"         , "K01667" , "^tnaA$"                , NA,
  "acdS"         , "K01505" , "^acdS$"                , NA,                  # [v8] 加 name 兜底
  "chitinase"    , NA       , "chitinase"             , "Chitinase,chitin-binding",
  "amyA"         , "K01176" , "^amyA|^malS"           , "amylase",           # [v8] NB3bin31 注释为 malS
  "bglX"         , "K05349" , "^bglX$"                , NA,                  # [v8] 加 name 兜底
  "cel9A"        , NA       , "^cel9A"                , "Cellulase N-terminal",
  "pelB"         , NA       , "^pelB$"                , "PelB",
  "GGDEF/EAL"    , NA       , NA                      , "Diguanylate cyclase,phosphodiesterase,GGDEF,EAL",
  "auxin efflux" , NA       , NA                      , "Auxin Efflux Carrier"
)

## [v8] 并集计数: Function 匹配加 ignore.case
##      (数据中大小写混用: "Methyl-accepting" / "methyl-accepting",
##       "Auxin Efflux Carrier" / "auxin" 等, fixed=TRUE 原版会漏配)
union_count <- function(sub, ko, kw_name, kw_func) {
  idx <- rep(FALSE, nrow(sub))
  if (!is.na(ko))
    idx <- idx | (!is.na(sub$KO) & sub$KO == ko)
  if (!is.na(kw_name))
    idx <- idx | grepl(kw_name, sub$Preferred_name, ignore.case = TRUE)
  if (!is.na(kw_func)) {
    pats <- strsplit(kw_func, ",")[[1]]
    idx <- idx | Reduce(`|`, lapply(pats, function(p)
      grepl(p, sub$Function, ignore.case = TRUE)))        # [v9] 正则模式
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

cat("== Panel (c) 计数矩阵 (核对 mcp 应为 46/41) ==\n")
print(df_c %>% select(gene, MAG, n) %>%
        pivot_wider(names_from = MAG, values_from = n))

FAMILY_ROWS <- c("fla/flg/fli", "GGDEF/EAL", "auxin efflux")
y_faces <- ifelse(rev(KEY_GENES$gene) %in% FAMILY_ROWS, "plain", "italic")

p_c <- ggplot(df_c, aes(MAG, gene, size = n)) +
  geom_point(aes(colour = n), alpha = 0.95) +
  ## [v8] 大气泡加数字标签, 正文 46/41 直接可读
  geom_text(data = df_c %>% filter(n > 15),
            aes(label = n), size = 2.2, colour = "white", fontface = "bold") +
  scale_size(range = c(1.5, 9), breaks = c(1, 3, 10, 30, 50),          # [v8] 补 50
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
## 组合输出
############################################################
fig <- (p_a / p_tr_lab + plot_layout(heights = c(8, 1.7))) |
  (p_b / p_tr_lab + plot_layout(heights = c(8, 1.7))) |
  (p_c / p_tr_lab + plot_layout(heights = c(8, 1.7)))

ggsave("Fig_resistance_3panel.png", fig, width = 13.5, height = 7.4, dpi = 300)
ggsave("Fig_resistance_3panel.pdf", fig, width = 13.5, height = 7.4)
cat("== Fig_resistance_3panel saved ==\n")

############################################################
## FigS —— 内在抗性装备矩阵
## [v8] 无 KO 列时按 Preferred_name 回退判定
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
                        ignore.case = TRUE), na.rm = TRUE) > 0          # [v8] 回退
    has_ko || has_nm
  }) %>%
  ungroup() %>%
  mutate(gene = factor(gene, levels = rev(names(EQUIP))),
         MAG  = factor(MAG, levels = REP))

cat("== QRDR 四酶 (gyrA/gyrB/parC/parE) 完整性 ==\n")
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
## TableS —— ARG 明细表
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
## TableS3a —— 根际适应家族级汇总矩阵
## [v8] "Chemotaxis (che/mcp)" 拆为 MCP 与 Chemotaxis (che) 两行,
##      MCP 行应与正文 46/41 对应; Type IV pilus 补 secretin/biogenesis
############################################################
FAM_RULES <- tribble(
  ~family                  , ~ko      , ~kw_name                    , ~kw_func,
  "Flagellar (fla/flg/fli)", NA       , "^fla|^flg|^fli"            , NA,
  "MCP (mcp)"              , NA       , "^mcp"                      , "^mcp",
  "Chemotaxis (che)"       , NA       , "^che"                      , NA,                   # [v8] 新拆分行
  "Motility (mot/pom)"     , NA       , "^mot|^pom"                 , NA,
  "Type IV pilus"          , "K02650" , "^pil|^fim"                 , "Tfp pilus assembly,Flp pilus,pilus assembly,pilus secretin,pilus biogenesis",  # [v8] 补关键词
  "Vibriobactin cluster"   , NA       , "^ent|^vib|^viu|^fhu"       , NA,
  "ACC deaminase (acdS)"   , "K01505" , "^acdS"                     , NA,
  "Indole (tnaA)"          , "K01667" , "^tnaA"                     , NA,
  "Chitin degradation"     , NA       , "chitinase"                 , "Chitinase,chitin-binding",
  "Starch (amyA)"          , "K01176" , "^amyA|^malS"               , "amylase",            # [v8] 补 malS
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
## Dataset 1 —— 根际适应 & 胁迫/MGE 全量清单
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

## ==================== 控制台核对正文关键数字 ====================
cat("== per-MAG rhizosphere gene counts (核对 193) ==\n")
print(tabS3 %>% filter(Category == "Rhizosphere_Adaptation") %>%
        count(MAG, name = "n_rhizosphere"))

## [v9] MCP 专项核对: 口径改为 Function 以 mcp 开头的行
cat("== MCP 计数核对 (正文 46/41; 口径 = Function 以 'mcp' 开头 ∪ Preferred_name=mcp) ==\n")
print(rhiz %>%
        mutate(is_mcp = grepl("^mcp", Function, ignore.case = TRUE) |
                 grepl("^mcp$", Preferred_name, ignore.case = TRUE)) %>%
        group_by(MAG) %>% summarise(n_mcp = sum(is_mcp)))

cat("== SA2bin9 独有 Plasmid_Mediated_Resistance (qnr) ==\n")
print(cand %>% filter(MAG == "SA2bin9",
                      Subcategory == "Plasmid_Mediated_Resistance") %>%
        select(Gene_ID, KO, Function, Preferred_name))

cat("== SA4bin29 vs SA2bin9 Stress/MGE 关键词速查 (核对 cas 3/1, IS 15/14, phage 9/6) ==\n")
print(tabS3 %>% filter(MAG %in% c("SA4bin29","SA2bin9"),
                       Category == "Stress_MGE") %>%
        mutate(is_cas   = grepl("cas", Gene, ignore.case = TRUE),
               is_IS    = grepl("transposase|IS[0-9]|IS family", Function,
                                ignore.case = TRUE),
               is_phage = grepl("integrase|phage", Function, ignore.case = TRUE)) %>%
        group_by(MAG) %>%
        summarise(cas = sum(is_cas), IS = sum(is_IS), phage = sum(is_phage)))

cat("== acdS 分布 (核对 'CA1bin6 是唯一携带者') ==\n")
print(cand %>% filter((!is.na(KO) & KO == "K01505") |
                        grepl("^acdS$", Preferred_name, ignore.case = TRUE)) %>%
        count(MAG))

cat("== folA/folP 分布 ==\n")
print(cand %>% filter((!is.na(KO) & KO %in% c("K00287","K00796")) |
                        grepl("^fol[AP]$", Preferred_name, ignore.case = TRUE)) %>%
        mutate(gene = ifelse(!is.na(KO) & KO == "K00287", "folA", "folP")) %>%
        count(MAG, gene))

cat("== vibriobactin 簇完整性 ==\n")
print(tabS3 %>% filter(MAG %in% c("SA4bin29","SA2bin9"),
                       grepl("ent|vib|viu|fhu", Gene, ignore.case = TRUE)) %>%
        select(MAG, Gene, KO, Function))

cat("== Supplementary_Dataset1 saved ==\n")

############################################################
## FigS2 —— 胁迫响应与 MGE 标记矩阵
## [v8] 行名 "trxB/gor (redox)" -> "gor (redox)":
##      两份候选表全文均无 trxB 条目, 保留 trxB 会被审稿人要求出示数据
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
  "gor (redox)"              , "^gor$"                        # [v8] 原 "trxB/gor"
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

cat("== FigS2 计数矩阵 ==\n")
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
