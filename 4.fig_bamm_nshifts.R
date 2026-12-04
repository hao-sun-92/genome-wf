#!/usr/bin/env Rscript
# fig_bamm_nshifts.R — BAMM shift-count posterior distribution + diagnostics table (final v3)
# v2→v3:
#   1. ESS now uses coda::effectiveSize (BAMMtools does not export effectiveSampleSize;
#      the ESS in v1/v2 was always NA passing silently)
#   2. The ess_ok criterion hard-rejects NA
#   3. Poisson prior dashed line gets group=1 (fixes the "each group has one observation" warning)
#   4. P0/histogram keep the getEventData(burnin=0.25) pipeline, same source as Table S14
suppressMessages({library(ggplot2); library(patchwork); library(BAMMtools)
  library(ape); library(coda)})

base   <- "E:/Linux_wf/1.2026"
dirs   <- c(Photobacterium = "0.Photobacterium/P_round2_results",
            GCA            = "1.GCA-2746365/GCA_round2_results",
            JAB            = "2.JABDPF01/JAB_round2_results",
            Sva            = "3.Sva-25/S_round2_results",
            SZUA           = "4.SZUA-186/SZU_round2_results")
OUTDIR <- file.path(base, "mcmctree_cafe_BAMM")
PRIOR  <- 1.0        # poissonRatePrior in the control file (please verify the actual value)
BURNIN <- 0.25       # consistent with the merged table / main text

## ---------- Utility: take the first existing file; error and list the directory if none found ----------
first_file <- function(bdd, pats) {
  for (p in pats) {
    hit <- Sys.glob(file.path(bdd, p))
    if (length(hit)) return(hit[1])
  }
  stop("None of the following files found under ", bdd, ":\n  ",
       paste(pats, collapse = "\n  "), "\nDirectory contents:\n",
       paste("  ", list.files(bdd), collapse = "\n"))
}

## ---------- 1. Per genus: ESS (coda) + posterior P(N=0) (getEventData pipeline) + histogram ----------
pl <- list(); diag <- list()
for (g in names(dirs)) {
  bdd <- file.path(base, dirs[[g]], "11_bamm")
  
  ## (a) ESS check — coda::effectiveSize (mcmc_out.txt, after burn-in)
  f  <- first_file(bdd, c("mcmc_out.txt", "mcmc_out*.txt"))
  m  <- read.csv(f, comment.char = "#")
  nb <- floor(nrow(m) * BURNIN); m <- m[(nb + 1):nrow(m), ]
  e  <- tryCatch(
    data.frame(logLik   = effectiveSize(m$logLik),
               N_shifts = effectiveSize(m$N_shifts)),
    error = function(err) {
      cat("  [ESS failed]", g, ":", conditionMessage(err), "\n"); NULL })
  
  ## (b) P0 + shift-count distribution — fully same source as cafe5_bamm_table.R (including tree-file priority)
  tf <- c("bamm_tree_with_labels.nwk","bamm_tree_rep.nwk",
          "tree.txt","tree.nwk","tree.newick","tree")
  tf <- tf[file.exists(file.path(bdd, tf))]
  if (!length(tf)) stop("BAMM tree file not found: ", bdd)
  tr <- read.tree(file.path(bdd, tf[1]))
  ev <- getEventData(tr,
                     eventdata = first_file(bdd, "event_data.txt"),
                     burnin    = BURNIN)
  ns <- sapply(ev$eventData, nrow) - 1        ## shift count per posterior sample
  P0 <- mean(ns == 0)
  
  cat(g, ": n_samples =", length(ns), ", P0 =", sprintf("%.4f", P0),
      ", ESS_logLik =",
      if (!is.null(e)) sprintf("%.0f", e[["logLik"]])   else "NA",
      ", ESS_Nshifts =",
      if (!is.null(e)) sprintf("%.0f", e[["N_shifts"]]) else "NA", "\n")
  
  diag[[g]] <- data.frame(Genus = g,
                          N_samples   = length(ns),
                          ESS_logLik  = if (!is.null(e)) e[["logLik"]]   else NA,
                          ESS_Nshifts = if (!is.null(e)) e[["N_shifts"]] else NA,
                          P0          = round(P0, 3),
                          N1          = mean(ns == 1),
                          stringsAsFactors = FALSE)
  
  ## (c) Histogram — uses only ns from the ev pipeline, strictly same source as P0
  stopifnot(!anyNA(ns), all(ns >= 0))          ## fail hard on dirty data, no dirty plots
  kmax <- max(ns)
  lv  <- as.character(0:kmax)                  ## both data layers share the same levels
  
  df <- as.data.frame(prop.table(
    table(N_shifts = factor(ns, levels = lv))))
  prior_df <- data.frame(N_shifts = factor(0:kmax, levels = lv),
                         prob = dpois(0:kmax, lambda = PRIOR))
  
  pl[[g]] <- ggplot(df, aes(N_shifts, Freq)) +
    geom_col(fill = "#4393C3", color = "white", width = 0.85) +
    geom_line(data = prior_df,
              aes(x = N_shifts, y = prob, group = 1),
              linetype = "dashed", color = "grey30", linewidth = 0.4,
              inherit.aes = FALSE) +
    scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1.02)) +       ## y axes unified to 100% across the five panels for comparability
    labs(x = "Number of rate shifts", y = "Posterior proportion", title = g) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank())
}

## ---------- 2. Diagnostics table: export + acceptance (hard-reject NA) ----------
diag_tab <- do.call(rbind, diag); print(diag_tab)
write.csv(diag_tab, file.path(OUTDIR, "bamm_diagnostics.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

ess_ok <- !anyNA(diag_tab$ESS_logLik, diag_tab$ESS_Nshifts) &&
  all(diag_tab$ESS_logLik > 200, diag_tab$ESS_Nshifts > 200)
cat("\nESS>200 all passed:", ess_ok, "\n")
if (!ess_ok) warning("ESS check failed (contains NA or ≤200): the BAMM chain may not have converged; do not cite P0 for now!")

## Acceptance: P0 should match Table S14 per genus (0.863/0.748/0.945/0.944/0.834)

## ---------- 3. Combined figure output ----------
fig <- wrap_plots(pl, nrow = 1) + plot_annotation(tag_levels = "A")
saveRDS(fig, file.path(OUTDIR, "plotobj_nshifts.rds"))
ggsave(file.path(OUTDIR, "fig_bamm_nshifts.pdf"), fig, width = 16, height = 3.5)

message("✔ fig_bamm_nshifts.pdf output (P0 same source as Table S14, ESS=coda)")
