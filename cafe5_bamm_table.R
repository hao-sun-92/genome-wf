## =====================================================================
## cafe5_bamm_table.R  (v10)
##  v9→v10: tok_asr_int drops the trailing ":" requirement (after the root-node count comes ";", no branch length)
##  v8→v9 : allow significant-branch "*" (<22>*_12: / )<55>*_8:)
## =====================================================================
suppressPackageStartupMessages({ library(ape); library(BAMMtools) })

BASE  <- "E:/Linux_wf/1.2026"
OUTD  <- file.path(BASE, "mcmctree_cafe_BAMM")
BURNIN <- 0.25
GENUS <- c("Photobacterium","GCA-2746365","Sva-25","SZUA-186","JABDPF01")
dirs  <- c(Photobacterium="0.Photobacterium/P_round2_results",
           "GCA-2746365" ="1.GCA-2746365/GCA_round2_results",
           "JABDPF01"    ="2.JABDPF01/JAB_round2_results",
           "Sva-25"      ="3.Sva-25/S_round2_results",
           "SZUA-186"    ="4.SZUA-186/SZU_round2_results")
root_fam <- c(Photobacterium=4466, "GCA-2746365"=1615, "Sva-25"=1876,
              "SZUA-186"=2296, "JABDPF01"=2332)

## ---------- metadata ----------
meta <- read.delim(file.path(BASE,"metadata.tsv"), check.names=FALSE,
                   quote="\"", stringsAsFactors=FALSE)
names(meta)[names(meta)=="Species name"] <- "Species_name"
meta$FigLabel <- paste0(meta$Genus," ",
                        sub("^\\S+\\s+","",meta$Species_name)," ",
                        meta[["Revised strain ID"]])
meta$FigLabel[meta$Group=="seagrass MAG"] <-
  paste0(meta$FigLabel[meta$Group=="seagrass MAG"]," *")

## ---------- Utility functions: for report ----------
parse_pairs <- function(ln){
  m <- regmatches(ln, gregexpr("\\([0-9]+,[0-9]+\\)", ln))[[1]]
  lapply(strsplit(gsub("[()]","",m), ","), as.integer)
}
parse_tups <- function(ln){
  m <- regmatches(ln, gregexpr("\\(-?[0-9.eE+-]+,-?[0-9.eE+-]+\\)", ln))[[1]]
  v <- strsplit(gsub("[()]","",m), ",")
  list(a=as.numeric(sapply(v,`[`,1)), b=as.numeric(sapply(v,`[`,2)))
}
val_at <- function(pairs, tup, cid){
  for (k in seq_along(pairs)) {
    p <- pairs[[k]]
    if (cid == p[1]) return(tup$a[k])
    if (cid == p[2]) return(tup$b[k])
  }
  NA_real_
}

## ---------- Utility functions: for Base_asr.tre (v10) ----------
tok_asr_tip <- function(nw){
  tt <- regmatches(nw, gregexpr("[0-9]{2}_[^:<]*<[0-9]+>\\*?_[0-9]+:", nw))[[1]]
  list(id = as.integer(sub(".*<([0-9]+)>\\*?_.*", "\\1", tt)),
       ct = as.integer(sub(".*>\\*?_([0-9]+):.*", "\\1", tt)))
}
tok_asr_int <- function(nw){   ## v10: trailing colon optional (root node is ";")
  ii <- regmatches(nw, gregexpr("\\)<[0-9]+>\\*?_[0-9]+", nw))[[1]]
  list(id = as.integer(sub("\\)<([0-9]+)>\\*?_.*", "\\1", ii)),
       ct = as.integer(sub("\\)<[0-9]+>\\*?_([0-9]+)$", "\\1", ii)))
}

branch_all <- list(); bamm_sum <- list()
tip_tab    <- list()
for (g in GENUS) {
  
  ## ============ CAFE5: report (expand / contract) ============
  d  <- file.path(BASE, dirs[[g]], "10_cafe5", "results")
  rp <- gsub("\r","",readLines(file.path(d,"Base_report.cafe"), warn=FALSE))
  pairs <- parse_pairs(grep("^# Output format", rp, value=TRUE)[1])
  E <- parse_tups(grep("^Expansion", rp, value=TRUE)[1])
  D <- parse_tups(grep("^Decrease",  rp, value=TRUE)[1])
  idt <- sub("^# IDs of nodes:","",
             grep("^# IDs of nodes:", rp, value=TRUE)[1])
  tm      <- regmatches(idt, gregexpr("[0-9]+_[A-Za-z0-9.\\-_]+<[0-9]+>", idt))[[1]]
  ntip    <- length(tm)
  tip_id  <- as.integer(sub(".*<([0-9]+)>$","\\1",tm))
  tip_abr <- sub("^[0-9]+_","",sub("<[0-9]+>$","",tm))
  parent  <- integer(2*ntip-1)
  for (k in seq_along(pairs)) parent[pairs[[k]]] <- ntip + k
  stopifnot(length(pairs)==ntip-1,
            sum(parent==0 & seq_len(2*ntip-1) > ntip)==1)
  
  ## ============ CAFE5: Base_asr.tre (all-family copy numbers, NEXUS) ============
  asrf <- file.path(d, "Base_asr.tre")
  al <- gsub("\r","",readLines(asrf, warn=FALSE)); al <- trimws(al); al <- al[al!=""]
  al <- al[grepl("^tree\\b", al, ignore.case=TRUE)]
  nf <- length(al)
  
  cntM <- matrix(0L, nf, 2*ntip-1,
                 dimnames=list(NULL, as.character(1:(2*ntip-1))))
  bad <- 0L
  for (i in seq_len(nf)) {
    p1 <- regexpr("\\(", al[i])
    nw <- substr(al[i], p1[1], nchar(al[i]))
    tk <- tok_asr_tip(nw); ti <- tok_asr_int(nw)
    ok <- length(tk$id)==ntip && !anyDuplicated(tk$id) && setequal(tk$id,1:ntip) &&
      length(ti$id)==ntip-1 && setequal(ti$id,(ntip+1):(2*ntip-1))
    if (!ok) {
      bad <- bad+1L
      if (bad<=2) cat("  [abnormal line",i,"]", substr(nw,1,150), "\n")
      next
    }
    cntM[i, as.character(c(tk$id, ti$id))] <- c(tk$ct, ti$ct)
  }
  cat(sprintf("[%s] ASR families=%d abnormal=%d tips=%d\n", g, nf, bad, ntip))
  
  ## ============ Branch-level table (family counts + all-family copyΔ) ============
  famN <- colSums(cntM > 0)
  rows <- do.call(rbind, lapply(1:(2*ntip-1), function(nd){
    lab <- if (nd <= ntip)
      meta$FigLabel[match(tip_abr[match(nd,tip_id)], meta$Abbreviation)]
    else paste0("internal_", nd)
    p    <- parent[nd]
    dvec <- if (p > 0)
      as.numeric(cntM[,as.character(nd)] - cntM[,as.character(p)]) else
        rep(NA_real_, nf)
    data.frame(Genus=g, Caf_node=nd,
               Type=if (nd<=ntip) "tip" else "internal",
               Label=lab,
               N_families   = as.integer(famN[[nd]]),
               N_expanded   = val_at(pairs,E,nd),
               N_contracted = val_at(pairs,D,nd),
               Copy_gain    = as.integer(sum(pmax(dvec,0))),
               Copy_loss    = as.integer(sum(pmin(dvec,0))),
               Copy_delta   = as.integer(sum(dvec)))
  }))
  branch_all[[g]] <- rows
  
  ## ============ Validation ============
  stopifnot(sum(cntM[,as.character(ntip+1)]>0) == root_fam[[g]])
  fc <- colSums(cntM[,as.character(tip_id),drop=FALSE]>0)
  names(fc) <- tip_abr[match(as.integer(names(fc)), tip_id)]
  cat(sprintf("  root families=%d(=%d✓)  family range=%d–%d\n",
              sum(cntM[,as.character(ntip+1)]>0), root_fam[[g]],
              min(fc), max(fc)))
  if (g=="GCA-2746365") cat("  Dive96(GCA_8435) family count=", fc[["GCA_8435"]], "\n")
  tp <- rows[rows$Type=="tip",]
  cat(sprintf("  net-expanded tips=%d(of which MAG=%d)  net-contracted tips=%d/%d\n",
              sum(tp$N_expanded > tp$N_contracted),
              sum(grepl("\\*$",tp$Label) & tp$N_expanded > tp$N_contracted),
              sum(tp$N_contracted > tp$N_expanded), nrow(tp)))
  ib  <- rows[rows$Type=="internal" & !is.na(rows$Copy_delta),]
  big <- ib[ib$Copy_delta <= -500, c("Caf_node","Copy_delta")]
  if (nrow(big)) { cat("  internal branches with copyΔ≤-500:\n"); print(big) }
  
  ## ============ −lnL candidate search ============
  for (f in list.files(d, full.names=TRUE)) if (file.size(f) < 2e7) {
    L <- readLines(f, warn=FALSE)
    h <- L[grepl("ln[Ll]|log.?lik", L)]
    if (length(h)) cat("  lnL candidates[", basename(f), "]:", head(h,3), "\n")
  }
  
  ## ============ BAMM genus-level summary ============
  bd <- file.path(BASE, dirs[[g]], "11_bamm")
  tf <- c("bamm_tree_with_labels.nwk","bamm_tree_rep.nwk","tree.txt","tree.nwk","tree.newick","tree")
  tf <- tf[file.exists(file.path(bd, tf))]
  if (length(tf)) tr <- read.tree(file.path(bd, tf[1])) else {
    cat("  !! BAMM tree file not found; directory contents:\n"); print(list.files(bd)); tr <- NULL }
  if (!is.null(tr)) {
    ev <- getEventData(tr, eventdata=file.path(bd,"event_data.txt"), burnin=BURNIN)
    ns <- sapply(ev$eventData, nrow) - 1
    p0 <- mean(ns == 0)
    nds <- unlist(lapply(ev$eventData, function(dd) as.integer(dd$node[-1])))
    tb  <- sort(table(nds), decreasing=TRUE)
    
    tpr <- getTipRates(ev)
    cat("   names(tpr) =", paste(names(tpr), collapse=", "), "\n")   ## for diagnostics, see below
    la_v <- as.numeric(tpr$lambda.avg)
    mu_v <- as.numeric(tpr$mu.avg)
    stopifnot(length(la_v)==ntip, length(mu_v)==ntip)   ## guard against NULL / matrix / order mismatch
    
    bamm_sum[[g]] <- data.frame(
      Genus=g, P_shift0=round(p0,3),
      Tip_lambda_min=round(min(la_v),4), Tip_lambda_max=round(max(la_v),4),
      Netdiv_neg_tips=sum(la_v - mu_v < 0),              ## ★ fixed, see below
      N_tips=ntip,
      Max_shift_PP=round(tb[1]/length(ev$eventData),3),
      Max_shift_node=names(tb)[1])
    
    ## ★ New: per-tip table (P_shift0 and Max_shift_* are genus-level constants, repeated per row)
    fig <- meta$FigLabel[match(tr$tip.label, meta$Abbreviation)]
    stopifnot(!anyNA(fig))
    tip_tab[[g]] <- data.frame(
      Genus=g, tip=tr$tip.label,
      Lambda=round(la_v,4), Mu=round(mu_v,4),
      netdiv=round(la_v - mu_v,4),
      FigLabel=fig,
      P_shift0=round(p0,3),
      Max_shift_PP=round(tb[1]/length(ev$eventData),3),
      Max_shift_node=names(tb)[1])
  }
}

## ============ Anchor cross-check ============
cat("\n===== Anchors =====\n")
A <- function(rows, lab) rows[rows$Label==lab, ]
P <- branch_all[["Photobacterium"]]; G <- branch_all[["GCA-2746365"]]
S <- branch_all[["Sva-25"]]; J <- branch_all[["JABDPF01"]]
cat("CA1bin6  copy=", A(G,"GCA-2746365 rhizosphaerae CA1bin6 *")$Copy_delta,
    "(main text +59)\n")
cat("SRR_63   copy=", A(G,"GCA-2746365 sp965367795 SRR22808129_63")$Copy_delta,
    "(main text -238)\n")
cat("Dive96   copy=", A(G,"GCA-2746365 sp024278435 Dive96_bin1.263")$Copy_delta,
    "(main text +155)\n")
cat("NB1bin22 copy=", A(J,"JABDPF01 rhizosphaerae NB1bin22 *")$Copy_delta,
    "(main text +31)\n")
cat("Photo internal branch 563 copy losses: see the copyΔ≤-500 list above\n")

ba <- do.call(rbind, branch_all)
write.csv(ba, file.path(OUTD,"TableS_CAFE5_branches.csv"), row.names=FALSE)
bs <- do.call(rbind, bamm_sum)
write.csv(bs, file.path(OUTD,"TableS_BAMM_genus_summary.csv"), row.names=FALSE)
tt <- do.call(rbind, tip_tab)
write.csv(tt, file.path(OUTD,"TableS14_BAMM_tips.csv"), row.names=FALSE)
cat("\n✔ TableS_CAFE5_branches.csv(", nrow(ba), "rows) / TableS_BAMM_genus_summary.csv\n")
print(bs)
