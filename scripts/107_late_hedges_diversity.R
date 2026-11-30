#!/usr/bin/env Rscript
# Amendment 44 items 5 and 6: summary of Hedges' g (Charolais, descriptive) and REML pooling of the Li et al. diversity indices over the beef cohorts
# (two-sided, "direction not stated"; BH over the four indices). Late analysis, run after all primary results were seen. Usage: 107_late_hedges_diversity.R
suppressMessages(library(metafor)); root <- Sys.getenv("RUMEN_ROOT", "/data/rumen_multicohort")
sdir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])); source(file.path(sdir, "lib_replication.R"))
LATE_LABEL <- "late analysis, run after all primary results were seen"; rd <- function(f) read.delim(f, check.names=FALSE, stringsAsFactors=FALSE, quote="")
stopifnot("commit Amendment 44 first" = any(grepl("^\\*\\*Amendment 44 \\(", readLines(file.path(root, "plan", "ANALYSIS_PLAN.md")))))
A49 <- Sys.getenv("A49") == "1"   # Amendment 49: diversity endpoint correction only (Simpson evenness); the Hedges' g summary is not rerun
hd <- file.path(root, "results", "late_hedges_g"); hf <- list.files(hd, "_hedges_g\\.tsv$", full.names=TRUE)
if (length(hf) && !A49) { H <- do.call(rbind, lapply(hf, rd)); H <- H[H$status == "ok", ]
  cat("== Hedges' g, Charolais mRNA (", LATE_LABEL, "; descriptive, not pooled; extreme-group selection inflates g)\n", sep="")
  cat("targets", nrow(H), "| n high", H$n_high[1], "low", H$n_low[1], "| J", round(H$J[1], 4), "\n")
  cat("g unadjusted", round(min(H$g_unadjusted), 2), "to", round(max(H$g_unadjusted), 2), "(median |g|", round(median(abs(H$g_unadjusted)), 2), ") | g covariate-adjusted",
      round(min(H$g_adjusted), 2), "to", round(max(H$g_adjusted), 2), "(median |g|", round(median(abs(H$g_adjusted)), 2), ")\n")
  print(H[order(-abs(H$g_adjusted)), c("id", "target", "rank", "g_unadjusted", "g_adjusted", "r_clr", "r_ancombc2_calibrated")], row.names=FALSE, digits=2)
  write.table(H, file.path(hd, "charolais_hedges_g_all_ranks.tsv"), sep="\t", quote=FALSE, row.names=FALSE) }
dd <- file.path(root, "results", "late_diversity"); f <- file.path(dd, paste0(c("nelore", "charolais_mrna", "alberta_all"), "_diversity.tsv")); stopifnot(all(file.exists(f)))
D <- do.call(rbind, lapply(f, rd)); cat("\n== Li et al. diversity claims (Section 3.1), per cohort\n"); print(D[, c("index", "cohort", "genera_present", "depth", "n", "df", "W", "r", "status")], row.names=FALSE, digits=3)
ix <- c("bacterial_shannon_evenness", "bacterial_shannon", "archaeal_simpson", "archaeal_inverse_simpson")
e <- D[D$status == "ok", ]; e$id <- e$index; tg <- data.frame(id=ix, dir=NA_real_, testable=ix %in% e$id)
P <- cbind(index=ix, claim_in_Li=c("CHAR, p = 0.03", "HYB, p = 0.04", "CHAR, p = 0.03", "CHAR, p = 0.03"), classify_set(tg, e[, c("id", "cohort", "W", "df", "n")]))
for (cc in c("nelore", "charolais_mrna", "alberta_all")) { x <- D[D$cohort == cc, ]; j <- match(ix, x$index); P[[paste0("r_", cc)]] <- x$r[j]; P[[paste0("status_", cc)]] <- x$status[j] }
P$analysis <- LATE_LABEL; if (!A49) write.table(P, file.path(dd, "diversity_pooled.tsv"), sep="\t", quote=FALSE, row.names=FALSE)   # A49: the Amendment 44 file is never rewritten
cat("\n== pooled (REML over cohorts, BH over the four indices, two-sided; direction not stated)\n"); print(P[, c("index", "k", "r", "ci_lo", "ci_hi", "p", "q_bh", "tau2", "label")], row.names=FALSE, digits=3)

# ---------------------------------------------------------------- Amendment 49 (2026-11-29; endpoint correction made after all results were seen)
# Li et al. 2019 report archaeal Simpson evenness, which fits mothur's simpsoneven = (1/D) / S_obs, not the Simpson index 1 - D used above. With A49=1 the three
# beef cohorts are rerun by 105_late_fits.sh into results/late_a49/diversity/ (same seed, rarefactions and model); the four source endpoints (bacterial Shannon
# evenness, bacterial Shannon index, archaeal Simpson evenness, archaeal inverse Simpson) are pooled as above with BH over those four; the Simpson index (1 - D)
# is pooled alone as an exploratory index outside the correction family. Tests stay two-sided ("direction not stated", as the plan); source_dir and
# sign_agrees_with_source are reported beside them. The Amendment 44 indices must be reproduced exactly from the rerun, or nothing is written.
if (A49) {
  stopifnot("commit Amendment 49 first" = any(grepl("^\\*\\*Amendment 49 \\(", readLines(file.path(root, "plan", "ANALYSIS_PLAN.md")))))
  ad <- file.path(root, "results", "late_a49", "diversity"); out <- file.path(ad, "diversity_pooled.tsv"); if (file.exists(out)) stop("output exists, never overwritten: ", out)
  f9 <- file.path(ad, paste0(c("nelore", "charolais_mrna", "alberta_all"), "_diversity.tsv")); stopifnot("run 105_late_fits.sh diversity with A49=1 first" = all(file.exists(f9)))
  D9 <- do.call(rbind, lapply(f9, rd)); k <- paste(D$index, D$cohort); j <- match(k, paste(D9$index, D9$cohort)); stopifnot(!anyNA(j))
  dmax <- max(abs(c(D$W - D9$W[j], D$r - D9$r[j])), na.rm=TRUE); stopifnot(identical(is.na(D$W), is.na(D9$W[j])), identical(D$status, D9$status[j]), identical(D$n, D9$n[j]))
  cat("\n== Amendment 49: rerun reproduces the Amendment 44 indices, max |difference| in W and r", signif(dmax, 3), "\n"); if (dmax > 1e-10) stop("the rerun does not reproduce Amendment 44")
  cat("\n== Li et al. diversity claims after Amendment 49, per cohort\n"); print(D9[, c("index", "cohort", "genera_present", "depth", "n", "df", "W", "r", "status")], row.names=FALSE, digits=3)
  e9 <- D9[D9$status == "ok", ]; e9$id <- e9$index
  src <- data.frame(index=c("bacterial_shannon_evenness", "bacterial_shannon", "archaeal_simpson_evenness", "archaeal_inverse_simpson", "archaeal_simpson"),
    claim_in_Li=c("CHAR, p = 0.03 (Table 4)", "HYB, p = 0.04", "CHAR, p = 0.03 (Table 4)", "CHAR, p = 0.03 (Table 4)", "not a source endpoint"),
    source_direction=c("higher in L-RFI (CHAR)", "higher in L-RFI (HYB)", "higher in H-RFI (CHAR)", "higher in H-RFI (CHAR)", "none (not a source endpoint)"), source_dir=c(-1, -1, 1, 1, NA),
    family=c(rep("source endpoints (BH over 4)", 4), "exploratory (outside the correction family)"),
    definition=c("Shannon evenness H / ln S", "Shannon index H (natural log)", "Simpson evenness (1 / D) / S, as mothur simpsoneven", "inverse Simpson 1 / D", "Simpson index (1 - D), not the source endpoint"))
  C4 <- classify_set(data.frame(id=src$index[1:4], dir=NA_real_, testable=src$index[1:4] %in% e9$id), e9[, c("id", "cohort", "W", "df", "n")])
  x <- e9[e9$id == "archaeal_simpson", ]; x1 <- pool_one(x$W, x$df, x$n)   # exploratory: pooled alone, no correction family, no label
  C1 <- C4[1, ]; C1[1, ] <- NA; C1$id <- "archaeal_simpson"; C1$k <- x1$k; C1$r <- x1$r; C1$ci_lo <- x1$lo; C1$ci_hi <- x1$hi; C1$p <- x1$p; C1$tau2 <- x1$tau2
  C1$p_hk <- x1$p_hk; C1$p_fe <- x1$p_fe; C1$family_size <- 1; C1$label <- "exploratory (outside the correction family; no label)"
  P9 <- cbind(src, rbind(C4, C1))
  stopifnot(identical(P9$index, P9$id)); P9$id <- NULL
  P9$sign_agrees_with_source <- ifelse(is.na(P9$source_dir), NA, sign(P9$r) == P9$source_dir)
  for (cc in c("nelore", "charolais_mrna", "alberta_all")) { x <- D9[D9$cohort == cc, ]; j <- match(P9$index, x$index); P9[[paste0("r_", cc)]] <- x$r[j]; P9[[paste0("status_", cc)]] <- x$status[j] }
  old <- rd(file.path(dd, "diversity_pooled.tsv"))
  P9$r_amendment44 <- old$r[match(P9$index, old$index)]; P9$q_amendment44 <- old$q_bh[match(P9$index, old$index)]
  P9$analysis <- paste0(LATE_LABEL, "; endpoint correction made after all results were seen (Amendment 49)")
  write.table(P9, out, sep="\t", quote=FALSE, row.names=FALSE)
  cat("\n== Amendment 49: pooled (REML over cohorts, two-sided); BH over the four source endpoints; Simpson index exploratory\n")
  print(P9[, c("index", "family", "k", "r", "ci_lo", "ci_hi", "p", "q_bh", "source_dir", "sign_agrees_with_source", "label", "r_amendment44", "q_amendment44")], row.names=FALSE, digits=3)
}
