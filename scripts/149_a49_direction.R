#!/usr/bin/env Rscript
# 149: Amendment 49 (2026-11-29), a correction made after all results were seen: T3 Chloroflexi has a published direction (higher in L-RFI CHAR steers,
# Li et al. 2019), recorded before as "not stated (CHAR)". No model is refitted: the two-sided fits, p values and q values are unchanged; only the
# direction-dependent columns (published direction, stratum, claim, concordance, labels, one-sided benchmark exclusions) and the counts built on them change.
#   build  rebuilds the direction-dependent tables that the Amendment 48 scripts read, from the stored estimates, with the rules of the scripts that wrote them:
#            a37/classification_all.tsv      Amendment 37 primary labels (89_pool_rfi_calibrated.R, classify_set in lib_replication.R; calibrated ANCOM-BC2)
#            labels/labels_rfi.tsv, label_summary.tsv   Amendment 47.2 CLR labels (121_a47_labels.R; mKH, parametric p, and the Freedman-Lane k = 1 variant;
#                                            label_a42_clr by REML-Wald, which 121 checked reproduces the Amendment 42 labels)
#            intervals/pooled_intervals.tsv, exclusion_counts.tsv   Amendment 47.1 intervals (120_a47_intervals.R): published direction, stratum, claim, exclusions
#          Each table is first rebuilt with the pre-correction keys (plan/target_keys_a48.tsv) and must reproduce the file on disk (numbers to 1e-6, every
#          label, logical and string exactly); only then is it rebuilt with plan/target_keys.tsv and written. The intervals and estimates are copied, not refitted.
#   diff   after the Amendment 49 steps (128, 134 with A49=1; 141, 144, 146 with A49=1): every file in scripts/a49_redirect.tsv against its original, cell by cell;
#          stops unless every changed, added or removed row with a target id is T3 (tables without an id may change only in counts); writes changes.tsv.
# Usage: Rscript scripts/149_a49_direction.R build|diff     Writes results/late_a49/ only (A49_OUT overrides, for the reproduction check); never overwrites.
root <- Sys.getenv("RUMEN_ROOT", "/data/rumen_multicohort"); sdir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))
mode <- commandArgs(TRUE)[1]; stopifnot("usage: 149_a49_direction.R build|diff" = isTRUE(mode %in% c("build", "diff")))
Sys.setenv(A49="1")
source(file.path(sdir, "lib_a46.R")); source(file.path(sdir, "lib_a47.R")); source(file.path(sdir, "lib_a48.R")); source(file.path(sdir, "lib_replication.R"))
a49_gate(root); B <- a49_base(root); dir.create(B, recursive=TRUE, showWarnings=FALSE)
cat(A49_LABEL, "|", mode, "| output", B, "\n")
P <- function(...) file.path(root, ...)
wr <- function(x, f) { stopifnot("output exists, Amendment 49 never overwrites" = !file.exists(f)); dir.create(dirname(f), recursive=TRUE, showWarnings=FALSE)
  tmp <- paste0(f, ".tmp", Sys.getpid()); write.table(x, tmp, sep="\t", quote=FALSE, row.names=FALSE); invisible(file.rename(tmp, f)) }
# column-wise comparison: numbers to tol (and the same NA pattern), everything else exactly as text
same <- function(a, b, cols, tol=1e-6) { out <- sapply(cols, function(c) { x <- a[[c]]; y <- b[[c]]
  if (is.numeric(x) && is.numeric(y)) { if (!identical(is.na(x), is.na(y))) return(Inf); d <- abs(x - y); if (!length(d) || all(is.na(d))) 0 else max(d, na.rm=TRUE) }
  else if (identical(ifelse(is.na(x), "NA", as.character(x)), ifelse(is.na(y), "NA", as.character(y)))) 0 else Inf }); out }
check <- function(name, a, b, cols, tol=1e-6) { stopifnot(nrow(a) == nrow(b)); d <- same(a, b, cols, tol); bad <- names(d)[d > tol]
  cat(sprintf("reproduces %-48s %4d rows, %2d columns, max |difference| %.2g%s\n", name, nrow(a), length(cols), max(d), if (length(bad)) paste(" FAILS:", paste(bad, collapse=", ")) else ""))
  if (length(bad)) stop("Amendment 49: the rebuild with the pre-correction keys does not reproduce ", name, " (", paste(bad, collapse=", "), ")")
  data.frame(table=name, rows=nrow(a), columns=length(cols), max_abs_difference=max(d), tolerance=tol, reproduced=TRUE) }
tkA <- rd(P("plan", "target_keys_a48.tsv")); tkB <- rd(P("plan", "target_keys.tsv"))

if (mode == "build") {
  outs <- file.path(B, c("a37/classification_all.tsv", "labels/labels_rfi.tsv", "labels/label_summary.tsv", "intervals/pooled_intervals.tsv", "intervals/exclusion_counts.tsv", "build_check.tsv"))
  ex <- outs[file.exists(outs)]; if (length(ex)) stop("output exists, Amendment 49 never overwrites: ", paste(ex, collapse=", "))
  rfi_keys <- function(tk) { t <- tk[!tk$set %in% c("Methane", "MethaneSecondary"), ]
    t$stratum <- ifelse(!grepl("^RFI", t$phenotype), "untestable: phenotype not available", ifelse(t$status != "mapped" | t$n_keys == 0, "untestable: no genome-based counterpart",
      ifelse(t$site == "feces", "cross-site", "replication"))); t }
  CK <- list()

  # ---------------------------------------------------------------- Amendment 37 primary labels (as 89_pool_rfi_calibrated.R, run "_all")
  est <- rd(P("results", "replication_rfi3_calibrated", "estimates_calibrated_all.tsv")); coh <- unique(est$cohort)
  a37 <- function(tk) { t <- rfi_keys(tk); do.call(rbind, lapply(unique(t$set), function(st) { d <- t[t$set == st, ]
    tg <- data.frame(id=d$id, dir=pR(d$direction), testable=d$stratum %in% c("replication", "cross-site")); e <- est[est$id %in% d$id, ]
    res <- cbind(set=st, target=d$target, rank=d$target_rank, stratum=d$stratum, published_dir=tg$dir, classify_set(tg, e[, c("id", "cohort", "W", "df", "n")]))
    for (cc in coh) { x <- e[e$cohort == cc, ]; j <- match(d$id, x$id)
      res[[paste0("r_", cc)]] <- x$r[j]; res[[paste0("lo_", cc)]] <- x$lo[j]; res[[paste0("hi_", cc)]] <- x$hi[j]; res[[paste0("sd_null_", cc)]] <- x$sd_null[j]; res[[paste0("p_perm_", cc)]] <- x$p_perm[j] }
    ref <- ifelse(is.na(res$published_dir), NA, 0.3 * res$published_dir)
    res$large_effect_not_excluded <- startsWith(res$label, "not replicated") & res$ci_lo <= 0 & res$ci_hi >= 0 & ifelse(is.na(ref), res$ci_hi >= 0.3 | res$ci_lo <= -0.3, ref >= res$ci_lo & ref <= res$ci_hi)
    res })) }
  A0 <- rd(P("results", "replication_rfi3_calibrated", "classification_all.tsv")); a <- a37(tkA); stopifnot(identical(names(a), names(A0)))
  CK[[1]] <- check("replication_rfi3_calibrated/classification_all.tsv", a, A0, names(A0)); A1 <- a37(tkB)

  # ---------------------------------------------------------------- Amendment 47.2 CLR labels (as 121_a47_labels.R)
  ce <- rd(P("results", "late_a46", "effect_size", "cohort_estimates.tsv")); ce$W <- ce$t; ER <- ce[ce$arm == "RFI", c("id", "cohort", "W", "df", "n", "p_fl")]
  cm <- readLines(P("results", "late_a47", "intervals", "chosen_method.txt")); stopifnot(cm[length(cm)] == "mkh")
  run_rfi <- function(tk, method, kp="t") { t <- rfi_keys(tk); do.call(rbind, lapply(unique(t$set), function(st) { d <- t[t$set == st, ]
    tg <- data.frame(id=d$id, dir=pR(d$direction), testable=d$stratum %in% c("replication", "cross-site")); cbind(set=st, target=d$target, published_dir=tg$dir, classify_with(tg, ER[ER$id %in% d$id, ], method, kp)) })) }
  relabel <- function(tk, a37tab) { m <- run_rfi(tk, "mkh"); f <- run_rfi(tk, "mkh", "fl"); w <- run_rfi(tk, "wald"); k <- paste(m$set, m$id)
    stopifnot(identical(k, paste(f$set, f$id)), identical(k, paste(w$set, w$id)))
    data.frame(m[, c("set", "id", "target", "published_dir", "k", "r", "ci_lo", "ci_hi", "p", "q_bh", "family_size", "concordant", "loo_all_sig")], label_a47=m$label, label_a47_fl_k1=f$label,
      label_a42_clr=w$label, label_a37_primary=a37tab$label[match(k, paste(a37tab$set, a37tab$id))]) }
  L0 <- rd(P("results", "late_a47", "labels", "labels_rfi.tsv")); r0 <- relabel(tkA, A0); j <- match(paste(L0$set, L0$id), paste(r0$set, r0$id)); stopifnot(!anyNA(j), nrow(r0) == nrow(L0))
  LC <- names(r0)[names(r0) != "target"]
  CK[[2]] <- check("late_a47/labels/labels_rfi.tsv", r0[j, ], L0, LC)
  r1 <- relabel(tkB, A1)[j, ]; stopifnot(max(same(r0[j, ], r1, c("k", "r", "ci_lo", "ci_hi", "p", "q_bh", "family_size"))) == 0)   # fits and q values unchanged
  L1 <- L0; for (c in c("published_dir", "concordant", "loo_all_sig", "label_a47", "label_a47_fl_k1", "label_a42_clr", "label_a37_primary")) L1[[c]] <- r1[[c]]
  L1$differs_from_a37 <- L1$label_a47 != L1$label_a37_primary; L1$analysis <- paste0(A47_LABEL, "; ", A49_LABEL)
  rowdiff <- function(a, b, cols) apply(sapply(cols, function(c) ifelse(is.na(a[[c]]), "NA", as.character(a[[c]])) != ifelse(is.na(b[[c]]), "NA", as.character(b[[c]]))), 1, any)
  stopifnot("labels_rfi: only T3 may change" = all(L1$id[rowdiff(L1, L0, names(L0)[names(L0) != "analysis"])] == "T3"))
  # label summary, as 121 (methane labels unchanged)
  LM <- rd(P("results", "late_a47", "labels", "labels_methane.tsv"))
  lsum <- function(LR) do.call(rbind, lapply(list(LR, LM), function(x) { x <- x[!startsWith(x$label_a47, "untestable") | !startsWith(x$label_a37_primary, "untestable"), ]
    l <- sort(unique(c(x$label_a47, x$label_a37_primary, x$label_a42_clr, x$label_a47_fl_k1)))
    data.frame(arm=x$arm[1], label=l, a47=sapply(l, function(v) sum(x$label_a47 == v)), a47_fl_k1=sapply(l, function(v) sum(x$label_a47_fl_k1 == v)),
      a42_clr=sapply(l, function(v) sum(x$label_a42_clr == v, na.rm=TRUE)), a37_primary=sapply(l, function(v) sum(x$label_a37_primary == v, na.rm=TRUE))) }))
  S0 <- rd(P("results", "late_a47", "labels", "label_summary.tsv")); s0 <- lsum(L0); CK[[3]] <- check("late_a47/labels/label_summary.tsv", s0, S0, setdiff(names(S0), "analysis"))
  S1 <- lsum(L1); S1$analysis <- paste0(A47_LABEL, "; ", A49_LABEL)

  # ---------------------------------------------------------------- Amendment 47.1 intervals: direction-dependent columns (as 120_a47_intervals.R; no interval changes)
  PI0 <- rd(P("results", "late_a47", "intervals", "pooled_intervals.tsv")); DELTA <- c(0.15, 0.30)
  redir <- function(PI, tk) { PI$published_dir <- a46_dir_of(tk, PI$id, PI$arm)
    PI$stratum <- ifelse(PI$arm == "Methane" & PI$set == "Nelore", "Nelore RME_GC genus, tested against daily output", ifelse(PI$site == "feces", "fecal source", ifelse(is.na(PI$published_dir), "no published direction", "directed rumen")))
    PI$claim <- ifelse(is.na(PI$published_dir), "magnitude", "directional")
    for (m in A47_METHODS) for (de in DELTA) PI[[sprintf("excl_%02d_%s", round(100 * de), m)]] <- a47_excl(PI[[paste0("lo_", m)]], PI[[paste0("hi_", m)]], PI$published_dir, de)
    PI }
  DC <- c("published_dir", "stratum", "claim", as.vector(outer(c("excl_15_", "excl_30_"), A47_METHODS, paste0)))
  CK[[4]] <- check("late_a47/intervals/pooled_intervals.tsv", redir(PI0, tkA), PI0, DC, 0)
  PI1 <- redir(PI0, tkB); PI1$analysis <- paste0(A47_LABEL, "; ", A49_LABEL)
  chg <- PI1$id[rowdiff(PI1, PI0, setdiff(names(PI0), "analysis"))]
  stopifnot("pooled intervals: only T3 may change" = length(chg) >= 1, all(chg == "T3"))
  # exclusion counts, as 120 (pointwise; modified KH also counting only statements that stand)
  CAND <- "mkh"
  ecount <- function(PI) do.call(rbind, lapply(split(PI, list(PI$version, PI$arm), drop=TRUE), function(x) do.call(rbind, lapply(c("all", "single cohort (k = 1)", "pooled (k >= 2)"), function(kc)
    do.call(rbind, lapply(c("all", "directional", "magnitude"), function(cl) { y <- x[(kc == "all" | x$k_class == kc) & (cl == "all" | x$claim == cl), ]; ok <- y$statement %in% c("validated", "single cohort (cohort interval)")
      do.call(rbind, lapply(A47_METHODS, function(m) data.frame(version=x$version[1], arm=x$arm[1], k_class=kc, claim=cl, method=m, designated=m == CAND, targets=nrow(y),
        excl_r30=sum(y[[paste0("excl_30_", m)]]), excl_r15=sum(y[[paste0("excl_15_", m)]]), interval_excludes_0=sum(y[[paste0("excl0_", m)]]),
        excl_r30_standing=if (m == CAND) sum(y[[paste0("excl_30_", m)]] & ok) else NA, excl_r15_standing=if (m == CAND) sum(y[[paste0("excl_15_", m)]] & ok) else NA,
        note="pointwise; BH does not adjust exclusion claims"))) }))))))
  EC0 <- rd(P("results", "late_a47", "intervals", "exclusion_counts.tsv")); e0 <- ecount(PI0); rownames(e0) <- NULL
  CK[[5]] <- check("late_a47/intervals/exclusion_counts.tsv", e0, EC0, setdiff(names(EC0), "analysis"), 0)
  EC1 <- ecount(PI1); rownames(EC1) <- NULL; EC1$analysis <- paste0(A47_LABEL, "; ", A49_LABEL)
  A1$analysis <- A49_LABEL

  wr(A1, outs[1]); wr(L1, outs[2]); wr(S1, outs[3]); wr(PI1, outs[4]); wr(EC1, outs[5]); K <- do.call(rbind, CK); K$analysis <- A49_LABEL; wr(K, outs[6])
  cat("\n== T3 after Amendment 49\n")
  print(A1[A1$id == "T3", c("set", "id", "published_dir", "k", "r", "ci_lo", "ci_hi", "q_bh", "concordant", "loo_all_sig", "label")], digits=3, row.names=FALSE)
  print(L1[L1$id == "T3", c("id", "published_dir", "k", "r", "ci_lo", "ci_hi", "q_bh", "concordant", "loo_all_sig", "label_a47", "label_a42_clr", "label_a37_primary")], digits=3, row.names=FALSE)
  print(PI1[PI1$id == "T3", c("version", "id", "published_dir", "stratum", "claim", "k", "r", "lo_mkh", "hi_mkh", "tau_hat", "excl_15_mkh", "excl_30_mkh", "excl0_mkh", "statement")], digits=3, row.names=FALSE)
  x <- EC1[EC1$version == "primary" & EC1$designated & EC1$k_class == "all", c("arm", "claim", "targets", "excl_r30", "excl_r15", "interval_excludes_0")]
  y <- EC0[EC0$version == "primary" & EC0$designated & EC0$k_class == "all", c("arm", "claim", "targets", "excl_r30", "excl_r15", "interval_excludes_0")]
  cat("\n== exclusion counts, primary, modified KH, before -> after\n"); print(cbind(y, after_targets=x$targets, after_excl_r30=x$excl_r30, after_excl_r15=x$excl_r15), row.names=FALSE)
  cat("\nwrote", paste(sub(paste0(B, "/"), "", outs), collapse=", "), "\n")
}

if (mode == "diff") {
  m <- read.delim(P("scripts", "a49_redirect.tsv"), stringsAsFactors=FALSE); out <- file.path(B, c("changes.tsv", "changes_summary.tsv"))
  ex <- out[file.exists(out)]; if (length(ex)) stop("output exists, Amendment 49 never overwrites: ", paste(ex, collapse=", "))
  miss <- m$replacement[!file.exists(file.path(B, m$replacement))]; if (length(miss)) stop("Amendment 49 steps not finished; missing: ", paste(miss, collapse=", "))
  txt <- function(x) ifelse(is.na(x), "NA", ifelse(is.numeric(x), formatC(x, digits=10, format="g"), as.character(x)))
  ch <- list(); sm <- list()
  for (i in seq_len(nrow(m))) { a <- rd(P(m$original[i])); b <- rd(file.path(B, m$replacement[i])); a$analysis <- NULL; b$analysis <- NULL
    key <- if ("id" %in% names(a)) intersect(c("version", "arm", "set", "id", "cohort"), names(a)) else
      intersect(c("version", "arm", "table", "kind", "k_class", "claim", "method", "count", "classification", "item", "set", "estimator", "label", "quantity", "what", "trait_reliability", "feature_reliability", "cohort"), names(a))
    kf <- function(x) do.call(paste, c(lapply(x[, key, drop=FALSE], function(v) ifelse(is.na(v), "NA", as.character(v))), sep=" | "))
    ka <- kf(a); kb <- kf(b); stopifnot("key does not identify rows" = !anyDuplicated(ka), !anyDuplicated(kb))
    cols <- intersect(names(a), names(b)); rows <- list()
    for (k in intersect(ka, kb)) { x <- a[match(k, ka), ]; y <- b[match(k, kb), ]
      for (c in setdiff(cols, key)) { u <- x[[c]]; v <- y[[c]]; d <- if (is.numeric(u) && is.numeric(v)) !((is.na(u) && is.na(v)) || (!is.na(u) && !is.na(v) && abs(u - v) <= 1e-9 * max(1, abs(u)))) else txt(u) != txt(v)
        if (d) rows[[length(rows) + 1]] <- data.frame(file=m$replacement[i], original=m$original[i], change="value", key=k, id=if ("id" %in% key) y$id else NA, column=c, before=txt(u), after=txt(v)) } }
    for (k in setdiff(ka, kb)) rows[[length(rows) + 1]] <- data.frame(file=m$replacement[i], original=m$original[i], change="row removed", key=k, id=if ("id" %in% key) a$id[match(k, ka)] else NA, column="", before="", after="")
    for (k in setdiff(kb, ka)) rows[[length(rows) + 1]] <- data.frame(file=m$replacement[i], original=m$original[i], change="row added", key=k, id=if ("id" %in% key) b$id[match(k, kb)] else NA, column="", before="", after="")
    for (c in setdiff(names(b), names(a))) rows[[length(rows) + 1]] <- data.frame(file=m$replacement[i], original=m$original[i], change="column added", key="", id=NA, column=c, before="", after="")
    for (c in setdiff(names(a), names(b))) rows[[length(rows) + 1]] <- data.frame(file=m$replacement[i], original=m$original[i], change="column removed", key="", id=NA, column=c, before="", after="")
    R <- if (length(rows)) do.call(rbind, rows) else NULL; ch[[i]] <- R
    sm[[i]] <- data.frame(file=m$replacement[i], original=m$original[i], rows_before=nrow(a), rows_after=nrow(b), cells_changed=sum(R$change == "value"), rows_added=sum(R$change == "row added"),
      rows_removed=sum(R$change == "row removed"), ids_changed=paste(sort(unique(na.omit(R$id))), collapse=";"), unchanged=is.null(R)) }
  C <- do.call(rbind, ch); S <- do.call(rbind, sm)
  bad <- C[!is.na(C$id) & C$id != "T3", ]; if (nrow(bad)) { print(head(bad, 20), row.names=FALSE); stop("Amendment 49: a row of a target other than T3 changed") }
  C$analysis <- A49_LABEL; S$analysis <- A49_LABEL; wr(C, out[1]); wr(S, out[2])
  print(S[, c("file", "rows_before", "rows_after", "cells_changed", "rows_added", "rows_removed", "ids_changed")], row.names=FALSE)
  cat("\nevery changed, added or removed row with a target id is T3; wrote changes.tsv (", nrow(C), "rows) and changes_summary.tsv\n")
}
