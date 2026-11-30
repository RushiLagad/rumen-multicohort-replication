# Amendment 49 (2026-11-29): correction made after all results were seen. Published direction of T3 Chloroflexi (Li et al. 2019: higher in L-RFI CHAR steers).
# No model is refitted. With A49=1 the scripts that depend on a published direction read the corrected plan/target_keys.tsv, read the tables that 149 rebuilds
# instead of their Amendment 37, 47 and 48 originals (scripts/a49_redirect.tsv), and write under results/late_a49/ (A49_OUT overrides the base, for the
# reproduction check only). The original files are never read through a changed path without A49=1 and are never overwritten.
A49_LABEL <- "correction made after all results were seen (Amendment 49): published direction of T3 Chloroflexi; no model refitted"
a49_on <- function() Sys.getenv("A49") == "1"
a49_base <- function(root) { b <- Sys.getenv("A49_OUT"); if (nzchar(b)) b else file.path(root, "results", "late_a49") }
a49_map <- function(root) { m <- read.delim(file.path(root, "scripts", "a49_redirect.tsv"), stringsAsFactors=FALSE); setNames(m$replacement, m$original) }
# path of an input given relative to the root: its Amendment 49 replacement when A49=1 and one is listed, else the original
a49_in <- function(root, rel) { m <- a49_map(root); if (a49_on() && rel %in% names(m)) { f <- file.path(a49_base(root), m[[rel]])
  if (!file.exists(f)) stop("Amendment 49 input missing (run the earlier Amendment 49 step first): ", f); f } else file.path(root, rel) }
# the correction itself: T3 is the only key that differs from plan/target_keys_a48.tsv, and only in its direction
a49_gate <- function(root) {
  pl <- readLines(file.path(root, "plan", "ANALYSIS_PLAN.md")); stopifnot("commit Amendment 49 first" = any(grepl("^\\*\\*Amendment 49 \\(", pl)))
  stopifnot("Amendment 49 never runs on shuffled data" = !nzchar(Sys.getenv("SHUFFLE_SEED")))
  a <- read.delim(file.path(root, "plan", "target_keys_a48.tsv"), check.names=FALSE, stringsAsFactors=FALSE, quote="", colClasses="character")
  b <- read.delim(file.path(root, "plan", "target_keys.tsv"), check.names=FALSE, stringsAsFactors=FALSE, quote="", colClasses="character")
  stopifnot("target keys differ in shape" = identical(dim(a), dim(b)), identical(names(a), names(b)), identical(a$id, b$id))
  d <- which(a != b, arr.ind=TRUE); stopifnot("Amendment 49 changes only the direction of T3" = nrow(d) == 1, a$id[d[1, 1]] == "T3", names(a)[d[1, 2]] == "direction",
    a$direction[a$id == "T3"] == "not stated (CHAR)", b$direction[b$id == "T3"] == "higher in L-RFI (CHAR)") }
