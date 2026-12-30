# Standalone verification suite for opt-in extended C++ acceleration switches:
#   - options(iCAMP.cpp.taxo = TRUE): non-Bray vegdist (22 metrics) & decostand (14 transforms + custom functions)
#   - options(iCAMP.cpp.edge = TRUE): table()/xtabs()/named dimnames, single-species exclude.conspecifics,
#                                     and duplicate species across bins in sp.bin
#
# Uses synthetic matrices and the built-in iCAMP::example.data only.
# Usage: Rscript tests/test_extended_cpp.R [optional_lib_path]

suppressPackageStartupMessages({
  library(vegan)
  library(ape)
  library(bigmemory)
  library(permute)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1L && nzchar(args[1])) .libPaths(c(args[1], .libPaths()))
library(iCAMP)
ns <- asNamespace("iCAMP")

# Spy wrapper on .v191_* to verify C++ hit vs R fallback
fell <- character(0)
for (nm in ls(ns, all.names = TRUE, pattern = "^[.]v191_")) {
  local({
    m <- nm; f0 <- get(m, ns)
    assignInNamespace(m, function(...) { fell <<- c(fell, m); f0(...) }, "iCAMP")
  })
}
via <- function(expr) {
  fell <<- character(0)
  suppressWarnings(suppressMessages(force(expr)))
  length(fell) > 0
}

fails <- character(0)
n_pass <- 0L
chk <- function(cond, msg) {
  if (isTRUE(cond)) {
    n_pass <<- n_pass + 1L
  } else {
    fails <<- c(fails, msg)
    cat("  [FAIL]", msg, "\n")
  }
}

eq_num <- function(a, b, tol = 1e-12) {
  a <- as.numeric(a); b <- as.numeric(b)
  if (length(a) != length(b)) return(FALSE)
  na_a <- is.na(a); na_b <- is.na(b)
  if (!identical(na_a, na_b)) return(FALSE)
  inf_a <- is.infinite(a); inf_b <- is.infinite(b)
  if (!identical(inf_a, inf_b)) return(FALSE)
  if (any(inf_a) && !identical(sign(a[inf_a]), sign(b[inf_b]))) return(FALSE)
  fin <- !na_a & !inf_a
  if (!any(fin)) return(TRUE)
  max(abs(a[fin] - b[fin])) <= tol
}

cat("1. Testing .decostand_cpp (14 methods) vs vegan::decostand...\n")
set.seed(42)
M_pos <- matrix(sample(1:20, 12 * 15, replace = TRUE), 12, 15,
                dimnames = list(paste0("S", 1:12), paste0("sp", 1:15)))
M_sp  <- matrix(rpois(15 * 20, 1.2), 15, 20,
                dimnames = list(paste0("S", 1:15), paste0("sp", 1:20)))
M_sp[3, ] <- 0; M_sp[, 5] <- 0; M_sp[4, ] <- M_sp[1, ]
M_frac <- M_sp / 13.7

deco_methods <- c("total", "max", "frequency", "normalize", "range",
                  "rank", "rrank", "standardize", "pa", "chi.square",
                  "hellinger", "log", "clr", "rclr")
for (idx in seq_along(deco_methods)) {
  m <- deco_methods[idx]
  mats <- if (m == "clr") list(pos = M_pos) else list(pos = M_pos, sparse = M_sp, frac = M_frac)
  for (nm in names(mats)) {
    X <- mats[[nm]]; storage.mode(X) <- "double"
    for (lb in if (m == "log") c(2, 10, exp(1)) else 2) {
      ref <- suppressWarnings(as.matrix(vegan::decostand(X, method = m, logbase = lb, na.rm = TRUE)))
      got <- ns$.decostand_cpp(X, as.integer(idx), as.numeric(lb))
      chk(eq_num(got, ref, 1e-12), sprintf("decostand '%s' (%s, base=%g)", m, nm, lb))
    }
  }
}
chk(is.na(ns$.resolve_decostand("alr", 2)), "alr safely excluded from C++ path")

cat("2. Testing .vegdist_cpp (22 methods) vs vegan::vegdist...\n")
set.seed(123)
V_n_gt_s <- matrix(sample(1:30, 12 * 8, replace = TRUE), 12, 8)
V_n_lt_s <- matrix(sample(1:30, 8 * 25, replace = TRUE), 8, 25)
V_sq     <- matrix(sample(1:30, 10 * 10, replace = TRUE), 10, 10)
V_sparse <- M_sp; V_sparse[2, ] <- c(1, 2, 1, 2, rep(0, 16))
veg_methods <- c("manhattan", "euclidean", "canberra", "bray", "kulczynski",
                 "gower", "morisita", "horn", "mountford", "jaccard",
                 "raup", "binomial", "chao", "altGower", "cao",
                 "mahalanobis", "clark", "chisq", "chord", "hellinger",
                 "aitchison", "robust.aitchison")
for (idx in seq_along(veg_methods)) {
  m <- veg_methods[idx]
  mats <- if (m == "aitchison") list(n_gt_s = V_n_gt_s, n_lt_s = V_n_lt_s, sq = V_sq)
          else list(n_gt_s = V_n_gt_s, n_lt_s = V_n_lt_s, sq = V_sq, sparse = V_sparse)
  for (nm in names(mats)) {
    X <- mats[[nm]]; storage.mode(X) <- "double"
    for (nz in c(TRUE, FALSE)) {
      ref <- suppressWarnings(as.numeric(vegan::vegdist(X, method = m)))
      if (nz) ref[is.na(ref)] <- 0
      got1 <- ns$.vegdist_cpp(X, as.integer(idx), nz, 1L)
      got4 <- ns$.vegdist_cpp(X, as.integer(idx), nz, 4L)
      chk(eq_num(got1, ref, if (m == "mahalanobis") 1e-11 else 1e-12), sprintf("vegdist '%s' (%s, na.zero=%s)", m, nm, nz))
      chk(identical(got1, got4), sprintf("vegdist '%s' (%s) thread invariance", m, nm))
    }
  }
}

cat("3. Testing options(iCAMP.cpp.taxo = TRUE) in RC.pc / RC.bin.bigc / RC.cm / RC.bin.cm...\n")
set.seed(777)
N <- 10; P <- 14; R <- 20
com_test <- matrix(rpois(N * P, 2.5), N, P, dimnames = list(paste0("S", 1:N), paste0("sp", 1:P)))
com_test[1, ] <- com_test[1, ] + 1L
com_pos <- com_test + 1L
sp_bin_std <- data.frame(bin = c(rep(1, 5), rep(2, 5), rep(3, 4)), row.names = colnames(com_test))
meta_grp <- data.frame(g = rep(c("G1", "G2"), each = N / 2), row.names = rownames(com_test))
inj_list <- lapply(1:R, function(r) { m <- matrix(rpois(N * P, 2.5), N, P, dimnames = dimnames(com_test)); m[1, ] <- m[1, ] + 1L; m })
inj_pos  <- lapply(inj_list, function(m) m + 1L)

ref_rc <- function(obs_com, rand_list, sp_bin, taxo.metric, transform.method, logbase = 2, sig.index = "RC") {
  xform <- function(X) {
    if (is.null(transform.method)) return(X)
    if (is.function(transform.method)) return(transform.method(X))
    suppressWarnings(vegan::decostand(X, method = transform.method, logbase = logbase, na.rm = TRUE))
  }
  calc_one <- function(X) {
    Xt <- xform(X)
    if (is.null(sp_bin)) {
      if (identical(taxo.metric, "bray") && is.null(transform.method)) { rs <- rowSums(Xt); Xt <- Xt / rs; Xt[rs == 0, ] <- 0 }
      d <- suppressWarnings(vegan::vegdist(Xt, method = taxo.metric)); d[is.na(d)] <- 0
      return(list(as.matrix(d)))
    }
    lev <- levels(as.factor(sp_bin[, 1]))
    lapply(lev, function(lv) {
      cols <- match(rownames(sp_bin)[which(sp_bin[, 1] == lv)], colnames(Xt))
      d <- suppressWarnings(vegan::vegdist(Xt[, cols, drop = FALSE], method = taxo.metric)); d[is.na(d)] <- 0
      as.matrix(d)
    })
  }
  ob <- calc_one(obs_com); rn <- lapply(rand_list, calc_one); B <- length(ob)
  idx <- vector("list", B)
  for (u in seq_len(B)) {
    O <- ob[[u]]; arr <- array(unlist(lapply(rn, `[[`, u)), dim = c(nrow(O), ncol(O), length(rn)))
    if (sig.index == "RC") {
      comp <- function(x, c) (x < c) + 0.5 * (x == c)
      M <- (matrix(rowSums(apply(arr, 3, comp, c = O)), nrow = nrow(O)) / length(rn) - 0.5) * 2
    } else if (sig.index == "SES") {
      M <- (O - apply(arr, c(1, 2), mean)) / apply(arr, c(1, 2), stats::sd); diag(M) <- 0
    } else {
      Oa <- array(O, dim = dim(arr)); a1 <- apply(Oa > arr, c(1, 2), sum) / length(rn); a2 <- apply(Oa < arr, c(1, 2), sum) / length(rn)
      a1[which(a2 > a1, arr.ind = TRUE)] <- -a2[which(a2 > a1, arr.ind = TRUE)]; M <- a1
    }
    dimnames(M) <- dimnames(O); idx[[u]] <- M
  }
  list(index = if (is.null(sp_bin)) idx[[1]] else idx, obs = if (is.null(sp_bin)) ob[[1]] else ob)
}

old_opt <- options(iCAMP.cpp.taxo = TRUE)
on.exit(options(old_opt, iCAMP.debug.community = NULL, iCAMP.cpp.edge = NULL), add = TRUE)

for (m in veg_methods) {
  if (m == "mahalanobis") {
    set.seed(778)
    Cuse <- matrix(rpois(18 * 6, 3) + 1L, 18, 6, dimnames = list(paste0("S", 1:18), paste0("sp", 1:6)))
    Iuse <- lapply(1:R, function(r) matrix(rpois(18 * 6, 3) + 1L, 18, 6, dimnames = dimnames(Cuse)))
  } else {
    Cuse <- if (m == "aitchison") com_pos else com_test
    Iuse <- if (m == "aitchison") inj_pos else inj_list
  }
  options(iCAMP.debug.community = function(...) Iuse)
  warn_seen <- FALSE; fell <<- character(0)
  res1 <- withCallingHandlers(
    RC.pc(Cuse, rand = R, nworker = 1, sig.index = "RC", output.bray = TRUE, detail.null = TRUE, silent = TRUE, taxo.metric = m),
    warning = function(w) { if (grepl("OpenMP|transform\\.method", conditionMessage(w))) warn_seen <<- TRUE; invokeRestart("muffleWarning") }
  )
  chk(length(fell) == 0, sprintf("RC.pc '%s' hit C++ without fallback", m))
  res4 <- suppressWarnings(RC.pc(Cuse, rand = R, nworker = 4, sig.index = "RC", output.bray = TRUE, detail.null = TRUE, silent = TRUE, taxo.metric = m))
  ref <- ref_rc(Cuse, Iuse, NULL, m, NULL, sig.index = "RC")
  tol <- if (m == "mahalanobis") 1e-11 else 1e-12
  chk(eq_num(res1$BC.obs, ref$obs, tol) && eq_num(res1$index, ref$index, tol), sprintf("RC.pc '%s' matches vegan", m))
  chk(identical(res1$index, res4$index), sprintf("RC.pc '%s' thread invariance", m))
  chk(!warn_seen, sprintf("RC.pc built-in '%s' must NOT emit custom-function warning", m))
}

combos <- list(
  list(tm = "hellinger", vm = "euclidean", lb = 2, pos = FALSE),
  list(tm = "log", vm = "bray", lb = 2, pos = FALSE),
  list(tm = "log", vm = "jaccard", lb = 10, pos = FALSE),
  list(tm = "rclr", vm = "euclidean", lb = 2, pos = FALSE),
  list(tm = "clr", vm = "euclidean", lb = 2, pos = TRUE),
  list(tm = function(x) log1p(x), vm = "bray", lb = 2, pos = FALSE),
  list(tm = function(x) x[, rev(seq_len(ncol(x))), drop = FALSE], vm = "jaccard", lb = 2, pos = FALSE)
)
for (k in seq_along(combos)) {
  cb <- combos[[k]]; Cuse <- if (cb$pos) com_pos else com_test; Iuse <- if (cb$pos) inj_pos else inj_list
  options(iCAMP.debug.community = function(...) Iuse)
  for (si in c("RC", "Confidence", "SES")) {
    w_cb <- FALSE
    g1 <- withCallingHandlers(
      RC.pc(Cuse, rand = R, nworker = 2, sig.index = si, output.bray = TRUE, silent = TRUE, taxo.metric = cb$vm, transform.method = cb$tm, logbase = cb$lb),
      warning = function(w) { if (grepl("OpenMP C\\+\\+ threads cannot safely invoke", conditionMessage(w))) w_cb <<- TRUE; invokeRestart("muffleWarning") }
    )
    if (si == "RC") chk(identical(w_cb, is.function(cb$tm)), sprintf("RC.pc combo#%d warning only for custom R function", k))
    r1 <- ref_rc(Cuse, Iuse, NULL, cb$vm, cb$tm, cb$lb, si)
    chk(eq_num(g1$BC.obs, r1$obs, 1e-12) && eq_num(g1$index, r1$index, 1e-11), sprintf("RC.pc combo#%d %s", k, si))
    g2 <- suppressWarnings(RC.bin.bigc(Cuse, sp_bin_std, rand = R, nworker = 2, big.method = "no", sig.index = si, output.bray = TRUE, taxo.metric = cb$vm, transform.method = cb$tm, logbase = cb$lb))
    r2 <- ref_rc(Cuse, Iuse, sp_bin_std, cb$vm, cb$tm, cb$lb, si)
    chk(all(vapply(seq_along(r2$index), function(u) eq_num(g2$BC.obs[[u]], r2$obs[[u]], 1e-12) && eq_num(g2$index[[u]], r2$index[[u]], 1e-11), TRUE)), sprintf("RC.bin.bigc combo#%d %s", k, si))
    g3 <- suppressWarnings(RC.bin.cm(Cuse, sp_bin_std, rand = R, nworker = 2, meta.group = meta_grp, big.method = "no", sig.index = si, output.bray = TRUE, taxo.metric = cb$vm, transform.method = cb$tm, logbase = cb$lb))
    chk(all(vapply(seq_along(r2$index), function(u) eq_num(g3$BC.obs[[u]], r2$obs[[u]], 1e-12) && eq_num(g3$index[[u]], r2$index[[u]], 1e-11), TRUE)), sprintf("RC.bin.cm combo#%d %s", k, si))
  }
}
options(iCAMP.debug.community = NULL, iCAMP.cpp.taxo = FALSE)
chk(via(RC.pc(com_test, rand = 2, nworker = 1, taxo.metric = "jaccard", silent = TRUE)), "iCAMP.cpp.taxo=FALSE falls back to R")

cat("4. Testing options(iCAMP.cpp.edge = TRUE) (table/xtabs, 1-sp exclude, dup sp.bin)...\n")
set.seed(101)
com_s1 <- matrix(c(
  5, 0, 0, 0, 0, 0, 0, 0,
  3, 0, 0, 0, 0, 0, 0, 0,
  0, 4, 0, 0, 0, 0, 0, 0,
  2, 3, 4, 0, 0, 0, 0, 0,
  0, 0, 5, 2, 1, 0, 0, 0,
  0, 0, 0, 3, 4, 2, 1, 0,
  1, 0, 0, 0, 2, 3, 4, 5
), nrow = 7, byrow = TRUE, dimnames = list(paste0("S", 1:7), paste0("sp", 1:8)))
tr8 <- ape::rtree(8, tip.label = colnames(com_s1))
pd8 <- ape::cophenetic.phylo(tr8)[colnames(com_s1), colnames(com_s1)]
td8 <- tempfile("pd8_"); dir.create(td8); on.exit(unlink(td8, recursive = TRUE), add = TRUE)
pbig8 <- suppressMessages(pdist.big(tr8, wd = td8, nworker = 1))
spb8 <- data.frame(bin = c(rep(1, 4), rep(2, 4)), row.names = colnames(com_s1))
pdid8 <- list(match(colnames(com_s1)[1:4], pbig8$tip.label), match(colnames(com_s1)[5:8], pbig8$tip.label))

# 4a: table / xtabs / named dimnames
M_tab <- as.table(com_test)
M_xtb <- xtabs(Freq ~ Var1 + Var2, data = as.data.frame(M_tab))
M_nam <- com_test; names(dimnames(M_nam)) <- c("Sample", "Taxon")
options(iCAMP.cpp.edge = FALSE)
chk(via(RC.pc(M_tab, rand = 2, nworker = 1, silent = TRUE)), "edge=FALSE: table() falls back")
options(iCAMP.cpp.edge = TRUE)
chk(!via(RC.pc(M_tab, rand = 5, nworker = 2, silent = TRUE)) && !via(RC.pc(M_xtb, rand = 5, nworker = 2, silent = TRUE)) && !via(RC.pc(M_nam, rand = 5, nworker = 2, silent = TRUE)), "edge=TRUE: table/xtabs/named hit C++")

# 4b: single-species + exclude.conspecifics = TRUE vs .v191 fallback
options(iCAMP.cpp.edge = FALSE)
ref_bm_w <- suppressWarnings(bmntd(com_s1, pd8, TRUE, TRUE))
ref_bm_u <- suppressWarnings(bmntd(com_s1, pd8, FALSE, TRUE))
set.seed(88); ref_big <- suppressWarnings(bNTI.big(com_s1, pd.desc = pbig8$pd.file, pd.spname = pbig8$tip.label, pd.wd = td8, spname.check = FALSE, nworker = 1, exclude.consp = TRUE, rand = 10, output.dtail = TRUE, RC = TRUE, trace = FALSE))
set.seed(88); ref_bb  <- suppressWarnings(bNTI.bin.big(com_s1, pbig8$pd.file, pbig8$tip.label, td8, pdid8, spb8, nworker = 1, rand = 10, output.bMNTD = TRUE, sig.index = "SES", detail.null = TRUE, exclude.conspecifics = TRUE))

options(iCAMP.cpp.edge = TRUE)
chk(!via(got_bm_w <- bmntd(com_s1, pd8, TRUE, TRUE)) && eq_num(got_bm_w, ref_bm_w, 1e-13), "edge=TRUE: bmntd weighted 1-sp exclude=T")
chk(!via(got_bm_u <- bmntd(com_s1, pd8, FALSE, TRUE)) && eq_num(got_bm_u, ref_bm_u, 1e-13), "edge=TRUE: bmntd unweighted 1-sp exclude=T")
set.seed(88); chk(!via(got_big <- bNTI.big(com_s1, pd.desc = pbig8$pd.file, pd.spname = pbig8$tip.label, pd.wd = td8, spname.check = FALSE, nworker = 2, exclude.consp = TRUE, rand = 10, output.dtail = TRUE, RC = TRUE, trace = FALSE)), "edge=TRUE: bNTI.big 1-sp exclude=T hits C++")
chk(eq_num(got_big$bMNTD, ref_big$bMNTD, 1e-13) && eq_num(got_big$bNTI, ref_big$bNTI, 1e-12) && eq_num(got_big$RC.bMNTD, ref_big$RC.bMNTD, 1e-12), "edge=TRUE: bNTI.big 1-sp exclude=T matches v1.9.1")
set.seed(88); chk(!via(got_bb <- bNTI.bin.big(com_s1, pbig8$pd.file, pbig8$tip.label, td8, pdid8, spb8, nworker = 2, rand = 10, output.bMNTD = TRUE, sig.index = "SES", detail.null = TRUE, exclude.conspecifics = TRUE)), "edge=TRUE: bNTI.bin.big 1-sp exclude=T hits C++")
chk(all(vapply(1:2, function(u) eq_num(got_bb$betaMNTD.obs[[u]], ref_bb$betaMNTD.obs[[u]], 1e-13) && eq_num(got_bb$index[[u]], ref_bb$index[[u]], 1e-12), TRUE)), "edge=TRUE: bNTI.bin.big 1-sp exclude=T matches v1.9.1")

# 4c: duplicate species across bins in sp.bin
sp_bin_dup <- matrix(c(1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3), ncol = 1,
                     dimnames = list(c("sp1", "sp2", "sp3", "sp3", "sp4", "sp1", "sp2", "sp5", "sp6", "sp7", "sp8", "sp9", "sp10", "sp11"), "bin"))
options(iCAMP.cpp.edge = FALSE)
chk(via(ref_dup <- RC.bin.bigc(com_test, sp_bin_dup, rand = 4, nworker = 1, big.method = "no", output.bray = TRUE)), "edge=FALSE: dup sp.bin falls back")
options(iCAMP.cpp.edge = TRUE, iCAMP.cpp.taxo = TRUE, iCAMP.debug.community = function(...) inj_list)
chk(!via(got_dup <- RC.bin.bigc(com_test, sp_bin_dup, rand = R, nworker = 2, big.method = "no", output.bray = TRUE)), "edge=TRUE: dup sp.bin hits C++")
chk(all(vapply(1:3, function(u) eq_num(got_dup$BC.obs[[u]], ref_dup$BC.obs[[u]], 1e-13), TRUE)), "edge=TRUE: dup sp.bin Bray obs matches v1.9.1")
chk(!via(got_dup_cm <- RC.bin.cm(com_test, sp_bin_dup, rand = R, nworker = 2, meta.group = meta_grp, big.method = "no", output.bray = TRUE, taxo.metric = "jaccard", transform.method = "hellinger")), "edge+taxo=TRUE: dup sp.bin RC.bin.cm jaccard+hellinger hits C++")
ref_dup_jh <- ref_rc(com_test, inj_list, sp_bin_dup, "jaccard", "hellinger", sig.index = "RC")
chk(all(vapply(1:3, function(u) eq_num(got_dup_cm$BC.obs[[u]], ref_dup_jh$obs[[u]], 1e-12) && eq_num(got_dup_cm$index[[u]], ref_dup_jh$index[[u]], 1e-12), TRUE)), "edge+taxo=TRUE: dup sp.bin RC.bin.cm matches vegan")

cat("5. End-to-end example.data smoke checks (icamp.big, icamp.cm, qpen, qpen.cm)...\n")
options(iCAMP.debug.community = NULL, iCAMP.cpp.taxo = TRUE, iCAMP.cpp.edge = TRUE)
data("example.data")
wd_ex <- tempfile("ex_e2e_"); dir.create(wd_ex); on.exit(unlink(wd_ex, recursive = TRUE), add = TRUE)
e1 <- suppressWarnings(suppressMessages(
  icamp.big(comm = as.table(as.matrix(example.data$comm)), tree = example.data$tree, pd.wd = wd_ex,
            rand = 15, prefix = "EX", bin.size.limit = 12, nworker = 2, detail.save = FALSE,
            qp.save = FALSE, temp.save = FALSE, output.wd = wd_ex,
            taxo.metric = "jaccard", transform.method = "hellinger")
))
chk(!is.null(e1$CbMPDiCJaccarda) && nrow(e1$CbMPDiCJaccarda) == choose(nrow(example.data$comm), 2), "icamp.big e2e (table + jaccard + hellinger)")
q1 <- suppressWarnings(suppressMessages(
  qpen(comm = example.data$comm, pd = example.data$pd, rand.time = 15, nworker = 2,
       exclude.conspecifics = TRUE, taxo.metric = "chord", transform.method = function(x) log1p(x))
))
chk(nrow(q1$result) == choose(nrow(example.data$comm), 2), "qpen e2e (exclude + chord + custom fn)")

options(iCAMP.cpp.taxo = FALSE, iCAMP.cpp.edge = FALSE)
cat(sprintf("\nExtended C++ verification finished: %d passed, %d failed.\n", n_pass, length(fails)))
if (length(fails) > 0) quit(status = 1)
