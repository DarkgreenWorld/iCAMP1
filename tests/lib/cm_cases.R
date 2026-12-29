# 带多个元群落的函数（*.cm）的用例。编号：21001 起模糊用例，23001 起边角用例，30001 起逐个参数塞异常值。由 cases.R 的 make_case / run_case 调用。
CM_F <- c("bNRI.cm", "bNTI.cm", "NRI.cm", "NTI.cm", "NRI.cm.big", "NTI.cm.big", "bNRI.big.cm", "bNTI.big.cm", "bNRI.bin.cm", "bNTI.bin.cm", "RC.cm", "RC.bin.cm", "taxa.binphy.big.cm")
CM_BIG <- c("NRI.cm.big", "NTI.cm.big", "bNRI.big.cm", "bNTI.big.cm", "bNRI.bin.cm", "bNTI.bin.cm", "taxa.binphy.big.cm")
yes <- function(p = .5) runif(1) < p
# 各元群落的设定。all：可以抽到的全部物种；pool：null 不给，own 只有出现过的，wide 再加别处的物种，all 全部
cm_meta <- function(comm, all, G, pool, tab) {
  N <- nrow(comm); g <- sample(c(seq_len(G), sample.int(G, N - G, TRUE))); lev <- paste0("m", seq_len(G))
  grp <- data.frame(meta = lev[g], other = seq_len(N), row.names = rownames(comm), stringsAsFactors = FALSE); if (yes(.3)) grp <- grp[sample.int(N), ]
  use <- unique(grp[match(rownames(comm), rownames(grp)), 1])
  own <- lapply(use, function(l) colnames(comm)[colSums(comm[rownames(comm) %in% rownames(grp)[grp[, 1] == l], , drop = FALSE]) > 0]); names(own) <- use
  sp <- switch(pool, null = NULL, own = own, wide = lapply(own, function(s) sample(union(s, sample(all, rbinom(1, length(all), .4))))), all = lapply(own, function(s) sample(all)))
  p <- if (is.null(sp)) own else sp
  fr <- ab <- NULL
  if (tab != "null") {
    cn <- sample(unique(c(colnames(comm), unlist(p)))); fr <- matrix(0, length(use), length(cn), dimnames = list(use, cn)); ab <- fr
    for (l in use) { fr[l, p[[l]]] <- sample.int(N, length(p[[l]]), TRUE); x <- rexp(length(p[[l]])); ab[l, p[[l]]] <- x / sum(x) }
    if (tab == "freq") ab <- NULL else if (yes(.5)) ab <- ab[, sample.int(ncol(ab)), drop = FALSE]
    if (yes(.3)) { o <- sample.int(length(use)); fr <- fr[o, , drop = FALSE] } }
  if (!is.null(sp) && yes(.3)) sp <- sp[sample.int(length(sp))]
  if (G == 1 && yes(.3)) { grp <- NULL; if (!is.null(sp)) { names(sp) <- "Meta"; if (yes()) sp <- sp[[1]] }; if (!is.null(fr)) rownames(fr) <- "Meta"; if (!is.null(ab)) rownames(ab) <- "Meta" }
  list(group = grp, spool = sp, freq = fr, ab = ab)
}
cm_case <- function(id) {
  if (id > 30000) return(cm_arg_case(id))
  set.seed(200000 + id, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  f <- CM_F[(id - 1) %% length(CM_F) + 1]; bins <- f %in% c("bNRI.bin.cm", "bNTI.bin.cm", "RC.bin.cm"); rc <- f %in% c("RC.cm", "RC.bin.cm")
  N <- pick(list(4, 6, 9, 12)); S <- if (bins) pick(list(12, 30, 60)) else if (f == "taxa.binphy.big.cm") pick(list(30, 60, 90)) else pick(list(3, 5, 12, 30, 60)); G <- pick(list(1, 2, 2, 3))
  kind <- pick(list("plain", "plain", "plain", "single", "few", "empty", "singletons")); comm <- rand_comm(N, S, kind)
  prop <- yes(.12); if (prop) { rs <- rowSums(comm); rs[rs == 0] <- 1; comm <- comm / rs }
  if (yes(.8)) comm <- comm[, colSums(comm) > 0, drop = FALSE]
  if (ncol(comm) < 2) comm <- cbind(comm, spx = rep_len(1:2, N) / if (prop) 4 else 1)
  S <- ncol(comm); extra <- if (yes(.4)) paste0("ex", seq_len(sample.int(6, 1))); all <- c(colnames(comm), extra)
  tie <- pick(list("random", "random", "equal", "grid", "ultra")); tree <- rand_tree(length(all), tie); tree$tip.label <- sample(all)
  o <- if (yes(.6)) colnames(comm) else sample(all); o <- c(o, setdiff(all, o)); dis <- cophenetic(tree)[o, o]
  pool <- pick(list("null", "own", "wide", "wide", "all")); tab <- pick(list("null", "freq", "both", "both"))
  # 跨 bin 的函数里，池里多出来的物种一旦没抽到原版就报错：多数用例只用出现过的物种
  M <- cm_meta(comm, if (bins) colnames(comm) else all, G, if (bins && yes(.6)) "own" else pool, if (pool == "null" && tab == "freq" && yes()) "null" else tab)
  us <- pick(list("null", "sum", "scalar")); unit.sum <- switch(us, null = NULL, sum = { r <- rowSums(comm) * 2; r[r == 0] <- 1; r }, scalar = max(rowSums(comm)))
  base <- list(nworker = pick(list(1, 2, 2)), weighted = yes(.8), rand = pick(list(5, 19, 40))); sig <- pick(list("SES", "RC", "Confidence"))
  bin <- if (bins) { nb <- pick(list(2, 3)); b <- sort(rep_len(seq_len(nb), S)); names(b) <- sample(colnames(comm)); data.frame(bin.id.new = b[colnames(comm)], row.names = colnames(comm))[if (yes()) sample.int(S) else seq_len(S), , drop = FALSE] }
  nul <- c(base, list(unit.sum = unit.sum, sig.index = sig, detail.null = yes(.4))); if (is.null(unit.sum)) nul["unit.sum"] <- list(NULL)
  meta <- list(meta.group = M$group, meta.spool = M$spool); tabs <- list(meta.frequency = M$freq, meta.ab = M$ab); full <- c(meta, tabs)
  phy <- c(nul, full, list(correct.special = yes(.7), special.method = pick(list("MPD", "MNTD", "both"))))
  single <- c(base, meta, list(sig.index = pick(list("SES", "RC", "Confidence", "all"))))
  args <- switch(f,
    bNRI.cm = c(list(comm = comm, dis = dis, output.bMPD = TRUE), phy), bNTI.cm = c(list(comm = comm, dis = dis, output.bMNTD = TRUE, exclude.consp = yes(.2)), phy),
    NRI.cm = , NRI.cm.big = c(list(comm = comm), if (f == "NRI.cm") list(dis = dis), list(output.MPD = yes()), single), NTI.cm = , NTI.cm.big = c(list(comm = comm), if (f == "NTI.cm") list(dis = dis), list(output.MNTD = yes()), single),
    bNRI.big.cm = c(list(comm = comm, output.bMPD = TRUE), phy), bNTI.big.cm = c(list(comm = comm, RC = yes(), output.dtail = yes(), exclude.consp = yes(.2), trace = FALSE, unit.sum = unit.sum), base, meta),
    bNRI.bin.cm = c(list(comm = comm, sp.bin = bin, output.bMPD = TRUE), phy), bNTI.bin.cm = c(list(comm = comm, sp.bin = bin, output.bMNTD = TRUE), phy),
    RC.cm = c(list(comm = comm, output.bray = TRUE), nul, list(meta.group = M$group), tabs), RC.bin.cm = c(list(com = comm, sp.bin = bin, output.bray = TRUE, big.method = "no"), nul, list(meta.group = M$group), tabs),
    taxa.binphy.big.cm = list(tree = if (yes(.2)) ape::unroot(tree) else tree, comm = comm, meta.group = M$group, meta.frequency = M$freq, meta.ab = M$ab, ds = pick(list(.2, 1, 3)), bin.size.limit = pick(list(3, 6, 12)), bin.size.limit.eachmeta = pick(list(0, 1, 3, 6)), nworker = 2, d.cut.method = pick(list("maxpd", "maxdroot"))))
  args <- args[!vapply(args, is.null, TRUE)]
  if (f %in% c("bNRI.bin.cm", "bNTI.bin.cm", "bNRI.big.cm", "bNTI.big.cm")) args$spname.check <- yes()
  cs <- list(id = id, cm = TRUE, f = f, args = args, tree = tree, dis = dis, bin = bin, info = paste(f, "N", N, "S", S, "G", G, kind, tie, us, pool, tab, sig, if (length(extra)) "extra", if (prop) "prop", if (isTRUE(args$correct.special)) "special"))
  if (id > 23000) cm_edge(cs, (id - 23001) %/% length(CM_F) %% length(CM_EDGES) + 1) else cs
}
CM_EDGES <- c("n1", "n2", "rand1", "rand2", "df_comm", "dis_reorder", "dis_asym", "dis_col_reorder", "dis_superset", "na_comm", "na_dis", "integer", "separated", "group_factor", "group_na", "group_fewer", "group_other", "group_solo", "group_number", "group_matrix",
              "spool_vector", "spool_names", "spool_small", "spool_unknown", "spool_dup", "spool_empty_group", "tab_df", "tab_rows", "tab_missing_sp", "tab_unknown_sp", "tab_zero", "tab_na", "ab_missing_sp", "unit_zero_one", "unit_zero", "unit_na", "empty2", "no_colnames", "fraction", "hosts", "sig_own", "bin_missing", "bin_single", "bin_one", "bin_text", "bin_ten", "bad_name", "many_groups", "eachmeta", "meta_com", "two_sp", "same", "solo_each", "unit_zero_group", "unit_zero_solo", "leaf_bin", "leaf_bin2")
cm_given <- function(z) list(z$args, if (z$f %in% CM_BIG) list(z$dis, z$bigtype, isTRUE(z$sep)))
cm_edge <- function(cs, k) {
  for (j in seq_along(CM_EDGES)) { z <- cm_edge_try(cs, CM_EDGES[(k + j - 2) %% length(CM_EDGES) + 1]); if (!is.null(z) && !identical(cm_given(z), cm_given(cs))) return(z) }
  stop("边角用例没有改动输入：", cs$id)
}
cm_edge_try <- function(cs, e) {
  a <- cs$args; ck <- if (cs$f == "RC.bin.cm") "com" else "comm"; m <- a[[ck]]; N <- nrow(m); S <- ncol(m); d <- cs$dis; g <- a$meta.group; sp <- a$meta.spool; fr <- a$meta.frequency; ab <- a$meta.ab; has.spool <- !grepl("^RC|^taxa", cs$f); drop.meta <- function() { g <<- NULL; sp <<- NULL; fr <<- NULL; ab <<- NULL }
  switch(e,
    n1 = { m <- m[1, , drop = FALSE]; drop.meta() }, n2 = { m <- m[order(-rowSums(m))[1:2], , drop = FALSE]; if (yes()) drop.meta() },
    rand1 = if (!is.null(a$rand)) a$rand <- 1, rand2 = if (!is.null(a$rand)) a$rand <- 2, df_comm = m <- as.data.frame(m),
    dis_reorder = { o <- sample.int(nrow(d)); d <- d[o, o] }, dis_asym = { i <- sample.int(nrow(d), 2); d[i[1], i[2]] <- d[i[1], i[2]] + 1; d[lower.tri(d)] <- d[lower.tri(d)] * 1.25 }, dis_col_reorder = if (!is.null(a$dis)) d <- d[, sample.int(ncol(d))],
    dis_superset = if (S > 3) m <- m[, -1], na_comm = m[1, 1] <- NA, na_dis = { i <- sample.int(nrow(d), 2); d[i[1], i[2]] <- d[i[2], i[1]] <- NA },
    integer = { d <- round(d * 4); cs$bigtype <- "integer" }, separated = cs$sep <- TRUE,
    group_factor = if (!is.null(g)) g[, 1] <- factor(g[, 1], levels = c("zz", sort(unique(g[, 1]), decreasing = TRUE))), group_na = if (!is.null(g)) g[1, 1] <- NA, group_fewer = if (!is.null(g)) g <- g[-1, , drop = FALSE], group_other = if (!is.null(g)) g <- data.frame(meta = g[, 1]),
    group_solo = if (!is.null(g)) { g <- data.frame(meta = c("m1", rep("m2", nrow(g) - 1)), row.names = rownames(g)) ; sp <- NULL; fr <- NULL; ab <- NULL }, group_number = if (!is.null(g)) { g <- data.frame(meta = as.integer(factor(g[, 1])), row.names = rownames(g)); sp <- fr <- ab <- NULL }, group_matrix = if (!is.null(g)) g <- as.matrix(g[, 1, drop = FALSE]),
    spool_vector = if (has.spool) { sp <- colnames(d); if (yes()) g <- NULL }, spool_names = if (!is.null(sp) && is.list(sp)) { if (yes()) names(sp) <- NULL else names(sp)[1] <- "other" }, spool_small = if (is.list(sp)) sp[[1]] <- sp[[1]][-1], spool_unknown = if (is.list(sp)) sp[[1]] <- c(sp[[1]], "nobody"), spool_dup = if (is.list(sp)) sp[[1]] <- c(sp[[1]], sp[[1]][1]),
    spool_empty_group = if (!is.null(g) && !is.null(rownames(g))) { l <- g[1, 1]; m[rownames(m) %in% rownames(g)[g[, 1] == l], ] <- 0L }, tab_df = { if (!is.null(fr)) fr <- as.data.frame(fr); if (!is.null(ab)) ab <- as.data.frame(ab) }, tab_rows = if (!is.null(fr)) rownames(fr)[1] <- "other", tab_missing_sp = if (!is.null(fr) && ncol(fr) > 2) fr <- fr[, -which(colnames(fr) == colnames(m)[1]), drop = FALSE],
    tab_unknown_sp = if (!is.null(fr)) { fr <- cbind(fr, nobody = 1); if (!is.null(ab)) ab <- cbind(ab, nobody = .1) }, tab_zero = if (!is.null(fr)) { if (yes()) fr[1, ] <- 0 else if (!is.null(ab)) ab[1, ] <- 0 else fr[1, sample.int(ncol(fr), 1)] <- 0 }, tab_na = if (!is.null(ab)) ab[1, 1] <- NA else if (!is.null(fr)) fr[1, 1] <- NA, ab_missing_sp = if (!is.null(ab) && ncol(ab) > 2) ab <- ab[, -1, drop = FALSE],
    unit_zero_one = if ("unit.sum" %in% names(a)) { a$unit.sum <- rowSums(m); a$unit.sum[2] <- 0 }, unit_zero = if ("unit.sum" %in% names(a)) a$unit.sum <- 0, unit_na = if ("unit.sum" %in% names(a)) { a$unit.sum <- rowSums(m); a$unit.sum[2] <- NA },
    unit_zero_group = if ("unit.sum" %in% names(a) && !is.null(g) && !is.null(rownames(g))) { a$unit.sum <- rowSums(m); a$unit.sum[rownames(m) %in% rownames(g)[g[, 1] == g[1, 1]]] <- 0 },      # 整组的相对丰度都是 0
    unit_zero_solo = if ("unit.sum" %in% names(a) && S > 3) { m[-2, seq_len(if (yes()) 1 else S %/% 2)] <- 0L; m[2, 1:2] <- 3L; a$unit.sum <- rowSums(m); a$unit.sum[2] <- 0; if (yes()) ab <- NULL; if (is.null(g) || yes()) { g <- ab <- NULL; fr <- matrix(as.numeric(colSums(m) > 0), 1, dimnames = list("Meta", colnames(m))); fr[1, 1] <- 0; m[2, 3] <- 2L; m[1, 2:3] <- 2L; fr[1, 2:3] <- 1; a$unit.sum[1] <- 7 } },      # 有的物种只在 unit.sum = 0 的样本里
    leaf_bin = , leaf_bin2 = if (cs$f == "taxa.binphy.big.cm") { a$bin.size.limit <- if (e == "leaf_bin") 1 else 2; a$bin.size.limit.eachmeta <- 2; a$ds <- .02; m[, sample.int(S, S %/% 3)] <- 0L; fr <- ab <- NULL },      # 单个物种自成一个 bin，又不在任何元群落里
    empty2 = m[sample.int(N, 2), ] <- 0L, no_colnames = colnames(m) <- NULL, fraction = m <- m * (7 / 3) / max(rowSums(m * 7 / 3)) * 40, hosts = if (!is.null(a$nworker)) a$nworker <- c("localhost", "localhost"),
    sig_own = if (!is.null(a$sig.index) && !grepl("^RC", cs$f)) a$sig.index <- if (grepl("^b", cs$f)) { if (grepl("NTI", cs$f)) "bNTI" else "bNRI" } else if (grepl("NTI", cs$f)) "NTI" else "NRI",
    bin_missing = if (!is.null(cs$bin)) cs$bin <- cs$bin[-1, , drop = FALSE], bin_single = if (!is.null(cs$bin)) cs$bin[which(cs$bin[, 1] == 1)[-1], 1] <- 2, bin_one = if (!is.null(cs$bin)) cs$bin[, 1] <- 1, bin_text = if (!is.null(cs$bin)) cs$bin[, 1] <- paste0("b", cs$bin[, 1]), bin_ten = if (!is.null(cs$bin) && S >= 24) cs$bin[, 1] <- rep_len(1:11, S),
    bad_name = { colnames(m)[1] <- "nobody"; if (!is.null(a$spname.check)) a$spname.check <- FALSE }, many_groups = { g <- data.frame(meta = rownames(m), row.names = rownames(m)); sp <- fr <- ab <- NULL }, eachmeta = if (cs$f == "taxa.binphy.big.cm") a$bin.size.limit.eachmeta <- pick(list(50, 2, 8)),
    meta_com = if (cs$f == "taxa.binphy.big.cm") { l <- if (is.null(g)) "Meta" else unique(g[, 1]); a$meta.com <- lapply(l, function(i) { x <- rand_comm(5, ncol(m), "plain"); x[1, ] <- x[1, ] + 1L; colnames(x) <- colnames(m); x }); names(a$meta.com) <- l; fr <- ab <- NULL; if (yes()) { a[[ck]] <- NULL; m <- NULL; if (yes()) g <- NULL } },
    two_sp = { m <- m[, 1:2, drop = FALSE] + 1L; sp <- fr <- ab <- NULL; if (!is.null(cs$bin)) return(NULL) }, same = { m[] <- 0L; m[, sample.int(S, 1)] <- seq_len(N) + 1L },
    solo_each = if (!is.null(g) && !is.null(rownames(g)) && length(unique(g[, 1])) > 1) { l <- unique(g[, 1]); m[] <- 0L; m[cbind(seq_len(N), match(g[rownames(m), 1], l))] <- seq_len(N) + 1L; if (yes()) { sp <- NULL } else if (is.list(sp)) for (i in seq_along(l)) sp[[l[i]]] <- union(colnames(m)[i], sp[[l[i]]]); fr <- ab <- NULL })
  if (length(a$unit.sum) > 1 && !startsWith(e, "unit")) { a$unit.sum <- rowSums(m); a$unit.sum[!is.na(a$unit.sum) & a$unit.sum == 0] <- 1 }
  put <- function(k, v) if (!is.null(v)) a[[k]] <<- v else a[[k]] <<- NULL
  if (!is.null(a[[ck]])) a[[ck]] <- m; put("meta.group", g); put("meta.frequency", fr); put("meta.ab", ab); if (has.spool) put("meta.spool", sp); if (!is.null(a$dis)) a$dis <- d; if (!is.null(cs$bin)) a$sp.bin <- cs$bin
  cs$dis <- d; cs$args <- a; cs$info <- paste(cs$info, "|", e); cs
}
cm_files <- function(cs, d) {
  dir.create(d); p <- bigmemory::big.matrix(nrow(cs$dis), ncol(cs$dis), type = if (is.null(cs$bigtype)) "double" else cs$bigtype, separated = isTRUE(cs$sep), backingfile = "pd.bin", backingpath = d, descriptorfile = "pd.desc")
  p[, ] <- unname(cs$dis); bigmemory::flush(p)
}
run_cm <- function(cs, wd, err) {
  a <- cs$args
  if (cs$f %in% CM_BIG) {
    d <- file.path(wd, paste0("c", cs$id)); unlink(d, recursive = TRUE); cm_files(cs, d); a <- c(a, list(pd.desc = "pd.desc", pd.spname = colnames(cs$dis), pd.wd = d))
    if (!is.null(cs$bin)) a$pdid.bin <- lapply(sort(unique(cs$bin[, 1])), function(b) match(rownames(cs$bin)[cs$bin[, 1] == b], colnames(cs$dis)))
  }
  set.seed(7 + cs$id); err(do.call(getExportedValue("iCAMP", cs$f), a))
}
## 逐个参数塞异常值 --------------------------------------------------------------------------------------------
if (exists("ARG_F")) {
CM_A <- c(CM_F, "icamp.cm", "icamp.cm2", "qpen.cm")
B0 <- local({ set.seed(12, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection"); m <- A0$m; g <- data.frame(g = rep(c("a", "b"), 3), row.names = rownames(m), stringsAsFactors = FALSE); S <- ncol(m)
  s <- list(a = colnames(m), b = rev(colnames(m))); fr <- matrix(as.numeric(sample.int(6, 2 * S, TRUE)), 2, dimnames = list(c("a", "b"), colnames(m))); ab <- fr * runif(2 * S); ab <- ab / rowSums(ab)
  mc <- lapply(1:2, function(i) { x <- matrix(1L + rpois(4 * S, 3), 4, dimnames = list(paste0("k", 1:4), colnames(m))); x }); names(mc) <- c("a", "b"); list(g = g, s = s, fr = fr, ab = ab, mc = mc) })
SPOOL <- list(ok = function(s) s, one = function(s) s[1], swapped = function(s) s[2:1], more = function(s) c(s, c = list("sp1")), unnamed = unname, other_n = function(s) setNames(s, c("a", "x")), dup_n = function(s) setNames(s, c("a", "a")), na_n = function(s) setNames(s, c("a", NA)), vec = function(s) s[[1]], fac = function(s) lapply(s, factor), num = function(s) lapply(s, seq_along), na = function(s) { s[[1]][2] <- NA; s }, blank = function(s) { s[[1]][2] <- ""; s }, dup = function(s) { s[[1]][2] <- s[[1]][1]; s }, longer_dup = function(s) { s[[1]] <- c(s[[1]], s[[1]][1:2]); s },
  short = function(s) { s[[1]] <- s[[1]][1:3]; s }, unknown = function(s) { s[[2]][1] <- "nobody"; s }, more_unknown = function(s) { s[[2]] <- c(s[[2]], "nobody"); s }, empty1 = function(s) { s[[1]] <- character(0); s }, null1 = function(s) list(a = NULL, b = s$b), named_el = function(s) lapply(s, function(x) setNames(x, x)), df = function(s) as.data.frame(s, stringsAsFactors = FALSE), mat = function(s) do.call(cbind, s), nested = function(s) lapply(s, as.list), cls = function(s) structure(s, class = "odd"), attr = function(s) { attr(s, "k") <- 1; s }, none = function(s) list())
TAB <- list(ok = function(x) x, df = as.data.frame, int = function(x) { x <- ceiling(x); storage.mode(x) <- "integer"; x }, lgl = function(x) x > 0, chr = function(x) { storage.mode(x) <- "character"; x }, one_row = function(x) x[1, , drop = FALSE], swapped = function(x) x[2:1, ], more_row = function(x) rbind(x, c = 1), other_rn = function(x) { rownames(x)[2] <- "x"; x }, no_rn = function(x) { rownames(x) <- NULL; x }, dup_rn = function(x) { rownames(x)[2] <- "a"; x }, na_rn = function(x) { rownames(x)[2] <- NA; x }, no_cn = function(x) { colnames(x) <- NULL; x },
  shuffled = function(x) x[, ncol(x):1], fewer = function(x) x[, -(1:3)], more = function(x) cbind(x, extra = 1), more_known = function(x) x[, c(1:12, 3)], other_cn = function(x) { colnames(x)[1] <- "nobody"; x }, dup_cn = function(x) { colnames(x)[2] <- colnames(x)[1]; x }, na_cn = function(x) { colnames(x)[1] <- NA; x }, na = function(x) { x[1, 2] <- NA; x }, nan = function(x) { x[2, 2] <- NaN; x }, neg = function(x) { x[1, 2] <- -1; x }, inf = function(x) { x[1, 2] <- Inf; x }, zero = function(x) x * 0, zero1 = function(x) { x[1, ] <- 0; x },
  some0 = function(x) { x[1, 1:9] <- 0; x[2, 6:12] <- 0; x }, tiny = function(x) x * 1e-310, huge = function(x) x * 1e307, wide = function(x) { x[, 1] <- 1e-300; x[, 2] <- 1e30; x }, vec = function(x) x[1, ], list = as.list, table = as.table, attr = function(x) { attr(x, "k") <- 1; x }, frac = function(x) x / 7, no_row = function(x) x[0, , drop = FALSE], no_col = function(x) x[, 0, drop = FALSE])
MCOM <- list(ok = function(x) x, mat = function(x) x[[1]], df = function(x) lapply(x, as.data.frame), one = function(x) x[1], swapped = function(x) x[2:1], more = function(x) c(x, c = x[1]), unnamed = unname, other_n = function(x) setNames(x, c("a", "x")), less_sp = function(x) { x[[1]] <- x[[1]][, 1:6]; x }, more_sp = function(x) { x[[1]] <- cbind(x[[1]], extra = 1L); x }, zero_sp = function(x) { x[[1]][, 2] <- 0L; x }, na = function(x) { x[[1]][1, 2] <- NA; x }, no_cn = function(x) lapply(x, unname), one_row = function(x) lapply(x, function(z) z[1, , drop = FALSE]), chr = function(x) lapply(x, function(z) { storage.mode(z) <- "character"; z }), empty = function(x) list(), empty_row = function(x) { x[[1]][2, ] <- 0L; x }, prop = function(x) lapply(x, function(z) z / rowSums(z)))
cm_base <- function(f, v) {
  m <- A0$m; g <- B0$g; bg <- list(pd.desc = "pd.desc", pd.spname = colnames(A0$d), pd.wd = quote(WD)); s <- if (v != 1) list(meta.spool = B0$s); tb <- if (v == 2) list(meta.frequency = B0$fr, meta.ab = B0$ab) else if (v == 1) list(meta.frequency = B0$fr)
  sig <- c("SES", "RC", "Confidence")[v + 1]; ph <- c(list(nworker = if (v == 0) 1 else 2, rand = 4, meta.group = g), if (v == 0) s, if (v > 0) tb, list(correct.special = v > 0, detail.null = v == 2, sig.index = sig, weighted = v != 1))
  one <- list(comm = m, meta.group = g, meta.spool = if (v == 1) lapply(B0$s, rev) else B0$s, nworker = if (v == 0) 1 else 2, rand = 4, sig.index = c("SES", "RC", "all")[v + 1], weighted = v != 1)
  ic <- list(comm = m, tree = A0$t, pd.wd = quote(NEW), output.wd = quote(NEW), rand = 4, nworker = 2, bin.size.limit = c(4, 4, 3)[v + 1], ds = 1, detail.save = TRUE, qp.save = FALSE, detail.null = v == 2, sig.index = c("SES.RC", "Confidence", "RC")[v + 1], phylo.rand.scale = c("within.bin", "across.all", "both")[v + 1], phylo.metric = c("bMPD", "bMNTD", "both")[v + 1], taxa.rand.scale = c("across.all", "within.bin", "both")[v + 1])
  switch(f, bNRI.cm = c(list(comm = m, dis = A0$d, output.bMPD = TRUE), ph), bNTI.cm = c(list(comm = m, dis = A0$d, output.bMNTD = TRUE), ph), NRI.cm = , NTI.cm = c(one, list(dis = A0$d)), NRI.cm.big = , NTI.cm.big = c(one, bg),
    bNRI.big.cm = c(list(comm = m), bg, ph), bNTI.big.cm = c(list(comm = m, meta.group = g, rand = 4, nworker = if (v == 0) 1 else 2, RC = v == 1, output.dtail = v == 2, trace = FALSE), s, bg), bNRI.bin.cm = , bNTI.bin.cm = c(list(comm = m, sp.bin = A0$b, pdid.bin = A0$p), bg, ph[names(ph) != "meta.spool"]),
    RC.cm = c(list(comm = m, meta.group = g, rand = 4, nworker = 2, sig.index = sig, detail.null = v == 2, output.bray = v > 0, weighted = v != 1), tb), RC.bin.cm = c(list(com = m, sp.bin = A0$b, meta.group = g, rand = 4, nworker = 2, big.method = "no", sig.index = sig, detail.null = v == 2, output.bray = v > 0), tb),
    taxa.binphy.big.cm = c(list(tree = A0$t), if (v != 1) list(comm = m), list(meta.group = g, pd.desc = "pd.desc", pd.spname = colnames(A0$d), pd.wd = quote(WD), ds = c(.02, .1, .01)[v + 1], bin.size.limit = c(2, 3, 2)[v + 1], bin.size.limit.eachmeta = c(1, 2, 0)[v + 1], nworker = 2), if (v == 1) list(meta.frequency = B0$fr, meta.ab = B0$ab)),
    icamp.cm = c(ic, list(meta.group = g), if (v > 0) list(meta.frequency = B0$fr, meta.ab = B0$ab)), icamp.cm2 = c(ic, list(meta.group.phy = g), if (v > 0) list(meta.group.tax = g, meta.frequency.tax = B0$fr, meta.ab.tax = B0$ab)),
    qpen.cm = c(list(comm = m, pd = A0$d, meta.group = g, rand.time = 4, nworker = 2, project = "T", wd = quote(NEW), output.detail = v == 1, ab.weight = v != 1), if (v == 2) list(meta.com = B0$mc)))
}
cm_obj <- function(a) if (grepl("^meta[.]group", a)) GROUP else if (grepl("^meta[.]com", a)) MCOM else if (grepl("^meta[.](ab|frequency)", a)) TAB else if (a == "meta.spool") SPOOL else if (a %in% c("comm", "com")) COMM else if (a %in% c("dis", "pd")) DIS else if (a == "sp.bin") BIN else if (a == "pdid.bin") PDID else if (a == "unit.sum") UNIT else if (a == "tree") TREE
cm_new <- function(k, v) { o <- cm_obj(k)[[v]]; if (grepl("^meta[.]group", k)) o(A0$m) else if (grepl("^meta[.]com", k)) o(B0$mc) else if (grepl("^meta[.]frequency", k)) o(B0$fr) else if (grepl("^meta[.]ab", k)) o(B0$ab) else if (k == "meta.spool") o(B0$s) else if (k %in% c("comm", "com", "unit.sum")) o(A0$m) else if (k %in% c("dis", "pd")) o(A0$d) else if (k == "sp.bin") o(A0$b) else if (k == "pdid.bin") o(A0$p) else o(A0$t) }
CM_LIST <- local({ out <- NULL; add <- function(f, a, v, kind) out <<- c(out, list(data.frame(f = f, a = a, v = v, kind = kind, stringsAsFactors = FALSE)))
  for (f in CM_A) { ic <- grepl("^icamp|^qpen", f); for (a in names(formals(getExportedValue("iCAMP", f)))) {
    if (!is.null(o <- cm_obj(a))) add(f, a, names(o), "obj"); if (!is.null(STR[[a]])) add(f, a, STR[[a]], "str")
    v <- if (ic) SHORT else names(VALUES); if (a == "nworker") v <- setdiff(v, c("x", "\"1\"", "TRUE", "FALSE", "list1", "factor1")); if (grepl("(file|wd)$", a)) v <- intersect(v, c("NULL", "NA", "c(1,2)", "missing", "chr0", "1", "lazy")); if (a %in% c("rand", "rand.time")) v <- setdiff(v, "missing"); add(f, a, v, "val")
    if (a == "pd.desc") add(f, a, FILES, "file") }
    add(f, "none", as.character(1:3), "plain") }
  one <- do.call(rbind, out); one$a2 <- ""; one$v2 <- ""; one$kind2 <- ""
  set.seed(78); two <- do.call(rbind, lapply(CM_A, function(f) { x <- one[one$f == f & !(one$kind %in% c("file", "plain")) & !(one$a == "rand" & one$v == "Inf_"), ]; n <- if (grepl("^icamp|^qpen", f)) 60 else 150; i <- sample(nrow(x), 3 * n, TRUE); j <- sample(nrow(x), 3 * n, TRUE); k <- which(x$a[i] != x$a[j])[1:n]; y <- x[i[k], ]; y$a2 <- x$a[j[k]]; y$v2 <- x$v[j[k]]; y$kind2 <- x$kind[j[k]]; y }))
  z <- rbind(one, two); rownames(z) <- NULL; z })
CM_N <- nrow(CM_LIST)
cm_arg_case <- function(id) {
  z <- CM_LIST[id - 30000, ]; v <- if (z$kind == "plain") as.integer(z$v) - 1L else (id * 7L) %% 3L; a <- cm_base(z$f, v); set.seed(id)
  put <- function(a, k, v, kind) { if (kind %in% c("file", "plain")) return(a); new <- switch(kind, val = VALUES[[v]], str = v, obj = cm_new(k, v)); if (inherits(new, "missing_arg")) a[[k]] <- NULL else a[k] <- list(new); a }
  a <- put(a, z$a, z$v, z$kind); if (nzchar(z$a2)) a <- put(a, z$a2, z$v2, z$kind2); ic <- grepl("^icamp", z$f)
  if (ic && "output.wd" %in% names(a) && is.null(a$output.wd)) a$temp.save <- FALSE      # 同 arg_case：否则存到盘符根目录
  if (z$f == "qpen.cm" && any(c("pd.big.wd", "pd.big.spname") %in% c(z$a, z$a2)) && v < 2) { if (z$a != "pd" && z$a2 != "pd") a$pd <- list("pd.desc"); if (z$a != "pd.big.wd" && z$a2 != "pd.big.wd") a$pd.big.wd <- quote(WD); if (z$a != "pd.big.spname" && z$a2 != "pd.big.spname") a$pd.big.spname <- colnames(A0$d) }
  if (ic && z$kind == "file") { a$pd.wd <- quote(WD); if (v == 1) { a$pd.desc <- "pd.desc"; a$pd.spname <- colnames(A0$d) } else a$pd.desc <- NULL }
  big <- function(x) tryCatch(isTRUE(nrow(A0$m) > x), error = function(e) FALSE)
  loop <- if (z$f == "RC.bin.cm") is.null(a$big.method) || isTRUE(try(as.vector(a$big.method[[1]]) == "loop", silent = TRUE)) else ic && "N.forloop" %in% names(a) && big(a$N.forloop)
  list(id = id, f = z$f, arg = TRUE, cm = TRUE, loop = loop, args = a, file = if (z$kind == "file") z$v else "", info = paste(z$f, z$a, z$v, if (nzchar(z$a2)) paste("+", z$a2, z$v2), "| v", v))
}
}
