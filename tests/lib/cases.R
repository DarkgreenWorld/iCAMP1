# 模糊测试用例：由种子确定的随机输入和参数。make_case(id) 在原版、新版两个进程里得到相同的内容。
suppressPackageStartupMessages(library(ape))
pick <- function(x) x[[sample.int(length(x), 1)]]
rand_comm <- function(N, S, kind) {
  p <- exp(rnorm(S, 0, pick(list(0.3, 1.5, 3))))
  m <- t(sapply(seq_len(N), function(i) {
    x <- integer(S); k <- max(1, rbinom(1, S, pick(list(0.1, 0.3, 0.7))))
    id <- sample.int(S, k); x[id] <- 1L + rpois(k, 20 * p[id] / max(p)); x }))
  if (S == 1) m <- matrix(m, ncol = 1)
  if (kind == "single" && N > 3) { a <- sample.int(S, 1); for (i in 1:3) { v <- m[i, a] + 1L; m[i, ] <- 0L; m[i, a] <- v } }
  if (kind == "few" && N > 3) for (i in 1:3) { v <- m[i, ]; v[-sample.int(S, min(2, S))] <- 0L; if (sum(v) == 0) v[1] <- 2L; m[i, ] <- v }
  if (kind == "empty" && N > 3) m[sample.int(N, 1), ] <- 0L
  if (kind == "singletons") m[] <- as.integer(m > 0)
  dimnames(m) <- list(paste0("s", seq_len(N)), paste0("sp", seq_len(S)))
  m
}
rand_tree <- function(S, tie) {
  if (tie == "equal") { t <- rtree(S); t$edge.length[] <- 1 } else if (tie == "grid") { t <- rtree(S); t$edge.length <- sample(1:4, length(t$edge.length), TRUE) / 8
  } else if (tie == "ultra") t <- rcoal(S) else t <- rtree(S)
  t$tip.label <- paste0("sp", seq_len(S)); t
}
FUNS <- c("bNRIn.p", "bNTIn.p", "NRI.p", "NTI.p", "bNRI.bin.big", "bNTI.bin.big", "RC.pc", "RC.bin.bigc", "bNTI.big",
          "bmntd", "mntdn", "bmntd.big", "tree")
make_case <- function(id) {
  if (id > 20000) return(cm_case(id))
  if (id > 6000) return(arg_case(id))
  if (id > 5000) return(stop_case(id))
  set.seed(100000 + id, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  f <- FUNS[(id - 1) %% length(FUNS) + 1]
  bins <- f %in% c("bNRI.bin.big", "bNTI.bin.big", "RC.bin.bigc")
  N <- pick(list(3, 5, 8, 12)); S <- if (bins) pick(list(12, 30, 60)) else pick(list(2, 3, 5, 12, 30, 80))
  kind <- pick(list("plain", "plain", "single", "few", "empty", "singletons"))
  comm <- rand_comm(N, S, kind)
  prop <- runif(1) < 0.15
  if (prop) { rs <- rowSums(comm); rs[rs == 0] <- 1; comm <- comm / rs }
  if (bins || f %in% c("bNTI.big", "bmntd.big")) comm <- comm[, colSums(comm) > 0, drop = FALSE]
  if (ncol(comm) < 2) comm <- cbind(comm, spx = rep_len(1:2, N) / if (prop) 4 else 1)
  S <- ncol(comm)
  tie <- pick(list("random", "random", "equal", "grid", "ultra"))
  tree <- rand_tree(max(S, 2), tie); tree$tip.label <- colnames(comm)[seq_len(max(S, 2))]
  dis <- cophenetic(tree)[colnames(comm), colnames(comm)]
  us <- pick(list("null", "sum", "scalar"))
  unit.sum <- switch(us, null = NULL, sum = { r <- rowSums(comm) * 2; r[r == 0] <- 1; r }, scalar = max(rowSums(comm)))
  rand <- pick(list(5, 19, 40)); weighted <- runif(1) < 0.75
  sig <- pick(list("SES", "RC", "Confidence"))
  sm <- pick(list("MPD", "MNTD", "both"))
  base <- list(nworker = 2, weighted = weighted, rand = rand)
  nul <- c(base, list(unit.sum = unit.sum, sig.index = sig, detail.null = runif(1) < 0.4))
  if (is.null(unit.sum)) nul["unit.sum"] <- list(NULL)
  phy <- c(nul, list(correct.special = runif(1) < 0.7, special.method = sm))
  bin <- NULL
  if (bins) {
    nb <- pick(list(2, 3)); b <- sort(rep_len(seq_len(nb), S)); names(b) <- sample(colnames(comm))
    bin <- data.frame(bin.id.new = b[colnames(comm)], row.names = colnames(comm))
  }
  args <- switch(f,
    bNRIn.p = c(list(comm = comm, dis = dis, output.bMPD = TRUE), phy),
    bNTIn.p = c(list(comm = comm, dis = dis, output.bMNTD = TRUE, exclude.consp = runif(1) < 0.2), phy),
    NRI.p = c(list(comm = comm, dis = dis, output.MPD = runif(1) < 0.5, sig.index = pick(list("SES", "RC", "Confidence", "all"))), base),
    NTI.p = c(list(comm = comm, dis = dis, output.MNTD = runif(1) < 0.5, sig.index = pick(list("SES", "RC", "Confidence", "all"))), base),
    bNRI.bin.big = c(list(comm = comm, sp.bin = bin, output.bMPD = TRUE), phy),
    bNTI.bin.big = c(list(comm = comm, sp.bin = bin, output.bMNTD = TRUE), phy),
    RC.pc = c(list(comm = comm, output.bray = TRUE), nul),
    RC.bin.bigc = c(list(com = comm, sp.bin = bin, output.bray = TRUE, big.method = "no"), nul),
    bNTI.big = c(list(comm = comm, RC = runif(1) < 0.5, output.dtail = runif(1) < 0.5, exclude.consp = runif(1) < 0.2, trace = FALSE), base),
    bmntd = list(comm = comm, pd = dis, abundance.weighted = weighted, exclude.conspecifics = runif(1) < 0.3, unit.sum = unit.sum),
    mntdn = list(comm = comm, pd = dis, abundance.weighted = weighted),
    bmntd.big = list(comm = comm, abundance.weighted = weighted, exclude.conspecifics = runif(1) < 0.3, unit.sum = unit.sum),
    tree = list())
  if (f == "bNTI.big" && runif(1) < 0.4) args$meta.group <- data.frame(g = rep_len(c("a", "b"), N), row.names = rownames(comm))
  cs <- list(id = id, f = f, args = args, tree = tree, dis = dis, bin = bin, info = paste(f, "N", N, "S", S, kind, tie, us, if (prop) "prop"),
       limit = pick(list(3, 6, 12)), ds = pick(list(0.2, 1, 3)), cut = pick(list("maxpd", "maxdroot")))
  if (id > 3000) edge_case(cs, (id - 3001) %/% length(FUNS) %% length(EDGES) + 1) else cs
}
# 边角用例（id 3001 起）：在普通用例上再改一处。用不上的函数保持原样。
EDGES <- c("n1", "n2", "rand1", "rand2", "df_auto_names", "dis_same_reorder", "dis_col_reorder", "dis_superset", "dis_df", "dis_dist", "na_comm", "na_dis",
           "big_integer", "big_separated", "meta_named", "meta_zero", "meta_all_zero", "unit_zero_scalar", "unit_zero_one", "named_cut", "no_names", "group_na",
           "fraction", "hosts", "many_samples", "cancel_sum", "bad_name")
# 这一种用不到这个函数上（输入没有任何变化）就顺次换下一种，保证每组都真的改了输入
edge_case <- function(cs, k) {
  given <- function(z) c(z$args, if (z$f == "tree") list(z$tree), if (grepl("[.]big$", z$f)) list(z$dis, z$bigtype, isTRUE(z$sep)))      # 真正交给函数的东西
  for (j in seq_along(EDGES)) { z <- edge_try(cs, (k + j - 2) %% length(EDGES) + 1); if (!identical(given(z), given(cs))) return(z) }
  stop("边角用例没有改动输入：", cs$id)
}
edge_try <- function(cs, k) {
  e <- EDGES[k]; a <- cs$args; cm <- if (cs$f == "RC.bin.bigc") "com" else "comm"; dn <- if (cs$f %in% c("bmntd", "mntdn")) "pd" else "dis"
  S <- ncol(cs$dis); m <- a[[cm]]; has <- !is.null(m); d <- a[[dn]]
  if (e == "n1" && has) m <- m[1, , drop = FALSE]
  if (e == "n2" && has) m <- m[order(-rowSums(m))[1:2], , drop = FALSE]
  if (e %in% c("n1", "n2") && length(a$unit.sum) > 1) a$unit.sum <- a$unit.sum[match(rownames(m), names(a$unit.sum))]
  if (e == "n1" && has && !is.null(a$meta.group)) a$meta.group <- a$meta.group[1, , drop = FALSE]
  if (e == "rand1" && !is.null(a$rand)) a$rand <- 1
  if (e == "rand2" && !is.null(a$rand)) a$rand <- 2
  if (e == "df_auto_names" && has) { m <- as.data.frame(m); rownames(m) <- NULL; if (!is.null(a$meta.group)) { a$meta.group <- data.frame(g = a$meta.group[, 1]) } }
  if (!is.null(d)) {
    o <- sample.int(S)
    if (e == "dis_same_reorder") d <- d[o, o]
    if (e == "dis_col_reorder") d <- d[, o]
    if (e == "dis_superset" && ncol(m) > 3) { m <- m[, -1]; if (length(a$unit.sum) > 1) a$unit.sum <- { r <- rowSums(m); r[r == 0] <- 1; r } }
    if (e == "dis_df") d <- as.data.frame(d)
    if (e == "dis_dist" && cs$f %in% c("bmntd", "mntdn")) { d <- as.dist(d); a$check.name <- if (cs$f == "mntdn") FALSE; a$spname.check <- if (cs$f == "bmntd") FALSE }
  }
  if (e == "na_comm" && has) m[1, 1] <- NA
  if (e == "na_dis" && S > 2) { i <- sample.int(S, 2); if (!is.null(d)) d[i[1], i[2]] <- d[i[2], i[1]] <- NA; cs$dis[i[1], i[2]] <- cs$dis[i[2], i[1]] <- NA }
  if (e == "big_integer") { cs$dis <- round(cs$dis * 4); cs$bigtype <- "integer" }
  if (e == "big_separated") cs$sep <- TRUE
  if (e %in% c("meta_named", "meta_zero", "meta_all_zero") && cs$f %in% c("RC.pc", "RC.bin.bigc")) {
    p <- runif(ncol(m)); names(p) <- colnames(m); if (e == "meta_named") { p <- sample(p); if (runif(1) < .5) names(p) <- NULL }
    if (e == "meta_zero") p[sample.int(length(p), length(p) %/% 2)] <- 0
    if (e == "meta_all_zero") p[] <- 0
    a$meta.ab <- p }
  if (e == "unit_zero_scalar" && "unit.sum" %in% names(a)) a$unit.sum <- 0
  if (e == "unit_zero_one" && "unit.sum" %in% names(a)) { a$unit.sum <- rowSums(m); a$unit.sum[2] <- 0 }
  if (e == "named_cut" && !is.null(a$correct.special)) { a$correct.special <- TRUE; a$ses.cut <- c(x = 1.96); a$rc.cut <- c(y = 0.95); a$conf.cut <- c(z = 0.975) }
  if (e == "no_names" && cs$f %in% c("NRI.p", "NTI.p", "mntdn")) { m <- unname(m); d <- unname(d); a$check.name <- FALSE }
  if (e == "group_na" && cs$f == "bNTI.big") a$meta.group <- data.frame(g = rep_len(c(NA, "a", "b", "a"), nrow(m)), row.names = rownames(m))
  if (e %in% c("fraction", "cancel_sum") && has) {      # 行和的舍入与累加顺序有关
    m <- if (e == "fraction") m * (7 / 3) else m * 2^sample(c(0, -30, -52, -53), ncol(m), TRUE)[col(m)]
    if (cs$f %in% c("RC.pc", "RC.bin.bigc")) m <- m / max(rowSums(m)) * 40 }
  if (e == "hosts" && !is.null(a$nworker)) a$nworker <- c("localhost", "localhost")
  if (e == "many_samples" && cs$f %in% c("RC.pc", "RC.bin.bigc")) {      # 样本对超过一个分块（16384）
    m <- m[rep_len(seq_len(nrow(m)), 190), ]; m[] <- m + rpois(length(m), .3); rownames(m) <- paste0("s", 1:190); a$rand <- 5
    if (length(a$unit.sum) > 1) a$unit.sum <- rowSums(m) + 1 }
  if (e == "bad_name" && has) { if (cs$f %in% c("bNTI.big", "bmntd.big")) { colnames(m)[1] <- "nobody"; a$spname.check <- FALSE } }
  if (has) a[[cm]] <- m
  if (!is.null(d)) a[[dn]] <- d
  if (cs$f == "tree") { cs$tree <- edge_tree(cs$tree, k); cs$skip <- k %% 6 == 2 }      # postorder：原版的 tree.droot、taxa.binphy.big 死循环，只比其余函数
  cs$args <- a; cs$info <- paste(cs$info, "|", if (cs$f == "tree") paste("tree", k %% 6) else e); cs
}
# 原版会报错的情形和退化数据（id 5001 起）：新版默认必须和原版一样报错，或者一样算
STOPS <- list(bNRIn.p = c("n2", "same", "diff", "simple", "sig_own", "hosts", "workers", "empty2", "tied"), NRI.p = c("n2", "same", "diff", "hosts", "workers", "two_sp"),
  bNRI.bin.big = c("n2", "same", "diff", "bin_single", "bin_one", "bin_jump", "bin_text", "bin_columns", "bin_level", "sig_own", "hosts", "empty2", "tied"), RC.pc = c("n2", "same", "diff", "hosts", "workers", "empty2", "two_sp"),
  RC.bin.bigc = c("n2", "same", "diff", "bin_single", "bin_one", "bin_jump", "bin_text", "bin_columns", "bin_level", "loop_ses", "hosts"), bNTI.big = c("n2", "same", "diff", "hosts", "workers", "two_sp"),
  bmntd = c("n2", "same", "diff", "two_sp"), mntdn = c("n2", "same", "diff", "two_sp"), bmntd.big = c("n2", "same", "diff", "two_sp"))
STOPS$bNTIn.p <- setdiff(STOPS$bNRIn.p, "simple"); STOPS$NTI.p <- STOPS$NRI.p; STOPS$bNTI.bin.big <- STOPS$bNRI.bin.big
stop_case <- function(id) {
  fs <- names(STOPS); f <- fs[(id - 5001) %% length(fs) + 1]; j <- (id - 5001) %/% length(fs); e <- STOPS[[f]][j %% length(STOPS[[f]]) + 1]
  cs <- make_case(1300 * 2 + match(f, FUNS) + 13 * (j %% 30)); set.seed(900000 + id); a <- cs$args; cm <- if (f == "RC.bin.bigc") "com" else "comm"; m <- a[[cm]]; N <- nrow(m); S <- ncol(m); yes <- function() runif(1) < .5
  if ("correct.special" %in% names(a)) { a$correct.special <- e != "n2" || yes(); a$detail.null <- yes() }
  if ("output.dtail" %in% names(a)) a$output.dtail <- yes()
  if (!is.null(a$meta.group) && e %in% c("n2", "same", "diff", "empty2", "tied")) a$meta.group <- NULL
  k <- if (e == "n2") 2 else pick(list(2, 3, 4, 6))
  if (e %in% c("n2", "same", "diff", "empty2", "tied")) m <- m[rep_len(order(-rowSums(m)), k), , drop = FALSE]
  if (e %in% c("same", "diff", "empty2")) { v <- rowSums(m); if (max(v) > 1) v <- pmax(1, round(v)) else v[] <- 1; s <- if (e == "diff") rep_len(sample.int(S, min(S, pick(list(2, 5)))), k) else rep(sample.int(S, 1), k); m[] <- 0; m[cbind(seq_len(k), s)] <- v
    if (e == "empty2") m[sample.int(k, max(1, k - 2)), ] <- 0
    if (yes() && e != "empty2") m[1, ] <- m[1, ] + (runif(S) < .5) * v[1] }
  if (e == "tied" && !is.null(a$dis)) { a$dis[] <- 1; diag(a$dis) <- 0 }
  if (e == "tied") { cs$dis[] <- 1; diag(cs$dis) <- 0 }
  if (e == "two_sp") { m <- m[, 1:2, drop = FALSE] + 1; if (cs$f == "bNTI.big" && max(rowSums(m)) < 1) m <- m * 2 }
  if (e %in% c("n2", "same", "diff", "empty2", "tied")) rownames(m) <- paste0("s", seq_len(k))
  if (length(a$unit.sum) > 1) { a$unit.sum <- rowSums(m); a$unit.sum[a$unit.sum == 0] <- 1 }
  if (e == "hosts") a$nworker <- c("localhost", "localhost")
  if (e == "workers") a$nworker <- pick(list(c(2, 2), NULL, NA, "localhost", 1.5, TRUE)); if (e == "workers" && is.null(a$nworker)) a["nworker"] <- list(NULL)
  if (e == "simple") { a$special.method <- "Simple"; a$correct.special <- a$detail.null <- TRUE }
  if (e == "sig_own") a$sig.index <- if (grepl("NTI", f)) "bNTI" else "bNRI"
  if (e == "loop_ses") { a$big.method <- "loop"; a$sig.index <- "SES"; a$detail.null <- FALSE }
  if (startsWith(e, "bin_")) { b <- cs$bin[, 1]; one <- which(b == 1)
    if (e == "bin_single") b[one[-1]] <- 2
    if (e == "bin_one") b[] <- 1
    if (e == "bin_jump") b <- b * 2 + 1
    if (e == "bin_text") b <- paste0("bin", b)
    b <- if (e == "bin_level") factor(b, levels = 1:(max(b) + 1)) else b
    cs$bin <- a$sp.bin <- data.frame(b = b, row.names = rownames(cs$bin), stringsAsFactors = FALSE)
    if (e == "bin_columns") a$sp.bin <- data.frame(b = b, old = rev(b), row.names = rownames(cs$bin)) }
  a[[cm]] <- m; cs$args <- a; cs$id <- id; cs$info <- paste(f, "N", nrow(m), "S", ncol(m), a$sig.index, if (isTRUE(a$correct.special)) "special", if (isTRUE(a$detail.null) || isTRUE(a$output.dtail)) "detail", "|", e); cs
}
edge_tree <- function(t, k) switch(k %% 6 + 1,
  { t$edge.length <- as.integer(sample.int(9, length(t$edge.length), TRUE)); t },                       # 整数枝长
  { storage.mode(t$edge) <- "double"; t },                                                              # 双精度节点号
  reorder(t, "postorder"),
  { t$edge.length[t$edge.length < quantile(t$edge.length, .3)] <- 0; di2multi(t, tol = 0) },            # 多分叉
  unroot(if (Ntip(t) > 3) t else rtree(6)),
  { storage.mode(t$edge) <- "double"; t$edge.length <- as.integer(sample.int(3, length(t$edge.length), TRUE)); t })
# loop 模式原版每抽一次都重复一遍 vegdist 的两种警告，次数取决于抽样：各留第一条，其余警告照留
once <- function(w) w[!grepl("you have empty rows|missing values in results", w) | !duplicated(w)]
run_case <- function(cs, wd) {
  W <- character(0); quiet <- function(e) withCallingHandlers(suppressMessages(e), warning = function(w) { W <<- c(W, conditionMessage(w)); invokeRestart("muffleWarning") })
  err <- function(e) tryCatch(quiet(e), error = function(x) structure(list(msg = conditionMessage(x)), class = "caseerror"))
  a <- cs$args; if (isTRUE(cs$arg)) return(run_arg(cs, wd, err))
  if (isTRUE(cs$cm)) { r <- run_cm(cs, wd, err); return(list(res = r, after = runif(1), warned = W)) }
  if (cs$f %in% c("bNRI.bin.big", "bNTI.bin.big", "bNTI.big", "bmntd.big", "tree")) {
    d <- file.path(wd, paste0("c", cs$id)); unlink(d, recursive = TRUE)
    if (cs$f != "tree") {
      dir.create(d)
      p <- bigmemory::big.matrix(nrow(cs$dis), ncol(cs$dis), type = if (is.null(cs$bigtype)) "double" else cs$bigtype, separated = isTRUE(cs$sep), backingfile = "pd.bin", backingpath = d, descriptorfile = "pd.desc")
      p[, ] <- cs$dis; bigmemory::flush(p)
      a <- c(a, list(pd.desc = "pd.desc", pd.spname = colnames(cs$dis), pd.wd = d))
      if (!is.null(cs$bin)) a$pdid.bin <- lapply(sort(unique(cs$bin[, 1])), function(b) match(rownames(cs$bin)[cs$bin[, 1] == b], colnames(cs$dis)))
    } else {
      tr <- cs$tree
      r <- err({
        big <- iCAMP::pdist.big(tr, wd = d, nworker = 1); big$pd.wd <- NULL
        pd <- bigmemory::attach.big.matrix(dget(file.path(d, "pd.desc")))[, ]
        path <- get(load(file.path(d, "path.rda")))
        list(big = big, pd = pd, path = path, csv = readLines(file.path(d, "pd.taxon.name.csv")),
             p = iCAMP::pdist.p(tr, nworker = 1), tp = lapply(c("no", "from.root", "from.tip", "both"), function(k) iCAMP::tree.path(tr, 1, cum = k)),
             droot = if (!isTRUE(cs$skip)) err(iCAMP::tree.droot(tr, nworker = 1)), mx = iCAMP::maxbigm("pd.desc", d),
             bin = if (!isTRUE(cs$skip)) err(iCAMP::taxa.binphy.big(tr, "pd.desc", tr$tip.label, d, ds = cs$ds, bin.size.limit = cs$limit, nworker = 1, d.cut.method = cs$cut)))
      })
      if (!inherits(r, "caseerror")) r$warned <- W; return(r)
    }
  }
  set.seed(7 + cs$id)
  r <- err(do.call(getExportedValue("iCAMP", cs$f), a))
  if (cs$f == "RC.bin.bigc" && !identical(a$big.method, "no")) W <- once(W)
  list(res = r, after = runif(1), warned = W)          # after：两边消耗的主随机数是否一样多
}
