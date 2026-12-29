# icamp.big 端到端：Rscript e2e_side.R orig|new <配置编号逗号分隔> <目录>
a <- commandArgs(TRUE); side <- a[1]; ids <- as.integer(strsplit(a[2], ",")[[1]]); dir <- a[3]; root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp")
lib <- Sys.getenv("ICAMP_TESTLIB", file.path(root, "tests/lib")); source(file.path(lib, "fake_cluster.R")); source(file.path(lib, "cases.R"))
suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, if (side == "orig") "Rlib-orig" else Sys.getenv("ICAMP_NEWLIB", "Rlib-new"))))
install_fake(); skip_gc()
fell <- new.env(); fell$n <- character(0)      # 新版走了哪段回退代码
if (side == "new") for (n in ls(asNamespace("iCAMP"), all.names = TRUE, pattern = "^[.]v191_")) local({ m <- n; f0 <- get(m, asNamespace("iCAMP")); assignInNamespace(m, function(...) { fell$n <- c(fell$n, m); f0(...) }, "iCAMP") })
data("example.data", package = "iCAMP", lib.loc = file.path(root, "Rlib-orig"))
synth <- function(seed, N, S, rooted = TRUE, kind = "plain", tie = "random") {
  set.seed(seed); m <- rand_comm(N, S, kind); t <- rand_tree(S, tie); if (!rooted) t <- unroot(t); list(comm = m, tree = t) }
ex <- list(comm = example.data$comm, tree = example.data$tree)
cfg <- list(
  list(d = ex, a = list(bin.size.limit = 5)),
  list(d = ex, a = list(bin.size.limit = 5, phylo.rand.scale = "both", taxa.rand.scale = "both", phylo.metric = "both", sig.index = "Confidence", detail.null = TRUE)),
  list(d = ex, a = list(bin.size.limit = 5, phylo.rand.scale = "both", taxa.rand.scale = "both", phylo.metric = "both", sig.index = "SES.RC", detail.null = TRUE)),
  list(d = ex, a = list(bin.size.limit = 5, phylo.rand.scale = "both", taxa.rand.scale = "both", phylo.metric = "both", sig.index = "RC", special.method = "both")),
  list(d = ex, a = list(bin.size.limit = 5, phylo.rand.scale = "both", taxa.rand.scale = "both", phylo.metric = "both", sig.index = "SES", correct.special = FALSE)),
  list(d = synth(1, 10, 120), a = list(bin.size.limit = 12, ds = 0.5)),
  list(d = synth(2, 12, 90, FALSE), a = list(bin.size.limit = 10, sig.index = "SES.RC", phylo.metric = "both")),
  list(d = synth(3, 8, 100, TRUE, "single", "equal"), a = list(bin.size.limit = 8, unit.sum = NULL, sig.index = "SES.RC", phylo.rand.scale = "both", phylo.metric = "both")),
  list(d = synth(4, 8, 100, TRUE, "empty"), a = list(bin.size.limit = 8, unit.sum = NULL, sig.index = "RC", d.cut.method = "maxdroot")),
  list(d = synth(5, 9, 150, TRUE, "few", "grid"), a = list(bin.size.limit = 24, meta.ab = NULL, taxa.rand.scale = "within.bin", sig.index = "SES")),
  list(d = { x <- synth(6, 9, 80); x$comm <- x$comm / rowSums(x$comm); x }, a = list(bin.size.limit = 12, sig.index = "Confidence")),
  list(d = synth(7, 8, 80, TRUE, "singletons"), a = list(bin.size.limit = 12, taxo.metric = "jaccard", sig.index = "SES.RC", phylo.metric = "bMNTD")),
  list(d = synth(8, 8, 120, TRUE), a = list(bin.size.limit = 5, omit.option = "omit", ds = 2)),
  list(d = synth(9, 6, 60, TRUE), a = list(bin.size.limit = 40, sig.index = "RC", phylo.metric = "both")),
  # 15 起：原版会报错（或在边上）的配置，新版默认要报同样的错
  list(d = ex, a = list(bin.size.limit = 5, ds = 8, omit.option = "no")),                                         # 没有小 bin
  list(d = ex, a = list(bin.size.limit = 5, ds = 8, omit.option = "omit")),
  list(d = ex, a = list(bin.size.limit = 5, ds = 8, omit.option = "test")),
  list(d = ex, a = list(bin.size.limit = 30, phylo.rand.scale = "across.all", taxa.rand.scale = "across.all")),   # 只有一个 bin
  list(d = synth(10, 6, 60), a = list(bin.size.limit = 80)),                                                      # 物种总数不够一个 bin
  list(d = synth(11, 6, 40), a = list(bin.size.limit = 1, ds = 1)),                                               # 没有小 bin（下限为 1）
  list(d = ex, a = list(bin.size.limit = 5, sig.index = "SES", N.forloop = 3)),                                   # loop 模式 + SES
  list(d = { x <- ex; x$comm <- x$comm[1:2, ]; x }, a = list(bin.size.limit = 5, detail.null = TRUE)),            # 两个样本
  list(d = { x <- ex; x$comm <- x$comm[1:2, ]; x }, a = list(bin.size.limit = 5, phylo.rand.scale = "both", phylo.metric = "both")),
  list(d = ex, a = list(bin.size.limit = 5, nworker = c("localhost", "localhost"))),
  list(d = { x <- ex; n <- setNames(as.character(100L + seq_along(x$tree$tip.label)), x$tree$tip.label); colnames(x$comm) <- n[colnames(x$comm)]; x$tree$tip.label <- unname(n); x }, a = list(bin.size.limit = 5, phylo.rand.scale = "both"), twice = TRUE)      # 物种编号是整数，第二次运行从文件读回物种名
)
stopifnot(length(cfg) == 25)      # run_all_verification.R 按 25 组分批；加了配置要两处一起改
# 101 起：带元群落的 icamp.cm、icamp.cm2、qpen.cm
grp <- function(m, k, sh = FALSE) { g <- data.frame(meta = rep_len(paste0("g", seq_len(k)), nrow(m)), row.names = rownames(m), stringsAsFactors = FALSE); if (sh) g[rev(seq_len(nrow(g))), , drop = FALSE] else g }
tabs <- function(m, g, all = colnames(m), seed = 1, wide = .3) { set.seed(seed); l <- unique(g[rownames(m), 1]); fr <- t(sapply(l, function(i) { x <- colSums(m[g[rownames(m), 1] == i, , drop = FALSE] > 0); y <- setNames(numeric(length(all)), all); y[names(x)] <- x; y[y == 0 & runif(length(all)) < wide] <- 1; y })); ab <- fr * rexp(length(fr)); list(fr = fr, ab = ab / rowSums(ab)) }
com <- function(m, g, seed = 1) { set.seed(seed); l <- unique(g[rownames(m), 1]); setNames(lapply(l, function(i) { x <- matrix(1L + rpois(6 * ncol(m), 2), 6, dimnames = list(paste0(i, "_", 1:6), colnames(m))); x }), l) }
E <- list(comm = as.matrix(ex$comm), tree = ex$tree); g2 <- grp(E$comm, 2); g3 <- grp(E$comm, 3, TRUE); T2 <- tabs(E$comm, g2); T3 <- tabs(E$comm, g3, seed = 2); all2 <- list(phylo.rand.scale = "both", taxa.rand.scale = "both", phylo.metric = "both")
s1 <- synth(21, 10, 120); s2 <- synth(22, 12, 90, FALSE); s3 <- synth(23, 8, 100, TRUE, "single", "equal"); s4 <- synth(24, 8, 100, TRUE, "empty"); s5 <- { x <- synth(25, 9, 80); x$comm <- x$comm / rowSums(x$comm); x }; pdm <- cophenetic(E$tree)
cm <- function(d, ..., f = "icamp.cm") list(d = d, f = f, a = list(...)); cm2 <- function(d, ...) cm(d, ..., f = "icamp.cm2"); qp <- function(d, ...) cm(d, ..., f = "qpen.cm")
cfg[101:136] <- list(
  cm(E, bin.size.limit = 5, meta.group = g2), do.call(cm, c(list(E, bin.size.limit = 5, meta.group = g2, sig.index = "Confidence", detail.null = TRUE), all2)), do.call(cm, c(list(E, bin.size.limit = 5, meta.group = g3, sig.index = "SES.RC", detail.null = TRUE), all2)),
  do.call(cm, c(list(E, bin.size.limit = 5, meta.group = g2, sig.index = "RC", special.method = "both"), all2)), do.call(cm, c(list(E, bin.size.limit = 5, meta.group = g3, sig.index = "SES", correct.special = FALSE), all2)),
  cm(E, bin.size.limit = 5, meta.group = g2, meta.frequency = T2$fr, meta.ab = T2$ab, sig.index = "SES.RC"), cm(E, bin.size.limit = 5, meta.group = g3, meta.frequency = T3$fr, meta.ab = T3$ab, phylo.metric = "both", taxa.rand.scale = "both"), cm(E, bin.size.limit = 5, meta.group = g2, meta.com = com(E$comm, g2)),
  cm(E, bin.size.limit = 5, bin.size.limit.eachmeta = 3, meta.group = g3), cm(E, bin.size.limit = 6), do.call(cm, c(list(s1, bin.size.limit = 12, ds = .5, meta.group = grp(s1$comm, 2)), all2)), cm(s2, bin.size.limit = 10, sig.index = "SES.RC", phylo.metric = "both", meta.group = grp(s2$comm, 3)),
  do.call(cm, c(list(s3, bin.size.limit = 8, unit.sum = NULL, sig.index = "SES.RC", meta.group = grp(s3$comm, 2)), all2)), cm(s4, bin.size.limit = 8, unit.sum = NULL, sig.index = "RC", d.cut.method = "maxdroot", meta.group = grp(s4$comm, 2)), cm(s5, bin.size.limit = 12, sig.index = "Confidence", meta.group = grp(s5$comm, 2)),
  cm(s1, bin.size.limit = 8, omit.option = "omit", ds = 1, meta.group = grp(s1$comm, 2)), cm(s1, bin.size.limit = 8, omit.option = "test", ds = 1, meta.group = grp(s1$comm, 2)), cm(E, bin.size.limit = 30, phylo.rand.scale = "across.all", meta.group = g2), cm(E, bin.size.limit = 5, ds = 8, omit.option = "omit", meta.group = g2),
  cm(E, bin.size.limit = 5, sig.index = "SES", N.forloop = 3, meta.group = g2), cm(E, bin.size.limit = 5, nworker = c("localhost", "localhost"), meta.group = g2), cm(E, bin.size.limit = 5, nworker = 1, meta.group = g2),
  cm2(E, bin.size.limit = 5, meta.group.phy = g2), cm2(E, bin.size.limit = 5, meta.group.tax = g3, sig.index = "SES.RC"), do.call(cm2, c(list(E, bin.size.limit = 5, meta.group.phy = g2, meta.group.tax = g3, meta.frequency.phy = T2$fr, meta.ab.phy = T2$ab, meta.frequency.tax = T3$fr, meta.ab.tax = T3$ab, detail.null = TRUE), all2)),
  do.call(cm2, c(list(E, bin.size.limit = 5, meta.group.phy = g3, meta.group.tax = g2, sig.index = "SES", special.method = "both"), all2)), cm2(E, bin.size.limit = 5, meta.group.phy = g2, meta.com.phy = com(E$comm, g2), meta.group.tax = g2, meta.com.tax = com(E$comm, g2, 2)), cm2(s2, bin.size.limit = 10, meta.group.phy = grp(s2$comm, 2), meta.group.tax = grp(s2$comm, 2), sig.index = "RC", phylo.metric = "bMNTD"),
  cm2(s1, bin.size.limit = 12, ds = .5, bin.size.limit.eachmeta = 4, meta.group.phy = grp(s1$comm, 2), omit.option = "test"),
  qp(E, pd = pdm, meta.group = g2), qp(E, meta.group = g3, output.detail = TRUE), qp(s1, pd = cophenetic(s1$tree), meta.group = grp(s1$comm, 2), output.detail = TRUE, save.bNTIRC = TRUE), qp(E, pd = pdm, meta.group = g2, meta.com = com(E$comm, g2), output.detail = TRUE), qp(E, pd = pdm, meta.group = g3, meta.frequency = T3$fr, meta.ab = T3$ab, ab.weight = FALSE),
  qp(s5, pd = cophenetic(s5$tree), meta.group = grp(s5$comm, 2)), qp(s1, pd = cophenetic(s1$tree), taxo.metric = "jaccard"))
ref <- if (side == "new") unlist(lapply(list.files(dir, "^orig_", full.names = TRUE), readRDS), recursive = FALSE)
if (side == "new") names(ref) <- sapply(ref, function(x) x$id)
out <- lapply(ids, function(i) {
  c1 <- cfg[[i]]; wd <- file.path(root, "tmp", paste0("e2e_", side, "_", i)); unlink(wd, recursive = TRUE); dir.create(wd)
  if (is.null(c1$f)) c1$f <- "icamp.big"; fun <- getExportedValue("iCAMP", c1$f)
  call1 <- if (c1$f == "qpen.cm") function() do.call(fun, modifyList(list(comm = c1$d$comm, tree = c1$d$tree, rand.time = 25, nworker = 2, memory.G = 1, project = "Q", wd = wd), c1$a, keep.null = TRUE)) else function() do.call(fun, modifyList(list(comm = c1$d$comm, tree = c1$d$tree, pd.wd = file.path(wd, "pd"), output.wd = wd, rand = 25, prefix = "T", nworker = 2, memory.G = 1), c1$a, keep.null = TRUE))
  if (isTRUE(c1$twice)) { options(iCAMP.debug.community = NULL, iCAMP.debug.perm = NULL, iCAMP.debug.pool = NULL); sink(nullfile()); suppressWarnings(suppressMessages(call1())); sink() }
  spy_reset(900 + i); if (side == "new") { z0 <- ref[[as.character(i)]]; spy$loose <- i > 100 && inherits(z0$r$res, "caseerror"); if (i < 100 && inherits(z0$r$res, "caseerror")) options(iCAMP.debug.community = NULL, iCAMP.debug.perm = NULL) else use_spied(z0$spy) }
  fell$n <- character(0); set.seed(1000 + i); t0 <- proc.time()[[3]]
  W <- character(0); r <- tryCatch(withCallingHandlers(suppressMessages({ sink(nullfile()); call1() }), warning = function(w) { W <<- c(W, conditionMessage(w)); invokeRestart("muffleWarning") }), error = function(e) structure(list(msg = conditionMessage(e)), class = "caseerror"), finally = sink())
  if (!inherits(r, "caseerror")) { r$detail$setting$time <- NULL; r$detail$setting$output.wd <- NULL; if (c1$f == "qpen.cm" && !is.null(r$setting)) r$setting <- r$setting[setdiff(names(r$setting), c("memory.use", "time.use"))] }
  f <- list.files(wd, "csv$"); files <- setNames(lapply(file.path(wd, f), readLines), f)
  z <- list(id = i, f = c1$f, info = if (i > 100) paste(names(c1$a), unlist(lapply(c1$a, function(v) if (is.null(v)) "NULL" else if (!is.list(v) && (is.character(v) || length(v) == 1)) paste(v, collapse = ",") else class(v)[1])), collapse = " ") else paste(names(c1$a), unlist(lapply(c1$a, function(v) paste(format(v), collapse = ","))), collapse = " ")[1],
            ses = c1$f == "qpen.cm" || any(c1$a$sig.index %in% c("SES", "SES.RC")),      # 只有 SES 类结果允许末位舍入差
            r = list(res = r, files = files, after = runif(1), warned = W), fallback = unique(fell$n), sec = proc.time()[[3]] - t0)
  if (side == "orig") z$spy <- list(com = spy$com, perm = spy$perm, pool = spy$pool)
  gc(); unlink(wd, recursive = TRUE); z
})
saveRDS(out, file.path(dir, sprintf("%s_%05d.rds", side, ids[1])))
