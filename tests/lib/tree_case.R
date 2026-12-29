# 不正常的树：原版有结果的，新版结果要相同；原版报错的，新版要报同样的错；原版停不下来的（内存一直涨），新版给出报错。
# 用法：Rscript tree_case.R orig|new <第几份 0..2> 3 <目录>；两边都跑完后 Rscript tree_case.R compare <目录>
a <- commandArgs(TRUE); side <- a[1]; root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp")
if (side == "compare") {
  source(file.path(root, "tests/lib/strict.R")); dir <- a[2]; rd <- function(p) unlist(lapply(sort(list.files(dir, p, full.names = TRUE)), readRDS), recursive = FALSE)
  o <- rd("^orig_"); n <- rd("^new_"); if (!setequal(names(o), names(n)) || length(o) != 120 || length(n) != 120 || anyDuplicated(names(o))) stop("用例不全：", length(o), " / ", length(n))
  t <- do.call(rbind, lapply(names(o), function(k) { x <- o[[k]]; y <- n[[k]]; e <- function(v) if (inherits(v, "caseerror")) v$msg; ex <- e(x); ey <- e(y)
    s <- if (identical(ex, "<停不下来>")) { if (isTRUE(x$proof) && !is.null(ey) && grepl("cycle, a wrong node number, or a node without a path", ey)) "原版停不下来，新版给出报错" else "不符" }
         else if (!is.null(ex) || !is.null(ey)) { if (identical(ex, ey)) "报错相同" else "不符" } else if (strict(x, y)$status == "逐位相同") "逐位相同" else "不符"
    data.frame(id = k, status = s, 原版 = substr(if (is.null(ex)) "有结果" else ex, 1, 90), 新版 = substr(if (is.null(ey)) "有结果" else ey, 1, 90)) }))
  write.csv(t, file.path(dir, "tree.csv"), row.names = FALSE, fileEncoding = "UTF-8"); print(table(sub(".*[|]", "", t$id), t$status)); print(t[t$status == "不符", ], row.names = FALSE); if (any(t$status == "不符")) quit(status = 1); quit()
}
part <- as.integer(a[2]); of <- as.integer(a[3]); dir <- a[4]
source(file.path(root, "tests/lib/fake_cluster.R")); suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, if (side == "orig") "Rlib-orig" else Sys.getenv("ICAMP_NEWLIB", "Rlib-new")))); install_fake(); skip_gc(); source(file.path(root, "tests/lib/cycle_proof.R"))
set.seed(3); t0 <- ape::rtree(12); T <- list(); ch <- function(t, f) f(t)
T$自环的叶 <- ch(t0, function(x) { x$edge[x$edge[, 2] == 12, 1] <- 12L; x }); T$内部的环 <- ch(t0, function(x) { i <- which(x$edge[, 2] == 15); x$edge[i, 1] <- x$edge[x$edge[, 1] == 15, 2][1]; if (x$edge[i, 1] <= 12) x$edge[i, 1] <- 15L; x })
T$节点缺失 <- ch(t0, function(x) { x$edge[3, 2] <- NA; x }); T$父节点缺失 <- ch(t0, function(x) { x$edge[5, 1] <- NA; x }); T$节点为负 <- ch(t0, function(x) { x$edge[3, 2] <- -5L; x }); T$没有枝长 <- ch(t0, function(x) { x$edge.length <- NULL; x })
T$两个根 <- ch(ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);"), function(x) { x$edge <- matrix(c(5L, 1L, 5L, 2L, 6L, 3L, 6L, 4L), ncol = 2, byrow = TRUE); x$edge.length <- rep(1, 4); x$Nnode <- 2L; x })
T$后序 <- ape::reorder.phylo(t0, "postorder"); T$枝长缺失 <- ch(t0, function(x) { x$edge.length[2] <- NA; x }); T$两个父节点 <- ch(t0, function(x) { x$edge <- rbind(x$edge, c(14L, 3L)); x$edge.length <- c(x$edge.length, .5); x })
T$枝长个数不够 <- ch(t0, function(x) { x$edge.length <- x$edge.length[-1]; x }); T$两个叶 <- ape::read.tree(text = "(a:1,b:2);"); T$正常 <- t0; T$节点号有空缺 <- ch(t0, function(x) { x$edge[x$edge == max(x$edge)] <- max(x$edge) + 3L; x }); T$无根 <- ape::unroot(t0)
wd <- file.path(root, "tmp", paste0("tree_", side, part)); unlink(wd, recursive = TRUE); dir.create(wd, recursive = TRUE); k <- 0
nw <- function() { k <<- k + 1; file.path(wd, k) }; files <- function(w) { load(file.path(w, "path.rda")); list(pd = bigmemory::attach.big.matrix(dget(file.path(w, "pd.desc")))[, ], path = path, csv = readLines(file.path(w, "pd.taxon.name.csv"))) }
F <- list(pdist.p = function(t) pdist.p(t, nworker = 1, silent = TRUE), pdist.big = function(t) { w <- nw(); r <- pdist.big(t, wd = w, nworker = 2); r$pd.wd <- NULL; c(r, files(w)) }, pdist.big.asbig = function(t) { w <- nw(); r <- pdist.big(t, wd = w, nworker = 2, tree.asbig = TRUE); r$pd.wd <- NULL; c(r, files(w)) },
  tree.path = function(t) tree.path(t, nworker = 1, cum = "both"), tree.path.all = function(t) tree.path(t, nworker = 1, range = seq_len(max(t$edge))), tree.droot = function(t) tree.droot(t, nworker = 1), tree.droot.path = function(t) tree.droot(t, nworker = 1, range = 1:2, output.path = TRUE),
  taxa.binphy.big = function(t) { w <- nw(); n <- length(t$tip.label); dir.create(w); p <- bigmemory::big.matrix(n, n, type = "double", backingfile = "pd.bin", backingpath = w, descriptorfile = "pd.desc"); p[, ] <- as.matrix(stats::dist(seq_len(n))); bigmemory::flush(p); taxa.binphy.big(t, "pd.desc", t$tip.label, w, ds = .5, bin.size.limit = 3, nworker = 1) })
all <- expand.grid(f = names(F), t = names(T), stringsAsFactors = FALSE); i <- which((seq_len(nrow(all)) - 1) %% of == part); out <- list()
for (j in i) { t <- T[[all$t[j]]]; sink(nullfile())
  out[[paste0(all$t[j], "|", all$f[j])]] <- tryCatch({ setTimeLimit(cpu = 2, elapsed = 60, transient = TRUE); r <- suppressWarnings(suppressMessages(F[[all$f[j]]](t))); setTimeLimit(); r }, error = function(e) { setTimeLimit(); m <- conditionMessage(e); structure(list(msg = if (grepl("(elapsed|CPU) time limit", m)) "<停不下来>" else gsub("[A-Z][a-z]{2} [A-Z][a-z]{2} +[0-9]+ [0-9:]{8} [0-9]{4}", "<时间>", m)), class = "caseerror") })
  k0 <- paste0(all$t[j], "|", all$f[j]); if (side == "orig" && identical(out[[k0]]$msg, "<停不下来>")) { G <- F[[all$f[j]]]; e <- new.env(parent = globalenv()); for (n in ls(cycle_env())) assign(n, get(n, cycle_env()), e); environment(G) <- e      # 用插了检查的原版副本证实（见 cycle_proof.R）
    CYCLE$hit <- FALSE; try({ setTimeLimit(cpu = 20, elapsed = 120, transient = TRUE); suppressWarnings(suppressMessages(G(t))) }, silent = TRUE); setTimeLimit(); out[[k0]]$proof <- isTRUE(CYCLE$hit) }
  sink() }
saveRDS(out, file.path(dir, sprintf("%s_%d.rds", side, part))); invisible(gc()); unlink(wd, recursive = TRUE)
