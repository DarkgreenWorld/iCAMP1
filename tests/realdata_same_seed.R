# 真实数据：同一个种子下，新版 icamp.big 的 βNRI 与未修改的原版 1.9.1 逐个比较（262 个 bin，1000 次随机化）。
# 用法：Rscript tests/realdata_same_seed.R prep  <目录>                               每个 bin 的群落表和距离
#       Rscript tests/realdata_same_seed.R orig  <目录> <种子> <第几份> <共几份>      原版一侧；各份互不依赖，可以同时跑
#       Rscript tests/realdata_same_seed.R check <目录> <种子> <共几份> <result.rds>  比较，有不同就以退出码 1 结束
# 分箱取自发表结果（新版的分箱与它相同，由 realdata_compare.R 核对），距离由 ape::cophenetic 另算，两样都不经过新版代码。
# 判据：特殊值（±99）的位置和取值相同；其余差 ≤ 1e-14·max(1,|a|)（SES 末位差，与 tests/lib/strict.R 同一标准）；按 ±1.96、±2 判定没有一个不同。
a <- commandArgs(TRUE); root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"); F <- file.path(root, "tests/fixtures/realdata"); dir <- a[2]
rand <- 1000; bins <- file.path(dir, "bins.rds"); part <- function(seed, k, n) file.path(dir, sprintf("orig_s%s_%s_of_%s.rds", seed, k, n))
if (a[1] == "prep") {
  library(ape); dir.create(dir, FALSE, TRUE); e <- new.env(); load(file.path(F, "Q100W.iCAMP.detail.rda"), e); sb <- e$detail$taxabin$sp.bin
  comm <- t(as.matrix(read.csv(file.path(F, "100WSc.OTUtable.csv"), row.names = 1, check.names = FALSE)))
  tree <- read.tree(file.path(F, "100WSc.Tree.nwk")); tree$tip.label <- gsub("'", "", tree$tip.label)
  sp <- split(rownames(sb), factor(sb[, 3], levels = levels(as.factor(sb[, 3])))); stopifnot(setequal(unlist(sp), colnames(comm)), length(unlist(sp)) == ncol(comm))
  saveRDS(list(com = lapply(sp, function(s) comm[, match(s, colnames(comm)), drop = FALSE]), dis = lapply(sp, function(s) cophenetic(keep.tip(tree, s))[s, s]), unit = rowSums(comm)), bins)
  cat("bin 数", length(sp), " 每个 bin 的物种数", range(lengths(sp)), "\n")
} else if (a[1] == "orig") {
  suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, "Rlib-orig"))); stopifnot(as.character(packageVersion("iCAMP")) == "1.9.1")
  source(file.path(root, "tests/lib/fake_cluster.R")); install_fake(); skip_gc(); spy_reset(1)
  S <- readRDS(bins); N <- length(S$com); k <- as.integer(a[4]); n <- as.integer(a[5]); i <- which(ceiling(seq_len(N) * n / N) == k); t0 <- Sys.time()
  set.seed(as.integer(a[3])); for (j in seq_len(i[1] - 1)) permute::shuffleSet(ncol(S$com[[j]]), rand)      # 随机数流推进到这一份的起点
  out <- lapply(i, function(j) as.matrix(suppressWarnings(suppressMessages(iCAMP::bNRIn.p(comm = S$com[[j]], dis = S$dis[[j]], nworker = 1, memo.size.GB = 50, weighted = TRUE, rand = rand, sig.index = "SES",
    unit.sum = S$unit, output.bMPD = FALSE, correct.special = TRUE, detail.null = FALSE, special.method = "Simple", ses.cut = 1.96, rc.cut = 0.95, conf.cut = 0.975, dirichlet = FALSE)))$index))
  names(out) <- i; saveRDS(out, part(a[3], k, n)); cat("原版 bin", range(i), "用时", format(Sys.time() - t0), "\n")
} else if (a[1] == "check") {
  n <- as.integer(a[4]); O <- do.call(c, lapply(seq_len(n), function(k) readRDS(part(a[3], k, n)))); z <- readRDS(a[5])$res$detail$SigbMPDi; N <- length(readRDS(bins)$com)
  ok <- identical(names(O), as.character(seq_len(N))) && ncol(z) == N + 2 && nrow(z) == 4095
  if (ok) { ij <- cbind(as.character(z[, 1]), as.character(z[, 2])); A <- unname(sapply(O, function(m) m[ij])); B <- unname(as.matrix(z[, -(1:2)])); ok <- identical(dim(A), dim(B)) && !anyNA(A) && !anyNA(B) }
  if (!ok) { cat("[未过]  同种子比较：两边的 bin 数、样本对对不上，或有缺失值\n"); quit(status = 1) }
  s <- abs(A) >= 99 | abs(B) >= 99; far <- abs(A - B) > 1e-14 * pmax(1, abs(A)); flip <- sum(sapply(c(1.96, 2), function(u) sum((A < -u) != (B < -u)) + sum((A > u) != (B > u))))
  ok <- identical(A[s], B[s]) && !any(far[!s]) && flip == 0
  cat(if (ok) "[通过] " else "[未过] ", sprintf("同种子（%s）下 βNRI 与原版逐个相同：%d 个值，超过末位差的 %d 个（最大差 %.2g），特殊值不同的 %d 个，按 ±1.96、±2 判定不同的 %d 个\n", a[3], length(A), sum(far[!s]), max(abs(A[!s] - B[!s])), sum(A[s] != B[s]), flip))
  if (!ok) quit(status = 1)
} else stop("用法见文件开头")
